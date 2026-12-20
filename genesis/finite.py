"""Exact finite-count benchmark for one context, fixed policy, one record.

States are positive counts ordered first by whether the last sign matches
the current environment (good before bad), then by count from 1 through K.
Absorption at zero is represented by a missing row mass.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import binom

from .records import Rule, probability


def integer(x, name: str, lower: int = 1, upper: int | None = None) -> int:
    if (isinstance(x, bool) or not isinstance(x, (int, np.integer)) or x < lower or
            (upper is not None and x > upper)):
        raise ValueError(f"invalid {name}: {x!r}")
    return int(x)


@dataclass
class Renewal:
    """Disjoint events for one renewal, including death separately."""
    active: np.ndarray
    death: np.ndarray
    error: float


class CountChain:
    """Exact count/sign transitions, integrated over realized action counts.

    O(K^3) storage trades startup work for efficient scans over reliance.
    For larger K use simulation instead.
    """

    def __init__(self, rule: Rule, capacity: int):
        if rule.depth != 1:
            raise ValueError("the count benchmark requires one record")
        self.rule = rule
        self.capacity = integer(capacity, "capacity for count chain", 1, 200)
        k = self.capacity
        # Row per (n,c) pair, where 1<=n<=k and 0<=c<=n is the correct count.
        self.n, self.c = np.tril_indices(k+1)
        self.n = self.n[1:]
        self.c = self.c[1:]
        self.offsets = np.unique(self.n, return_index=True)[1]
        intensity = rule.high*self.c + rule.low*(self.n-self.c)
        filled = -np.expm1(-intensity/k)
        # Keep the correlation of next record and recruitment through c.
        recruits = binom.pmf(np.arange(k+1)[None, :], k, filled[:, None])
        recruits /= recruits.sum(axis=1, keepdims=True)
        write = {"output": rule.high*self.c/intensity, "uniform": self.c/self.n,
                 "external": np.ones_like(intensity), "off": np.ones_like(intensity)}[rule.write]
        aligned = rule.flip+(1-2*rule.flip)*write
        # With no usable marks both subsequent sign states use the cue.
        self.parts = np.hstack((recruits[:, 1:]*aligned[:, None],
                                recruits[:, 1:]*(1-aligned[:, None]), recruits[:, :1]))
        self.initial = self.step(rule.cue)

    def step(self, match: float) -> Renewal:
        """Given an action match probability, all positive starting counts."""
        p = probability(match)
        r = self.rule
        weights = binom.pmf(self.c, self.n, p)
        rows = np.add.reduceat(self.parts*weights[:, None], self.offsets, axis=0)
        n = np.arange(1, self.capacity+1)
        # Independent checks using the binomial generating function.
        death = (p*np.exp(-r.high)+(1-p)*np.exp(-r.low))**n
        occupied = p*np.exp(-r.high/self.capacity)+(1-p)*np.exp(-r.low/self.capacity)
        expected = 1.-occupied**n
        fraction = rows[:, :-1]@np.tile(n/self.capacity, 2)
        err = float(max(abs(rows.sum(axis=1)-1.).max(),
                        abs(death-rows[:, -1]).max(), abs(fraction-expected).max()))
        if not np.isfinite(rows).all() or rows.min() < 0 or err>1e-11:
            raise ArithmeticError("count transition check failed")
        return Renewal(rows[:, :-1], rows[:, -1], err)

    def transition(self, reliance: float) -> Renewal:
        x = probability(reliance)
        if self.rule.write == "off":
            x = 0.
        p = (1.-x)*self.rule.cue
        g, b = self.step(p+x), self.step(p)
        return Renewal(np.vstack([g.active, b.active]),
                       np.hstack([g.death, b.death]), max(g.error,b.error))

    def survival(self, reliance: float, initial: list[int], horizons: list[int]):
        """P(N_t > 0) for each n0, t. Initial record is empty."""
        counts = [integer(n, "positive initial count", 1, self.capacity) for n in initial]
        times = [integer(t, "positive horizon") for t in horizons]
        if not times or not counts:
            raise ValueError("provide at least one initial count and horizon")
        kernel = self.transition(reliance)
        xs = self.initial.active[np.array(counts)-1, :]
        out = np.empty((len(counts),len(times)))
        previous = 1
        for i in sorted(range(len(times)), key=times.__getitem__):
            t = times[i]
            if t > previous:
                xs = xs @ np.linalg.matrix_power(kernel.active,t-previous)
            out[:,i] = xs.sum(axis=1)
            previous = t
        if not np.isfinite(out).all() or out.min() < 0 or out.max() > 1+1e-10:
            raise ArithmeticError("invalid survival")
        return np.minimum(1., out), max(kernel.error,self.initial.error)
