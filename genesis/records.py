"""Infinite-cohort limit with a finite, shared register of action signs.

The exact chain is over *records*, not over named civilization stages.
"""
from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import sparse
from scipy.optimize import brentq
from scipy.sparse.linalg import MatrixRankWarning, spsolve

from .chain import positive


def probability(x) -> float:
    x = positive(x, zero=True)
    if x > 1.:
        raise ValueError("probability must be between zero and one")
    return x


@dataclass(frozen=True, slots=True)
class Rule:
    high: float = 2.1
    low: float = .16
    cue: float = .64
    switch: float = .12
    error: float = .01
    depth: int = 1
    readout: str = "majority"
    write: str = "output"

    def __post_init__(self):
        if not positive(self.low) < positive(self.high):
            raise ValueError("need 0 < low < high")
        for x in (self.cue, self.switch, self.error):
            probability(x)
        if not isinstance(self.depth, int) or isinstance(self.depth, bool) or self.depth < 1:
            raise ValueError("depth must be a positive integer")
        if self.readout not in ("majority", "sample"):
            raise ValueError("unknown readout")
        if self.write not in ("output", "uniform", "external", "off"):
            raise ValueError("unknown writing rule")

    @property
    def spread(self):
        return self.high - self.low

    @property
    def flip(self):
        return self.switch + (1 - 2*self.switch)*self.error


def single_equilibrium(rule: Rule) -> float:
    """Invasion-resistant reliance. Only for the single output-weighted record."""
    if not (rule.depth == 1 and rule.write == "output" and .5 < rule.cue < 1.
            and 0. < rule.flip < .5):
        raise ValueError("single-record theorem assumptions not met")
    u = rule.cue
    penalty = rule.flip*(rule.high*u-rule.low*(1-u))
    return max(0., 1.-penalty/(rule.spread*u*(1.-u)))


def single_accuracy(rule: Rule, x: float) -> float:
    x = probability(x)
    if rule.depth != 1 or rule.write == "off":
        raise ValueError("need one active record")
    def w(p):
        mark = ({"output": rule.high*p/(rule.low+rule.spread*p),
                 "uniform": p, "external": 1.})[rule.write]
        return rule.flip+(1.-2.*rule.flip)*mark
    a = w((1-x)*rule.cue+x)
    b = w((1-x)*rule.cue)
    if 1.-a+b <= 0.:
        raise ValueError("non-unique stationary law")
    return b/(1.-a+b)


@lru_cache(maxsize=64)
def _register(depth, readout):
    # Least significant bit is the latest record. 1 denotes agreement with
    # the *current* external state, so a switch complements the entire mask.
    if depth > 12:
        raise ValueError("exact stationary enumeration limited to depth 12")
    size = 1 << depth
    idx = np.arange(size)
    count = np.array([int(i).bit_count() for i in idx])
    if readout == "sample":
        correct = count/depth
        fallback = np.zeros(size, dtype=bool)
    else:
        correct = (2*count > depth).astype(float)
        fallback = 2*count == depth
    zero = (idx << 1) & (size-1)
    one = zero + 1
    destinations = np.stack([zero, one, (size-1)^zero, (size-1)^one], axis=1)
    for a in (idx, correct, fallback, destinations):
        a.setflags(write=False)
    return idx, correct, fallback, destinations


@dataclass(frozen=True)
class Profile:
    reliance: float
    growth: float
    arithmetic: float
    accuracy: float
    selection: float
    residual: float
    slope: float


class Register:
    """A finite context register at stationarity, with independent private cues."""

    def __init__(self, rule: Rule):
        if rule.write == "off":
            raise ValueError("no stationary full register when writing is disabled")
        self.rule = rule
        idx, correct, tied, destinations = _register(rule.depth, rule.readout)
        self.size = len(idx)
        self.rows = np.repeat(idx, 4)
        self.dest = destinations.ravel()
        self.correct = np.where(tied, rule.cue, correct)
        self.derivative = rule.spread*(self.correct-rule.cue)
        self.identity = sparse.eye(self.size, format="csr")
        self.norm = sparse.csr_matrix(np.ones((1,self.size)))
        self.rhs = np.zeros(self.size)
        self.rhs[-1] = 1.

    def match(self, x: float):
        return self.rule.cue + probability(x)*(self.correct-self.rule.cue)

    def matrix(self, x: float) -> sparse.csr_matrix:
        r = self.rule
        p = self.match(x)
        if r.write == "output":
            p = r.high*p/(r.low+r.spread*p)
        elif r.write == "external":
            p = np.ones_like(p)
        mark = r.error + (1-2*r.error)*p
        q = r.switch
        weights = np.stack([(1-q)*(1-mark), (1-q)*mark, q*(1-mark), q*mark], axis=1)
        return sparse.csr_matrix((weights.ravel(), (self.rows, self.dest)),
                                 shape=(self.size, self.size))

    def stationary(self, x: float) -> tuple[np.ndarray, float]:
        p = self.matrix(x)
        if not (0 < self.rule.error < 1):
            # Some endpoint strategies have deterministic, disconnected regimes.
            support = p.copy()
            support.eliminate_zeros()
            count, component = sparse.csgraph.connected_components(
                support, directed=True, connection="strong")
            if count > 1:
                i, j = support.nonzero()
                closed = set(range(count)) - set(component[i[component[i] != component[j]]])
                if len(closed) != 1:
                    raise ValueError("more than one closed register class")
        lhs = sparse.vstack(((self.identity-p.T)[:-1], self.norm), format="csc")
        with warnings.catch_warnings():
            warnings.simplefilter("error", MatrixRankWarning)
            pi = spsolve(lhs, self.rhs)
        err = max(float(abs(pi@p-pi).max()), abs(float(pi.sum())-1.))
        if not np.isfinite(pi).all() or pi.min() < -1e-9 or err > 1e-9:
            raise ArithmeticError("stationary probability failed")
        return pi, err

    def matrix_derivative(self, x: float) -> sparse.csr_matrix:
        """Exact derivative dP/dx for a common change by all residents."""
        r = self.rule
        slope = self.correct-r.cue
        if r.write == "output":
            y = r.low+r.spread*self.match(x)
            slope = slope*r.high*r.low/(y*y)
        elif r.write == "external":
            slope = np.zeros_like(slope)
        change = (1-2*r.error)*slope
        q = r.switch
        w = np.stack([-(1-q)*change, (1-q)*change, -q*change, q*change], axis=1)
        return sparse.csr_matrix((w.ravel(), (self.rows,self.dest)),
                                 shape=(self.size,self.size))

    def profile(self, x: float) -> Profile:
        r = self.rule
        pi, err = self.stationary(x)
        y = r.low+r.spread*self.match(x)
        selection = float(pi@(self.derivative/y))
        environmental = 0.
        if r.write != "external":
            # (I-P.T) pi' = P'.T pi, sum(pi')=0.
            p = self.matrix(x)
            lhs = sparse.vstack(((self.identity-p.T)[:-1], self.norm), format="csc")
            rhs = self.matrix_derivative(x).T@pi
            rhs[-1] = 0.
            dpi = spsolve(lhs, rhs)
            environmental = float(dpi@np.log(y))
            if not np.isfinite(environmental):
                raise ArithmeticError("sensitivity solve failed")
        return Profile(x, float(pi@np.log(y)), float(pi@y), float(pi@self.correct),
                       selection, err, selection+environmental)

    def invasion(self, mutant: float, resident: float) -> float:
        r = self.rule
        pi, _ = self.stationary(resident)
        outputs = lambda x: r.low + r.spread*self.match(x)
        return float(pi @ np.log(outputs(mutant)/outputs(resident)))

    def optima(self, points: int = 41) -> tuple[Profile, list[Profile], list[Profile]]:
        """Numerical grid with local refinement. No global uniqueness claim."""
        if points < 5:
            raise ValueError("grid too short")
        grid = [self.profile(float(x)) for x in np.linspace(0, 1, points)]
        candidates = [grid[0], grid[-1]]
        fixed = []
        if grid[0].selection <= 1e-12:
            fixed.append(0.)
        if grid[-1].selection >= -1e-12:
            fixed.append(1.)
        for a, b in zip(grid, grid[1:]):
            if a.selection*b.selection < 0.:
                fixed.append(brentq(lambda x: self.profile(x).selection, a.reliance, b.reliance))
            elif a.reliance > 0 and abs(a.selection) < 1e-12:
                fixed.append(a.reliance)
        # Bracket changes of derivative, including the first and last cell.
        # Purely detecting local maxima among sampled ordinates misses peaks
        # closer than half a grid step to the ends (see regression data).
        for a, b in zip(grid, grid[1:]):
            if a.slope > 0. and b.slope < 0.:
                peak = brentq(lambda x: self.profile(x).slope, a.reliance, b.reliance)
                candidates.append(self.profile(peak))
            if abs(a.slope) < 1e-12:
                candidates.append(a)
        best = max(candidates, key=lambda row: row.growth)
        unique = []
        for value in sorted(fixed):
            if not unique or value-unique[-1].reliance > 1e-8:
                unique.append(self.profile(value))
        if not unique:
            raise ArithmeticError("did not resolve any stationary best response")
        if any(p.growth > best.growth + 1e-10 for p in grid+unique):
            raise ArithmeticError("grid or stationary resident exceeds the chosen optimum")
        return best, unique, grid


def first_principles(rule: Rule, x: float, rng: np.random.Generator,
                     worlds: int, visits: int, burn: int) -> tuple[np.ndarray, np.ndarray]:
    """Validation in absolute signs from empty registers, without a transition matrix.

    The private-channel population fractions use their infinite-cohort limits.
    Only the record and environment are stochastic in this particular check.
    """
    x = probability(x)
    if min(worlds, visits) < 1 or burn < 0 or rule.write == "off":
        raise ValueError("invalid validation design")
    env = rng.choice([-1,1], size=worlds)
    history = np.zeros((worlds,rule.depth), dtype=np.int8)
    growth, accuracy = np.zeros(worlds), np.zeros(worlds)
    for t in range(burn+visits):
        used = (history != 0).sum(axis=1)
        signed = env*history.sum(axis=1)
        if rule.readout == "majority":
            v = np.where(signed == 0, rule.cue, (signed > 0).astype(float))
        else:
            v = np.where(used == 0, rule.cue, .5 + .5*signed/np.maximum(1,used))
        match = (1.-x)*rule.cue+x*v
        y = rule.high*match+rule.low*(1.-match)
        if t >= burn:
            growth += np.log(y)
            accuracy += v
        if rule.write == "external":
            correct = np.ones(worlds, dtype=bool)
        elif rule.write == "uniform":
            correct = rng.random(worlds) < match
        else:
            correct = rng.random(worlds)*y < rule.high*match
        correct ^= rng.random(worlds) < rule.error
        history[:, t % rule.depth] = np.where(correct, env, -env)
        env = np.where(rng.random(worlds)<rule.switch, -env, env)
    return growth/visits, accuracy/visits
