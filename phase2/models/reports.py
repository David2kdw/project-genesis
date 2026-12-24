"""Expected yields under the physical-time rules of theory/08-distance.md.

Fixed policies only. At a pulse the stored amount is either B (high) or in
[a,1) (low). Carry two probabilities and one unnormalized first moment.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import ceil, exp, expm1, isfinite

import numpy as np

from phase2.models.pulses import Store

Array = np.ndarray


@dataclass(frozen=True)
class Step:
    """Maps a column of masses/moments to the next, and accumulates harvest loss."""
    T: Array
    loss: Array
    pulses: int

    @property
    def mass(self) -> Array:
        return np.tile([1., 1., 0.], self.T.shape[0]//3)

    def then(self, other: Step) -> Step:
        return Step(other.T @ self.T, self.loss + other.loss @ self.T,
                    self.pulses + other.pulses)

    def repeat(self, n: int) -> Step:
        if not isinstance(n, int) or n < 0:
            raise ValueError("Repetitions must be a nonnegative integer")
        out = Step(np.eye(self.T.shape[0]), np.zeros_like(self.loss), 0)
        part = self
        while n:
            if n % 2:
                out = out.then(part)
            n //= 2
            if n:
                part = part.then(part)
        return out

    def finite(self) -> float:
        """Mean fractional loss from full charge and all flags zero."""
        return float(self.loss[0] / self.pulses)

    def stationary(self) -> tuple[float, Array]:
        """Mean fractional loss in steady repetitions. Require unique fixed state."""
        e = np.zeros_like(self.loss)
        e[0] = 1.
        a = np.eye(self.T.shape[0]) - self.T + np.outer(e, self.mass)
        x = np.linalg.solve(a, e)
        tol = 2.e-7
        if (np.max(abs(self.T @ x - x)) > tol or abs(self.mass @ x - 1) > tol
                or x.min() < -tol or (x[2::3] - x[1::3]).max() > tol):
            raise ArithmeticError("Stationary vector check failed")
        return float(self.loss @ x / self.pulses), x


@dataclass(frozen=True)
class Setting:
    """rho = mean erasures per nominal pulse interval p. Pair duration 2p."""
    rho: float
    store: Store = Store()
    p: float = 2.
    s: float = .2

    def __post_init__(self):
        if not (0. < self.rho < np.inf and self.store.h < self.p < self.store.G
                and 0 < self.s <= self.store.pair_gap < self.p):
            raise ValueError("Need rho>0, h<p<G, 0<s<=log(a/(1-a))<p")

    @property
    def big(self) -> float:
        return 2 * self.p - self.s

    @property
    def ideal(self) -> float:
        return -self.store.B * expm1(-self.p)

    def gap(self, length: float, intensity: float) -> Step:
        """Joint probability update and mean output of one admissible gap."""
        a, b = self.store.a, self.store.B
        keep = exp(-intensity * length)
        wipe = -expm1(-intensity * length)
        z = exp(-(1. + intensity) * length)
        flow = -expm1(-(1. + intensity) * length) / (1. + intensity)
        if length <= self.store.pair_gap:
            # Even the smallest preceding pulse gives enough before a short gap.
            t = [[keep, keep, 0.], [wipe, wipe, 0.], [wipe*a, wipe*a, 0.]]
        elif self.store.h <= length <= self.store.G:
            t = [[keep, 0., 0.], [wipe, 1., 0.], [wipe*a, a, z]]
        elif length > self.store.G:
            t = [[0., 0., 0.], [1., 1., 0.], [a + z*b, a, z]]
        else:
            raise ValueError("Intermediate gaps need more than the low first moment")
        # Individual terms can be negative. Compare total costs at equal horizons.
        return Step(np.array(t), np.array([1. - b*flow/self.ideal, 1., -flow/self.ideal]), 1)

    def pair(self, repair: bool, intensity: float | None = None) -> Step:
        if intensity is None:
            intensity = self.rho / self.p
        left, right = (self.big, self.s) if repair else (self.p, self.p)
        return self.gap(left, intensity).then(self.gap(right, intensity))

    def scheduled(self, every: int) -> Step:
        """One periodic repair, then every - 1 normal pairs."""
        return self.pair(True).then(self.pair(False).repeat(every-1))

    def fresh(self, miss: float) -> Step:
        """New evidence of low q at each pair, no latency."""
        if not 0 <= miss <= 1:
            raise ValueError("Invalid miss probability")
        n, r = self.pair(False), self.pair(True)
        # Columns represent high mass, low mass, low unnormalized amount.
        weight = np.array([0., 1.-miss, 1.-miss])
        return Step(n.T*(1.-weight)+r.T*weight,
                    n.loss*(1.-weight)+r.loss*weight, n.pulses)


@dataclass(frozen=True)
class Alerts:
    """A concrete response protocol, not the optimizer over all possible schedules.

    An epoch has L pairs and fixed duration 2Lp. For D>0 make it long enough
    for a report to travel over one entire epoch and use two epochs of history.
    In epoch j use reports from j-2. For D=0 use j-1. If flagged, just the
    first pair of the epoch changes. Optional periodic repairs use the same slot.
    """
    system: Setting
    miss: float
    delay: float = 0.

    def __post_init__(self):
        if not (0 <= self.miss <= 1 and isfinite(self.delay) and self.delay >= 0.):
            raise ValueError("Invalid delay or miss probability")

    @property
    def L(self) -> int:
        return max(1, ceil(self.delay/(2*self.system.p)))

    @property
    def depth(self) -> int:
        return 2 if self.delay > 0. else 1

    def epoch(self, force: bool = False) -> Step:
        """Add a short register of alarm bits. No conditioning by rare division."""
        s = self.system
        registers = 2**self.depth
        dim = 3 * registers
        t, loss = np.zeros((dim, dim)), np.zeros(dim)
        rate = s.rho / s.p
        ln_quiet = -2*self.L*s.rho*(1.-self.miss)
        quiet = exp(ln_quiet)
        tagged = -expm1(ln_quiet)
        for repair in (False, True):
            total = s.pair(repair).then(s.pair(False).repeat(self.L-1))
            hidden = s.pair(repair, rate*self.miss).then(
                s.pair(False, rate*self.miss).repeat(self.L-1))
            no = hidden.T * quiet
            yes = total.T - no
            # Sum of H and L rows must be the probability of this bit. Use
            # the better-conditioned component to form the other for rare bits.
            for tbit, prob in ((no, quiet), (yes, tagged)):
                for col in (0, 1):
                    row = int(abs(tbit[1, col]) > abs(tbit[0, col]))
                    tbit[row, col] = prob - tbit[1-row, col]
            for reg in range(registers):
                if repair != (force or bool(reg >> (self.depth-1))):
                    continue
                origin = slice(3*reg, 3*reg+3)
                loss[origin] = total.loss
                for bit, m in enumerate((no, yes)):
                    dst = (reg*2 + bit) % registers
                    t[3*dst:3*dst+3, origin] = m
        return Step(t, loss, 2*self.L)

    def period(self, every: int | None = None) -> Step:
        if every is None:
            return self.epoch()
        return self.epoch(force=True).then(self.epoch().repeat(every-1))
