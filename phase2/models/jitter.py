"""Jittered external pulse dates and finite-time bounds, theory/06-jitter.md."""
from __future__ import annotations

from dataclasses import dataclass
from math import ceil, exp, expm1, log, log1p

import numpy as np

from phase2.models.pulses import Store


@dataclass(frozen=True)
class Window:
    margin: float
    J: float
    necessary_past: int
    sufficient_past: int
    single_upper: float
    block_lower: float
    log10_min_mean: float
    log10_max_mean: float

    def by(self, n: int) -> tuple[float, float]:
        """Bounds on first opening by n opportunities, from zero."""
        if n < 0:
            raise ValueError("n must be nonnegative")
        blocks = n // (self.sufficient_past + 1)
        return -expm1(blocks * log1p(-self.block_lower)), min(1., n * self.single_upper)


def near_edge(store: Store, p: float, margin: float) -> Window:
    """Plug in the excess full width Δ=2(J-J_s) directly, avoiding subtraction."""
    _, js = store.jitter_edges(p)
    J = js + margin / 2
    if not (.5 < store.a < 1. and store.h < p < store.G < 2*p
            and 0 < margin <= 1 and 0 < J < p/2):
        raise ValueError("Expected 1/2<a<1, h<p<G<2p, 0<Δ<=1 and J_s+Δ/2<p/2")
    d = -expm1(-margin)
    n = ceil(log(8. / margin) / p)
    w = -expm1(-p)
    m = 0
    up = log(margin / (2 * J))
    lo = log(margin / (8 * J))
    for k in range(1, n + 1):
        if w > d:
            fac = min(1., -log1p(-d / w) / (2 * J))
            up += log(fac)
            m += int(fac < 1)
        lo += log(min(1., margin / (16 * J * n * w)))
        w *= exp(-p)
    if w > d:
        raise ArithmeticError("The necessary prefix is longer than the sufficient block")
    if lo < -708:
        raise ValueError("Outside double precision range for probabilities")
    return Window(margin, J, m, n, exp(up), exp(lo),
                  (-log(4.) - up)/log(10.), (log(n + 1.) - lo)/log(10.))


@dataclass(frozen=True)
class Trial:
    noise: str
    B: float
    J: float
    trials: int
    n: int
    first_miss: int
    first_start: int
    hot_last: int
    cold_last: int
    last_disagree: int
    tail_hot_fraction: float
    tail_cold_fraction: float


def paired(store: Store, p: float, J: float, mode: str, n: int, trials: int,
           rng: np.random.Generator, tail: int = 128) -> Trial:
    """Same environment, two initial conditions. No averaging across initial states.

    With 'date' sample deviations from a nominal ephemeris. With 'gap' sample
    independent differences of uniforms, preserving the law of an isolated gap.
    """
    if not (mode in {"date", "gap"} and 0 < J < p/2 and 0 < tail <= n and trials > 0):
        raise ValueError("Invalid jitter, horizon or mode")
    previous = rng.uniform(-J, J, trials)
    high = np.full(trials, store.B, dtype=float)
    low = np.zeros(trials)
    started = np.zeros(trials, dtype=bool)
    missed = np.zeros_like(started)
    top = bot = 0
    for i in range(n):
        current = rng.uniform(-J, J, trials)
        f = np.exp(-(p + current - previous))
        previous = current if mode == "date" else rng.uniform(-J, J, trials)
        high = high*f + store.a
        low = low*f + store.a
        high_on = high >= 1.
        low_on = low >= 1.
        high[high_on] = store.B
        low[low_on] = store.B
        started |= low_on
        missed |= ~high_on
        if i >= n - tail:
            top += np.count_nonzero(high_on)
            bot += np.count_nonzero(low_on)
    mismatch = np.count_nonzero(low_on != high_on)
    if (low > high).any():
        raise ArithmeticError("Common schedule violated monotonicity")
    return Trial(mode, store.B, J, trials, n, int(missed.sum()), int(started.sum()),
                 int(high_on.sum()), int(low_on.sum()), mismatch,
                 top/(tail * trials), bot/(tail * trials))
