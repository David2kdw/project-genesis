"""An inert, threshold-gated store. No time step. See theory/03-calendar.md."""
from __future__ import annotations

from dataclasses import dataclass
from math import exp, isfinite, log
from typing import Iterable

import numpy as np
from scipy.special import expit


@dataclass(frozen=True)
class Store:
    """Time in free decay constants, quantity in gate thresholds."""
    a: float = .6
    B: float = 8.

    def __post_init__(self) -> None:
        if not (0 < self.a < 1 < self.B < np.inf):
            raise ValueError("Need 0 < a < 1 < B < infinity")

    @property
    def G(self) -> float:
        return log(self.B / (1 - self.a))

    @property
    def h(self) -> float:
        return -log(1 - self.a)

    @property
    def pair_gap(self) -> float:
        return log(self.a / (1 - self.a))

    def cold_equal(self, p: float) -> float:
        """Passive peak at equal spacing, whether or not the gate opens."""
        return self.a / (-np.expm1(-p))

    def delay_to_start(self, p: float, q: float) -> float:
        """Second of the two pulses, conditioned on missing the first. Eq. (21)."""
        return p + log((1 - self.a - q * exp(-2*p)) / self.a)

    def jitter_edges(self, p: float) -> tuple[float, float]:
        """Half-widths of iid uniform date noise for interrupting, restarting."""
        return (self.G - p) / 2, log((1 - self.a) * np.expm1(p) / self.a) / 2

    def pulse(self, q: float, gap: float) -> tuple[float, bool]:
        if not 0 <= q <= self.B or not 0 < gap < np.inf:
            raise ValueError("Invalid stored quantity or nonpositive gap")
        y = q * exp(-gap) + self.a
        return (self.B, True) if y >= 1 else (y, False)

    def response(self, q, gap, width: float = 0.):
        """Vectorized reset, optionally softened with a monotone logistic gate.

        width=0 gives exactly (16). The charged fraction is continuous at width>0.
        """
        if not (0 <= width < np.inf):
            raise ValueError("width must be finite and nonnegative")
        y = np.minimum(self.B, q * np.exp(-np.asarray(gap)) + self.a)
        if width == 0:
            return np.where(y >= 1., self.B, y)
        return y + (self.B - y) * expit((y - 1.) / width)

    def calendar(self, gaps: Iterable[float]) -> Calendar:
        g = np.asarray(tuple(gaps), dtype=float)
        if not (g.size and g.ndim == 1 and (g > 0).all() and np.isfinite(g).all()):
            raise ValueError("Give one positive interval per event in a cycle")
        # One passive tour from zero satisfies end = exp(-T)*start + z.
        z = 0.
        for dt in g:
            z = z * exp(-dt) + self.a
        z /= -np.expm1(-g.sum())
        peak = z
        for dt in g:
            z = z * exp(-dt) + self.a
            peak = max(peak, z)
        cap = self.B * (-np.expm1(-g)).sum()
        return Calendar(float(peak), float(self.G - g.max()), float(cap))

    def trace(self, dates: Iterable[float], start: float = 0.) -> list[float]:
        """Start just after time zero. The first input must have a positive date."""
        t, q, qs = 0., start, []
        for nxt in dates:
            q, _ = self.pulse(q, nxt - t)
            qs.append(q)
            t = nxt
        return qs


@dataclass(frozen=True)
class Calendar:
    peak: float
    slack: float
    harvest_bound: float

    @property
    def starts(self) -> bool:
        return self.peak > 1.

    @property
    def sustains(self) -> bool:
        return self.slack >= 0.


@dataclass(frozen=True)
class Event:
    """After event i, one future date per source has been committed."""
    i: int
    time: float
    pre: float
    post: float
    opened: bool
    shift: float
    pending: tuple[float, ...]


def adjust(store: Store, first: Iterable[float], period: float, count: int,
           gain: float, reset_after: int | None = None) -> list[Event]:
    """Causal recurrent scheduling (22). First cycle has absolute event dates.

    Clearing q just after a chosen pulse does not touch any committed dates.
    No edits to the base period, release counts, reference gap or input sizes.
    """
    dates = [float(d) for d in first]
    k = len(dates)
    if (k < 2 or not (0 <= gain < 1 and 0 < period < np.inf)
            or not all(isfinite(d) for d in dates)
            or not all(a < b for a, b in zip(dates, dates[1:]))
            or dates[-1] - dates[0] >= period):
        raise ValueError("Expected one ordered cycle, at least two dates, 0 <= gain < 1")
    if reset_after is not None and not 0 <= reset_after < count:
        raise ValueError("Reset outside observation horizon")
    p = period / k
    q, last = 0., False
    result = []
    for i in range(count):
        t = dates[i]
        gap = t - dates[i-1] if i else p
        pre = q * exp(-gap)
        q, opened = store.pulse(q, gap)
        shift = gain * (p - gap) if opened and last else 0.
        nxt = t + period + shift
        if nxt <= dates[-1]:
            raise ValueError("Overtaking would occur outside the proved regime")
        dates.append(nxt)
        result.append(Event(i, t, pre, q, opened, shift, tuple(dates[i+1:])))
        last = opened
        if reset_after == i:
            q = 0.
    return result


def pending_cycle(event: Event, period: float) -> tuple[float, ...]:
    """Order repeated without further corrections. The wrap is essential."""
    t = event.pending
    return tuple(v - u for u, v in zip(t, t[1:] + (t[0] + period,)))
