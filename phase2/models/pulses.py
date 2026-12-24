"""An inert, threshold-gated store. No time step. See theory/03-calendar.md."""
from __future__ import annotations

from dataclasses import dataclass
from math import exp, isfinite, log
from typing import Iterable, Mapping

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
    opening: float
    shift: float
    pending: tuple[float, ...]

    @property
    def opened(self) -> bool:
        """Exact for a hard gate. A half-opening classification at positive width."""
        return self.opening >= .5


def adjust(store: Store, first: Iterable[float], period: float, count: int,
           gain: float, reset_after: int | None = None, *,
           previous: tuple[float, float, float] | None = None,
           extra: Mapping[int, float] | None = None, rule: str = "pair",
           width: float = 0.) -> list[Event]:
    """Schedule (22) and explicit variants. first holds k absolute dates.

    previous gives the time, post-pulse quantity and opening fraction just
    before this run. By default there is no prehistory. Clearing q after a
    chosen pulse leaves the committed dates and the last opening flag intact.
    extra is added to the small supply, once per specified zero-based index.
    For width>0, both capture and the permission to adjust are graded.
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
    if rule not in {"pair", "current", "prior", "always", "fixed"} or not 0 <= width < np.inf:
        raise ValueError("Invalid adjustment rule or smoothing width")
    extra = extra or {}
    if any(not 0 <= j < count or not 0 <= v < np.inf for j, v in extra.items()):
        raise ValueError("Invalid extra input")
    p = period / k
    # Without prehistory the first event has no measurable preceding interval.
    # Use p only to make a first correction zero, whatever the rule.
    last_date, q, last = previous or (dates[0] - p, 0., 0.)
    if not (last_date < dates[0] and isfinite(last_date)
            and 0 <= q <= store.B and 0 <= last <= 1):
        raise ValueError("Invalid previous event")
    result = []
    for i in range(count):
        t = dates[i]
        gap = t - last_date
        pre = q * exp(-gap)
        y = min(store.B, pre + store.a + extra.get(i, 0.))
        if width:
            opening = float(expit((y - 1) / width))
        else:
            opening = float(y >= 1.)
        q = y + (store.B - y) * opening
        coeff = {"pair": opening * last, "current": opening, "prior": last,
                 "always": 1., "fixed": 0.}[rule]
        shift = gain * (p - gap) * coeff
        nxt = t + period + shift
        if nxt <= dates[-1]:
            raise ValueError("Overtaking would occur outside the proved regime")
        dates.append(nxt)
        result.append(Event(i, t, pre, q, opening, shift, tuple(dates[i+1:])))
        last, last_date = opening, t
        if reset_after == i:
            q = 0.
    return result


def pending_cycle(event: Event, period: float) -> tuple[float, ...]:
    """Order repeated without further corrections. The wrap is essential."""
    t = event.pending
    return tuple(v - u for u, v in zip(t, t[1:] + (t[0] + period,)))


@dataclass(frozen=True)
class Settling:
    steps: int
    first_open: int | None
    first_tenth: int | None
    close: bool
    spread: float
    tail_opening: float


def soft_clock(width: float, limit: int, *, store: Store = Store(), gain: float = .4,
               p: float = 2., s: float = .2, tolerance: float = 1.e-7) -> Settling:
    """Independent long run, triple (24), no gifts, in relative coordinates.

    y contains the phase deviations of the last event and the three upcoming
    ones. This avoids subtracting absolute dates of order millions to recover
    displacements much smaller than one. Integrate to limit or small spread.
    """
    if not (0 < width < np.inf and 0 < gain < 1 and 0 < s < p and limit > 0):
        raise ValueError("Check smoothing width, gain, initial spacing and limit")
    q, prev = store.B, 1.
    a, b = store.a, store.B
    y = [0., p - s, 0., 0.]
    first = tenth = None
    tail = [0.] * 30
    for i in range(limit):
        j = i % 4
        u, v = y[j], y[(j + 1) % 4]
        y0 = min(b, q * exp(-(p + v - u)) + a)
        arg = (1. - y0) / width
        f = 1. / (1. + exp(arg)) if arg < 700. else exp(-arg)
        # Positive logistic tails can round to zero in machine arithmetic.
        # The reported runs avoid this regime at small y0.
        q = y0 + (b - y0) * f
        y[j] = v + gain * f * prev * (u - v)
        prev = f
        tail[i % 30] = f
        if first is None and i % 3 == 0 and f >= .5:
            first = i + 1
        spread = max(y) - min(y)
        if tenth is None and spread <= .1:
            tenth = i + 1
        if spread <= tolerance:
            break
    return Settling(i + 1, first, tenth, spread <= tolerance, spread,
                    sum(tail) / min(i + 1, 30))
