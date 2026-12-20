"""Exact count and silence laws for noninteracting Poisson families of pulses.

Use years and light years (c = 1) or any consistent equivalent pair. A pulse
is counted once if seen on one or more visits. Efficiencies act once per
pulse or family, persist across visits, and are independent between families.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from math import exp, fsum, isclose, isfinite
from typing import Iterable, Sequence

from scipy.stats import binom

Interval = tuple[float, float]


@dataclass(frozen=True)
class Pulse:
    """Single broadcast, timed from the common origin. Observer is static."""

    delay: float
    duration: float
    distance: float

    def __post_init__(self) -> None:
        values = (self.delay, self.duration, self.distance)
        if not all(map(isfinite, values)) or min(values) < 0 or not self.duration:
            raise ValueError("require finite delay and distance >= 0 and duration > 0")

    def reception(self, retarded: bool = True) -> Interval:
        a = self.delay + (self.distance if retarded else 0.0)
        return a, a + self.duration


def union(intervals: Iterable[Interval]) -> list[Interval]:
    """Merge overlapping or touching intervals. Endpoints have zero measure."""
    result = []
    for lo, hi in sorted(intervals):
        if not (isfinite(lo) and isfinite(hi) and lo <= hi):
            raise ValueError("invalid interval")
        if hi == lo:
            continue
        if result and lo <= result[-1][1]:
            result[-1] = (result[-1][0], max(hi, result[-1][1]))
        else:
            result.append((lo, hi))
    return result


def exposure(pulses: Sequence[Pulse], visits: Sequence[float] = (0.0,), *,
             retarded: bool = True, horizon: Interval | None = None,
             dwell: float = 0) -> tuple[float, ...]:
    """Width of origin times giving exactly m=1,2,... distinct pulse hits.

    'visits' are start times. Positive dwell counts any positive overlap
    with a visit. Zero dwell checks a single instant. An optional horizon
    restricts the allowed dates of origin, not the times of reception.
    """
    if not isfinite(dwell) or dwell < 0 or not all(map(isfinite, visits)):
        raise ValueError("require finite visits and nonnegative finite dwell")
    if horizon is not None:
        union([horizon])  # validation
    changes: dict[float, int] = defaultdict(int)
    for pulse in pulses:
        a, b = pulse.reception(retarded)
        for lo, hi in union((t - b, t + dwell - a) for t in visits):
            if horizon is not None:
                lo, hi = max(lo, horizon[0]), min(hi, horizon[1])
            if lo < hi:
                changes[lo] += 1
                changes[hi] -= 1
    widths = [0.0] * len(pulses)
    level = 0
    last = 0.0
    for time, change in sorted(changes.items()):
        if level:
            widths[level-1] += time-last
        level += change
        last = time
    return tuple(widths)


@dataclass(frozen=True)
class CountLaw:
    """rates[m-1] is the mean number of families contributing m hits."""

    rates: tuple[float, ...]

    def __post_init__(self) -> None:
        if any(x < 0 or not isfinite(x) for x in self.rates):
            raise ValueError("invalid multiplicity intensities")

    @property
    def void(self) -> float:
        return exp(-fsum(self.rates))

    def cumulant(self, order: int) -> float:
        if order < 1 or not isinstance(order, int):
            raise ValueError("expected positive integer order")
        return fsum(i**order * rate for i, rate in enumerate(self.rates, 1))

    def pmf(self, top: int) -> list[float]:
        """Exact recurrence in floating point. Returns mass through top."""
        if top < 0:
            raise ValueError("negative upper bound")
        if self.void == 0:
            raise ArithmeticError("origin mass underflows")
        p = [self.void]
        for n in range(1, top+1):
            p.append(fsum(j*x*p[n-j] for j, x in enumerate(self.rates[:n], 1)) / n)
        return p

    def thin(self, efficiency: float, *, shared: bool = False) -> CountLaw:
        if not 0 <= efficiency <= 1:
            raise ValueError("efficiency must be a probability")
        if shared or efficiency in (0, 1):
            return CountLaw(tuple(x*efficiency for x in self.rates))
        rates = [0.0] * len(self.rates)
        for m, intensity in enumerate(self.rates, 1):
            if intensity:
                for j, p in enumerate(binom.pmf(range(1, m+1), m, efficiency)):
                    rates[j] += float(p) * intensity
        return CountLaw(tuple(rates))


def cluster(rate: float, alternatives: Sequence[tuple[float, Sequence[Pulse]]],
            visits: Sequence[float] = (0.0,), *, retarded: bool = True,
            horizon: Interval | None = None, dwell: float = 0) -> CountLaw:
    """Each Poisson origin draws one independent family type from alternatives."""
    if not isfinite(rate) or rate < 0:
        raise ValueError("expected finite nonnegative rate")
    if (not isclose(fsum(w for w, _ in alternatives), 1, rel_tol=1e-12)
            or any(w < 0 for w, _ in alternatives)):
        raise ValueError("weights must form a probability distribution")
    rates = [0.0] * max(len(f) for _, f in alternatives)
    for weight, pulses in alternatives:
        for j, width in enumerate(exposure(pulses, visits, retarded=retarded,
                                             horizon=horizon, dwell=dwell)):
            rates[j] += rate * weight * width
    return CountLaw(tuple(rates))
