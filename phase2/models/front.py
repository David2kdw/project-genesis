"""A single use of the race model, one independent observer per station pair.

A good local clock removes a shared early/late shift from one signal.
A receiver is scored on anticipating *order*, before either signal arrives.
See notes 26-28 for the conditions under which a new prediction is valuable.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, floor, isfinite

HALF = Q(1, 2)


@dataclass(frozen=True)
class Pair:
    """Lengths are in signal-days. A positive lag means A normally arrives first."""
    lag: float = 1/16
    jitter: float = 1/8
    speed: float = 1/8  # adoption wave relative to signal

    def __post_init__(self):
        if not (0 < self.jitter < .25 and 0 < self.speed <= 1 and
                0 < abs(self.lag) < 1-2*self.jitter and abs(self.lag) != self.jitter):
            raise ValueError("distinct unambiguous orders, unambiguous days, positive speed")

    @property
    def sensitive(self):
        return abs(self.lag) < self.jitter

    def times(self, day, weather, start_a, start_b):
        """Subtract the constant A travel time from both arrival times."""
        if weather not in (-1, 1):
            raise ValueError
        a = day + (day < start_a)*weather*self.jitter
        b = day + (day < start_b)*weather*self.jitter + self.lag
        return a, b

    def ordinary_first(self, day, weather, start_a, start_b):
        a, b = self.times(day, weather, start_a, start_b)
        return (b > a) == (self.lag > 0)

    def exposure(self, distance_a, distance_b, phase, horizon=None):
        if not (0 <= phase < 1 and min(distance_a, distance_b) >= 0 and
                all(map(isfinite, (distance_a, distance_b)))):
            raise ValueError
        if horizon is not None and (not isinstance(horizon, int) or horizon < 0):
            raise ValueError
        if not self.sensitive:
            return 0
        a, b = (floor(d/self.speed+phase) for d in (distance_a, distance_b))
        if horizon is not None:
            a, b = min(a, horizon), min(b, horizon)
        return abs(a-b)


def reader_advantage(d):
    """Best expected gain over one half for d equally credible signed cues."""
    if d < 1:
        raise ValueError
    k = d//2
    return Q(comb(2*k, k), 2*4**k)


@lru_cache(maxsize=None)
def retirement_cost(d):
    """Failures after order is permanently ordinary, with d possible rules.

    One orientation per distinct surviving cue. Continue until no hypothesis
    has survived all trials, then use the ordinary order permanently.
    """
    if d < 0:
        raise ValueError
    if not d:
        return Q(0)
    return (2**(d-1) + sum(comb(d, j)*retirement_cost(j) for j in range(d))) / Q(2**d-1)


@dataclass(frozen=True)
class Reading:
    extra: Q  # tomorrow's expected gain over chance if disorder continues
    unique: Q  # chance, after today's feedback, only the true cue and sign remain
    retained: Q  # probability of recovering the cue index, not its polarity
    late_loss: Q  # expected cost if disorder ends now, without announcement


@lru_cache(maxsize=None)
def after(m, days):
    """Observation after days of mixed order, all local cues seen each day."""
    if days < 0 or m < 1:
        raise ValueError
    if days == 0:
        # No orientation selected. First ordinary result leaves one for each cue.
        return Reading(Q(0), Q(0), Q(1, m), HALF + retirement_cost(m))
    p = Q(1, 2**(days-1))
    probabilities = [comb(m-1, k)*p**k*(1-p)**(m-1-k) for k in range(m)]
    extra = sum(r*reader_advantage(k+1) for k, r in enumerate(probabilities))
    late = sum(r*retirement_cost(k+1) for k, r in enumerate(probabilities))
    keep = sum(r/(k+1) for k, r in enumerate(probabilities))
    return Reading(extra, probabilities[0], keep, late)


@dataclass(frozen=True)
class Window:
    gross: Q  # improvement over chance, if forecast every day
    informed: Q  # value of access knowing both dates, can decline
    surprised: Q  # mandatory investment after first reversal, end unannounced
    learned: Q  # uniquely identified by the end in the surprised policy
    kept: Q  # index picked from the last nonempty set, default uniform if no investment


def values(nmax=32, m=16, fee=Q(4)):
    """Return exact values for every length of mixed period from 0 to nmax."""
    fee = Q(fee)
    if nmax < 0 or m < 1 or fee < 0:
        raise ValueError
    rows = [Window(Q(0), Q(0), Q(0), Q(0), Q(1, m))]
    for t in range(1, nmax+1):
        old = rows[-1]
        prev = after(m, t-1)
        gross = old.gross + prev.extra
        # The first day is ordinary with prob 1/2. Otherwise buy the sensor
        # for the remaining t-1 days and incur all mistakes after the repair.
        blind = (old.surprised + old.gross - fee - prev.late_loss) / 2
        learned = (old.learned + prev.unique) / 2
        kept = (old.kept + prev.retained) / 2
        rows.append(Window(gross, max(Q(0), gross-fee), blind, learned, kept))
    return tuple(rows)


def bargain(streak):
    """Optimal stationary trade-off for known weather, but unknown retirement.

    Follow a contrary forecast except after 'streak' or more ordinary days.
    Revert completely after the first observed violation of the forecast.
    """
    if not isinstance(streak, int) or streak < 0:
        raise ValueError
    err = Q(1, 2**(streak+1))
    return err, 1 - (streak+2)*err
