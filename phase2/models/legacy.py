"""Fixed daily totals, different histories. Exact finite calculations for note 29."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import comb


@dataclass(frozen=True)
class Evidence:
    correct: Q  # top-ranked index, ties broken uniformly
    extra: Q  # gain tomorrow over guessing, using this index alone
    later: Q  # new sign, one calibration, one trial at that index


@lru_cache(maxsize=None)
def evidence(n: int, m: int, error: Q):
    """First n mixed days, known dates, iid error only in the old task.

    Letters seen every day. Score each location by the absolute correlation
    with order, then use the orientation given by its signed correlation.
    A nonzero noise level calls for allowing some earlier mistakes.
    """
    e = Q(error)
    if not 0 <= e < Q(1, 2) or m < 1 or n < 0:
        raise ValueError
    pick = {}
    low = Q(0)
    for k in range(n % 2, n+1, 2):
        tie = Q(comb(n, (n+k)//2)*(1+(k != 0)), 2**n)
        pick[k] = ((low+tie)**m-low**m)/(m*tie)
        low += tie

    right = edge = Q(0)
    for bad in range(n+1):
        signed = n-2*bad
        probability = comb(n, bad)*e**bad*(1-e)**(n-bad)
        match = probability*pick[abs(signed)]
        right += match
        edge += match*((signed > 0)-(signed < 0))
    return Evidence(right, edge*(1-2*e)/2, (1+right)/2)


def calendars(length: int, sites: int):
    """One long spell vs the same spell, site by site, D days each."""
    if sites < 1 or length < 1:
        raise ValueError
    return {"one": [(0, sites*length)]+[(i*length, i*length) for i in range(1, sites)],
            "many": [(i*length, (i+1)*length) for i in range(sites)]}


def position_counts(pairs, day):
    """Counts of old/old, new/old, new/new, preserving which side went first."""
    if any(b < a for a, b in pairs):
        raise ValueError("switch A first or both together")
    return tuple(sum(i == (day >= a)+(day >= b) for a, b in pairs) for i in range(3))
