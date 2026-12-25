"""Named appointments in two time slots, derivations 64–67.

A day has two named trials at each of n sites. Exactly n trials are early.
The first trial at site 0 may exchange times with the first at site 1 in
the prescribed direction. All finite ensemble counts below are integers.
"""
from __future__ import annotations

from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, isqrt

import numpy as np


def days(n: int) -> np.ndarray:
    """Every labelled one-day assignment. Only used on tiny instances."""
    if not 2 <= n <= 9:
        raise ValueError("enumeration intended for 2–9 sites")
    x = np.zeros((comb(2*n, n), 2*n), dtype=np.int8)
    for row, idx in enumerate(combinations(range(2*n), n)):
        x[row, list(idx)] = 1
    return x.reshape(-1, n, 2)


def cuts(n: int) -> np.ndarray:
    """All unordered nontrivial splits, oriented to include station 0."""
    if not 2 <= n <= 20:
        raise ValueError("enumeration intended for 2–20 sites")
    return ((np.arange(1, 2**n-1, 2)[:, None] >> np.arange(n)) & 1).astype(np.int16)


def path(n: int) -> np.ndarray:
    """A year with n−1 dates and a single imbalance along each successive edge."""
    if n < 2:
        raise ValueError("two endpoints needed")
    # Site order 0, 2, ..., n−1, 1. On flat days reserve 0's first slot
    # as early and 1's first slot as late.
    y = np.zeros((n-1, n, 2), np.int8)
    y[:, :, 0] = 1
    y[:, 1] = (0, 1)
    line = [0, *range(2, n), 1]
    for j, (a, b) in enumerate(zip(line, line[1:])):
        y[j, a] = 1
        y[j, b] = 0
    return y


def ballot(years: np.ndarray, band: int | None = None) -> dict[str, np.ndarray]:
    """Classify a small batch. Endpoints are the first two columns throughout.

    band limits the named-pair test only, to |2s−n| ≤ 2 band.
    """
    if years.ndim != 4 or years.shape[-1] != 2 or years.shape[1] < 1:
        raise ValueError("expected batch × day × site × 2")
    n = years.shape[2]
    if not np.isin(years, [0, 1]).all() or (years.sum((2, 3)) != n).any():
        raise ValueError("invalid early times")
    ballots = cuts(n)
    w = years.sum(-1, dtype=np.int16)-1
    z = w @ ballots.T
    one = (z != 0).sum(1) == 1
    free = ((z != 0) & one[:, None, :]).any(-1)
    ok = (ballots[:, 1] == 0)
    if band is not None:
        ok &= abs(2*ballots.sum(1)-n) <= 2*band
    moves = ((years[:, :, 0, 0] == 1) & (years[:, :, 1, 0] == 0))
    hit = ((z == 1) & (one & ok)[:, None, :] & moves[:, :, None])
    return dict(splits=(z == 0).all(1).sum(1),
                d=abs(z).sum(1).min(1), unlocked=free.sum(1),
                w=hit.sum((1, 2)), when=hit.any(2).sum(1), first=hit[:, 0].any(1))


def bounds(n: int, m: int) -> tuple[Fraction, Fraction, Fraction]:
    """L, upper bound on indivisibility, expected unordered splits (379–381)."""
    if n < 2 or m < 1:
        raise ValueError
    a = [comb(2*i, i) for i in range(n+1)]
    L = (2**n)*Fraction(2*a[n], 4**n)**m
    u = sum(comb(n, s)*(a[s]*a[n-s])**m for s in range(1, n))
    return L, min(Fraction(1), 2/L), Fraction(u, 2*a[n]**m)


def pair_moments(n: int, m: int, band: int | None = None):
    """Exact E W and E W² for k=1, W counting witnesses in a central band.

    For size s a witness includes 0 but not 1. In an ordered pair of
    witnesses the four cells have sizes r, b, c, d. h is the excess in
    the intersection. Each special day fixes two named early/late choices.
    """
    if n < 2 or m < 1:
        raise ValueError
    if band is None:
        band = isqrt(n)
    sizes = [s for s in range(1, n) if abs(2*s-n) <= 2*band]
    denom = comb(2*n, n)**m

    @cache
    def choose(u: int, t: int):
        return 0 if t < 0 or t > u else comb(u, t)

    def pair_days(e: int, f: int) -> int:
        marked = int(e or f)
        lo = max(-r+marked, e-b, f-c, e+f-d)
        hi = min(r, e+b, f+c, e+f+d-marked)
        return sum(choose(2*r-marked, r+h-marked) * choose(2*b, b+e-h)
                   * choose(2*c, c+f-h) * choose(2*d-marked, d+h-e-f)
                   for h in range(lo, hi+1))

    ew = ew2 = 0
    for s in sizes:
        first = comb(n-2, s-1)
        good = comb(2*s, s)*comb(2*n-2*s, n-s)
        ew += m * first * good**m // 4
        for t in sizes:
            if t > s:
                break
            for r in range(max(1, s+t+1-n), min(s, t)+1):
                b, c, d = s-r, t-r, n-s-t+r
                ways = first*choose(s-1, r-1)*choose(n-s-1, c)*(1 if s == t else 2)
                if m == 1:
                    ew2 += ways * pair_days(1, 1)
                    continue
                quiet = pair_days(0, 0)
                both = quiet * pair_days(1, 1)
                diff = (m-1)*pair_days(0, 1)*pair_days(1, 0)
                ew2 += ways * m * quiet**(m-2) * (both + diff)
    return Fraction(ew, denom), Fraction(ew2, denom)
