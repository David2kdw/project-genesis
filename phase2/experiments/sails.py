"""Numerical examples for note 20. No trajectory sampling or model fitting."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from math import comb, floor, log, log2, sqrt
from pathlib import Path

from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "sails"


def same_orientation(n, k, budget, demands):
    """Attainable block success with k independent groups and no rewiring."""
    if not 0 < k <= n or not 0 < demands <= n or budget < 0:
        raise ValueError("need 1..n groups and tasks, and a nonnegative budget")
    return Q(1, 2**max(0, demands - (n - k + budget)))


def mean_force(g):
    if g < 1 or g % 2 == 0:
        raise ValueError("a common beam needs a positive odd number of pulls")
    return Q(g * comb(g - 1, g // 2), 2**(g - 1))


def entropy(x):
    if not 0 <= x <= 1:
        raise ValueError("expected a probability")
    if x == 0 or x == 1:
        return 0.0
    return -x * log2(x) - (1 - x) * log2(1 - x)


def recent_error(m, p, bits=1):
    if m <= 0 or not 0 <= p <= Q(1, 2) or bits < 1:
        raise ValueError("invalid sample count, flip probability or read width")
    rho = 1 - 2*Q(p)
    if rho == 1:
        return Q(0)
    full, remainder = divmod(m, bits)
    reliability = bits * (1 - rho**full) / (1 - rho) + remainder * rho**full
    return (1 - reliability / m) / 2


def largest_direct(n, p, target, bits=1):
    if n < 1 or not 0 <= target < Q(1, 2):
        raise ValueError("use a positive size and an average error below 1/2")
    low, high = 1, n + 1
    while low + 1 < high:
        mid = (low + high) // 2
        if recent_error(mid, p, bits) <= target:
            low = mid
        else:
            high = mid
    return low


def memory_bound(n, p, trials=None, bits=1):
    """Note 20, eq. 100. trials=None takes the long-morning bound."""
    if n < 1 or bits < 1 or not 0 <= p <= Q(1, 2):
        raise ValueError("invalid physical parameters")
    if trials is not None and trials < 0:
        raise ValueError("negative morning length")
    c = (1 - 2*Q(p))**2
    if c == 1:
        return Q(n if trials is None else min(n, bits * trials))
    return min(Q(n), bits * (1 - (0 if trials is None else c**trials)) / (1 - c))


def generate(out):
    out.mkdir(parents=True, exist_ok=True)
    n = 81
    dump(out, "beams", [
        dict(n=n, groups=b, per_beam=n//b,
             net_mean=float(b * mean_force(n//b)),
             upper_any_queries=min(float(n), sqrt(2*n*b*log(2))))
        for b in (1, 3, 9, 27, 81)
    ])
    dump(out, "orientation", [
        dict(n=n, independent_orientations=k, trial_bits=b, demands=m,
             exact_block_success=str(same_orientation(n, k, b, m)))
        for k in (1, 9, n) for b in (0, 1, 9) for m in (1, 9, 10, 80, 81)
    ])
    rows = []
    n, target = 1024, Q(1, 10)
    for p in map(Q, ("0", ".0005", ".002", ".005", ".02", ".05", ".2", ".5")):
        m = largest_direct(n, p, target)
        for t in (1, 10, 47, 100, 1000, None):
            capacity = memory_bound(n, p, t)
            limit = min(n, floor(float(capacity) / (1 - entropy(float(target)))))
            tested = min(m, t) if t is not None else m
            rows.append(dict(n=n, target_average_error=float(target), flip=float(p),
                             trials=t if t is not None else "limit", bits_per_trial=1,
                             information_bound=float(capacity), max_direct=tested,
                             average_direct_error=float(recent_error(tested, p)),
                             upper_any=limit))
    dump(out, "changing", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    generate(parser.parse_args().out)
