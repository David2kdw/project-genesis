"""Same isolated question about adjacent arrivals across different lifetimes.

Generate entire finite years. Sort by true dates only to *evaluate* group
membership and score each possible single question. A decoder sees no time.
Orientation witnesses are checked separately from the ambiguity bound.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import exp, sqrt
from pathlib import Path

import numpy as np

from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"traces"
SIZES = (8192, 65536)
SEED = 257404
RUNS = 64


def schedules(n):
    # Large factors make the coverage graph complete near the right end.
    for share in (.02, .1, .25, .5, .6, .75, .9, 1., 1.05):
        yield f"part_{share:g}", np.array([share*n]), (
            (1+share)/3 if share <= .5 else min(share, 1.))
    for r in (1, 2, 3, 8, 32):
        for width in ((0.,) if r == 1 else (.25, 1., 4.)):
            d = 1/(2*r+1)
            missing = d if r == 1 else d + (1/3-d)*exp(-(2*r+1)*width/(r-1))
            yield f"r{r}_a{width:g}", 24.+np.linspace(0., width, r), missing
    yield "early", np.array([24., 24.05, 25.]), (
        (1-exp(-.35))/7 + exp(-.1)*(exp(-.25)-exp(-4.75))/5 + exp(-4.85)/3)


def known_edges(times, span, old):
    left = np.searchsorted(times, times-span, side="right")
    right = np.searchsorted(times, times+span, side="left")
    same = (left[1:] == left[:-1]) & (right[1:] == right[:-1])
    a, b = old.T
    oriented = (np.max(np.diff(times)) < span and
                np.any((left[a] != left[b]) | (right[a] != right[b])))
    return same, oriented


def check(arg):
    n, trial = arg
    rng = np.random.default_rng([SEED, n, trial])
    times = np.r_[0., rng.exponential(size=n-1)].cumsum()
    # An arbitrary fixed perfect matching of names, permuted into time ranks.
    pairs = rng.permutation(n).reshape(-1, 2)
    direct = np.zeros(n-1, bool)
    adjacent = np.abs(pairs[:, 1]-pairs[:, 0]) == 1
    direct[pairs[adjacent].min(axis=1)] = True
    memo = {}
    rows = {}
    for key, periods, missing in schedules(n):
        ambiguous = ~direct
        unresolved = ~direct
        for T in periods:
            if T not in memo:
                memo[T] = known_edges(times, T, pairs)
            equal, works = memo[T]
            ambiguous = ambiguous & equal
            if works:
                unresolved = unresolved & equal
        rows[key] = (ambiguous.mean(), unresolved.mean())
    return n, rows


def run(out, workers=1):
    out.mkdir(exist_ok=True, parents=True)
    store = defaultdict(list)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for n, rec in pool.map(check, [(n, i) for n in SIZES for i in range(RUNS)]):
            for key, vals in rec.items():
                store[n, key].append(vals)
    rows = []
    for n in SIZES:
        for key, periods, missing in schedules(n):
            lo, hi = np.asarray(store[n, key]).T
            rows.append(dict(n=n, key=key, layers=len(periods),
                             start=periods.min(), end=periods.max(), years=RUNS,
                             missing_low=lo.mean(), missing_high=hi.mean(),
                             se_low=lo.std(ddof=1)/sqrt(RUNS), se_high=hi.std(ddof=1)/sqrt(RUNS),
                             largest_bracket=np.max(hi-lo), prediction=missing))
    dump(out, "expiry", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.out, args.workers)
