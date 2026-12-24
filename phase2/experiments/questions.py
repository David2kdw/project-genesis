"""Independent finite checks of the probing and least-score path bounds."""
from __future__ import annotations

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.questions import bound, brute, capacity, floor_score, tune

ROOT = Path(__file__).resolve().parents[1]
P = 11/1024
SEED = 220124061


def batches():
    rows = []
    for r in range(1, 13):
        first = next(w for w in range(1, 1026) if capacity(1024, w, r) == 1024)
        efficiency, least = max((Fraction(capacity(1024, w, r), 1024*w), -w)
                                for w in range(1, first+1))
        rows.append(dict(rounds=r, can_guarantee_at=first,
                         capacity12=capacity(1024, 12, r),
                         capacity24=capacity(1024, 24, r),
                         best_rate_cost=-least, upper_factor=float(24*efficiency)))
    return rows


def exhaustive():
    rows = []
    for m in range(2, 10):
        for flip in [False, True]:
            for w in range(1, 8):
                for r in range(1, min(w, 5)+1):
                    exact = brute(m, w, r, flip)
                    pred = capacity(m, w, r, flip)
                    if exact != pred:
                        raise AssertionError((m, w, r, flip))
                    rows.append(dict(m=m, flip=int(flip), cost=w, rounds=r,
                                     by_states=exact, by_formula=pred))
    return rows


def tuning():
    rows = []
    for flip in [0, 1]:
        answers = [tune(theta, flip) for theta in range(1, 1025)]
        a, b = (np.asarray(answers) == np.arange(1, 1025)[:, None]).sum(axis=0)
        if (a, b) != (1024, 11):
            raise AssertionError("Different numbers correct")
        rows.append(dict(polarity=flip, total=1024, successive=a, prechosen=b))
    return rows


def distributions(last: int):
    """CDF of minimum score at depth n on the i.i.d. complete binary tree."""
    cdf = np.ones(1)
    yield cdf
    for n in range(1, last+1):
        v = np.empty(n+1)
        v[:-1] = P*cdf
        v[n] = P
        v[1:] += (1.-P)*cdf
        cdf = v*(2.-v)  # avoids subtracting two numbers near one
        yield cdf


def profiles():
    rows = []
    for n, cdf in enumerate(distributions(8192)):
        if n not in (1, 3, 6, 10, 20, 50, 100, 200, 500, 1000, 2000, 4096, 8192):
            continue
        k = n*7//10
        q10, q50, q90 = np.searchsorted(cdf, [.1, .5, .9])
        rows.append(dict(depth=n, q10=q10, median=q50, q90=q90, median_share=q50/n,
                         limit=floor_score(), cutoff=k, prob_at_most=cdf[k],
                         any_rule_bound=bound(n, k)))
    return rows


def sample_min(rng, depth: int, count: int) -> np.ndarray:
    """Simulate all edges in each full tree and compare paths bottom up."""
    hist = np.zeros(depth+1, dtype=np.int64)
    for start in range(0, count, 128):
        size = min(128, count-start)
        score = np.zeros((size, 2**depth), dtype=np.uint8)
        for j in range(depth, 0, -1):
            # Each edge is a complete two-polarity trial reduced by tuning().
            score += rng.integers(1024, size=score.shape, dtype=np.uint16) >= 11
            score = np.minimum(score[:, ::2], score[:, 1::2])
        hist += np.bincount(score[:, 0], minlength=depth+1)
    return hist


def checks():
    rng = np.random.Generator(np.random.PCG64(SEED))
    rows = []
    for n, cdf in enumerate(distributions(12)):
        if n not in (3, 6, 9, 12):
            continue
        count = 20000
        hist = sample_min(rng, n, count)
        for i, frac in enumerate(np.cumsum(hist)/count):
            rows.append(dict(depth=n, k=i, trees=count, draw_count=hist[i],
                             simulated_cdf=frac, recursion_cdf=cdf[i]))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"questions")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for exp in (batches, exhaustive, tuning, profiles, checks):
        dump(args.out, exp.__name__, exp())


if __name__ == "__main__":
    main()
