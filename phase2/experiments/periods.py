"""Finite ambiguity with two uncalibrated durations (notes 45-46)."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
from pathlib import Path

import numpy as np

from ..models.periods import bounds, schedule
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"periods"
SEED = 775027
ROOT = sqrt(2.)
CASES = {"diagonal": (3., ROOT), "edge": (1.+ROOT, ROOT), "short": (2.1, ROOT),
         "third": (3., 1.5), "near": (3., 1.5+1e-7*ROOT)}


def trial(arg):
    run, case, n = arg
    rng = np.random.default_rng([SEED, run])
    L, beta = CASES[case]
    # Same relative dates for all cases. Prefixes nested as n increases.
    dates = np.r_[0., L*np.sort(rng.random(n-2)**1.5), L]
    limits = np.array([np.searchsorted(dates, dates+T)-1 for T in (1., beta)])
    blind = n <= 512
    if blind:
        perm = rng.permutation(n)
        x = dates[perm]
        dist = abs(x[:, None]-x)
        ranks, right = schedule([dist < beta, dist < 1.])
        # Fix the unresolved global direction only for comparison with oracle.
        orient = perm[ranks]
        if orient[0] > orient[-1]:
            right = n-1-np.array([np.searchsorted(col, np.arange(n)) for col in right])[:, ::-1]
            orient = orient[::-1]
        np.testing.assert_array_equal(right, limits)
        limits = right
    fit = bounds(limits)
    if blind:
        assert np.all((fit.first <= orient) & (orient <= fit.last))
    assert fit.minimum-1e-7 <= beta <= fit.maximum+1e-7
    assert np.all(fit.lo <= dates+1e-7) and np.all(dates <= fit.hi+1e-7)
    assert min(fit.inner) >= -1e-7 and max(fit.inner-fit.outer) < 1e-7
    return dict(run=run, case=case, n=n, direct=int(blind), span=L, ratio=beta,
                max_gap=max(np.diff(dates)), lower=fit.minimum, upper=fit.maximum,
                width=fit.maximum-fit.minimum, mean_lower=fit.inner.mean(),
                mean_upper=fit.outer.mean(), max_lower=fit.inner.max(),
                max_upper=fit.outer.max(), tied=np.mean(fit.first != fit.last),
                contacts=limits[1].sum()-n*(n-1)//2)


def run(out, workers=1):
    out.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        args = ((i, c, n) for n in (128, 512, 2048, 8192) for i in range(6) for c in CASES)
        dump(out, "limits", list(pool.map(trial, args)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.out, args.workers)
