"""Local access to histories with common times of expiry (notes 39-41)."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import exp, inf, log
from pathlib import Path

import numpy as np

from ..models.traces import Design, limit, tagged
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"traces"
SEED = 257079
STEPS = (0, 1, 2, 4, 8, 16, 64, -1)


def design():
    for k in (31, 127, 511, 2047):
        d = Design(k)
        for T in (1., 2., 3., 4., 5., 6., 8., log(d.S), 1.5*log(d.S), log(d.R)):
            count = 8192 if (k, T) in ((511, 4.), (511, 6.), (2047, 5.), (2047, 8.)) else 3072
            yield k, T, STEPS, count
    for k, budget in ((8191, 16), (2047, 90)):
        for h in range(1, budget) if budget == 16 else range(5, budget, 5):
            yield k, float(budget-h), (h,), 4096 if budget == 16 else 1536


def sample(arg):
    run, (k, T, steps, count) = arg
    d = Design(k)
    data = np.zeros((len(steps), count, 5))
    rng = np.random.default_rng([SEED, run])
    for j in range(count):
        pair = tagged(d.n, T, steps[-1], rng)
        for i, (h, length, twins, p, q, r) in enumerate(d.probabilities(pair, steps)):
            data[i, j] = length, twins, p, q, r
    rows = []
    for h, records in zip(steps, data, strict=True):
        lens, twins, vs, ms, rs = records.T
        v, q, r = vs.mean(), ms.mean(), rs.mean()
        a, med, b = np.quantile(lens, [.1, .5, .9])
        reach = inf if h < 0 else T*h

        def se(values):
            return values.std(ddof=1)/count**.5

        rows.append(dict(run=run, n=d.n, jobs=d.m, k=k, S=d.S, R=d.R, T=T, steps=h,
                         samples=count, p10=a, median=med, p90=b,
                         twins=twins.mean() if h else "", village=v, mesh=q, references=r,
                         se_v=se(vs), se_m=se(ms), se_r=se(rs), se_vm=se(vs-ms),
                         se_vr=se(vs-rs), scale_v=limit(exp(T)/d.S, reach/d.S),
                         scale_r=limit(exp(T)/d.R, reach/d.R, True)))
    return rows


def run(out, workers=1):
    out.mkdir(exist_ok=True, parents=True)
    times, budgets = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for rows in pool.map(sample, enumerate(design())):
            if len(rows) > 1:
                times.extend(rows)
            else:
                budgets.extend(rows)
        # Chosen after reading budgets.csv. Independent streams for the four
        # central splits. Retain the original table and run numbers unchanged.
        confirm = [(1000+T, (8191, float(T), (16-T,), 65536)) for T in (7, 8, 9, 10)]
        extra = [r[0] for r in pool.map(sample, confirm)]
    dump(out, "confirm", extra)
    dump(out, "times", times)
    dump(out, "budgets", budgets)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.out, args.workers)
