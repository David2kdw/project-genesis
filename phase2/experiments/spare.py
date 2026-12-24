"""Follow-up: change how many whole pulses fit, holding prior cohorts fixed."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import mean, stdev

import numpy as np

from phase2.experiments.paths import STEPS, generator
from phase2.experiments.tables import dump
from phase2.models.sweep import Setup, diagnostic, generation, perturb, success

ROOT = Path(__file__).resolve().parents[1]
S = Setup()
PERIOD = 60
CONDITIONS = ((24, False), (27, False), (24, True))


def launch(width, budget, pool, rng):
    """Pool only the remainders of equal-width groups. Discard sub-pulse tails."""
    copies = budget//width
    if pool:
        for w, count in zip(*np.unique(width, return_counts=True)):
            extra = int(count) * (budget % int(w)) // int(w)
            if extra:
                take = rng.choice(np.flatnonzero(width == w), extra, replace=False)
                copies[take] += 1
    return copies


def advance(x, budget, m, pool, rng):
    if not x.shape[1]:
        return x
    y = perturb(x, S, rng)
    times = launch(y[0]+1, budget, pool, rng)
    produced = rng.binomial(times, success(m)[tuple(y)])
    total = int(produced.sum())
    if total <= S.capacity:
        return np.repeat(y, produced, axis=1)
    chosen = rng.choice(total, S.capacity, replace=False)
    return y[:, np.searchsorted(produced.cumsum(), chosen, side="right")]


def split(j):
    x = S.grid.blank(S.capacity)
    preparation = generator(6, j)
    for m in STEPS[:5]:
        for _ in range(PERIOD):
            x, _, _ = generation(x, m, S, preparation)
    eligible = x.shape[1] >= S.capacity//2
    if not eligible:
        return [dict(replica=j, eligible=0, starting=x.shape[1], budget=None,
                     pool=None, m=None, live=None, pass_share=None, q_mean=None)]
    rows = []
    for budget, pool in CONDITIONS:
        for m in (64, 128):
            rng = generator(7, j, budget, int(pool), m)
            y = x
            for _ in range(PERIOD):
                y = advance(y, budget, m, pool, rng)
            d = diagnostic(y)
            rows.append(dict(replica=j, eligible=1, starting=x.shape[1], budget=budget,
                             pool=int(pool), m=m, live=y.shape[1],
                             pass_share=d["latent"] if d else 0.,
                             q_mean=d["with_dozen"]/2 if d else 0.))
    return rows


def describe(rows):
    out = []
    for budget, pool in CONDITIONS:
        sets = [{z["replica"]: z for z in rows if z["budget"] == budget
                 and z["pool"] == pool and z["m"] == m} for m in (64, 128)]
        if sets[0].keys() != sets[1].keys() or not sets[0]:
            raise ArithmeticError("Missing or unpaired histories")
        for field in ("pass_share", "q_mean"):
            a = [z[field] for z in sets[0].values()]
            b = [sets[1][j][field] for j in sets[0]]
            d = [float(y-x) for x, y in zip(a, b)]
            out.append(dict(budget=budget, pool=int(pool), quantity=field, pairs=len(d),
                            m64=mean(a), m128=mean(b), delta=mean(d),
                            paired_se=stdev(d)/len(d)**.5 if len(d) > 1 else None,
                            increases=sum(v > 0 for v in d), decreases=sum(v < 0 for v in d)))
    return out


def peaks():
    rows = []
    w = np.arange(1, 25)[:, None, None, None]
    target = success(1024)[11] > .5
    for b in (24, 27):
        for m in (64, 128):
            r = success(m)*(b//w)
            best = r == r.max()
            rows.append(dict(budget=b, m=m, max_factor=r.max(), types=best.sum(),
                             also_pass=int((best & target).sum())))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"paths")
    cli.add_argument("--workers", type=int, default=1)
    cli.add_argument("--repeats", type=int, default=128)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.workers) as pool:
        rows = [x for part in pool.map(split, range(args.repeats)) for x in part]
    dump(args.out, "spare", rows)
    dump(args.out, "contrast", describe(rows))
    dump(args.out, "peaks", peaks())


if __name__ == "__main__":
    main()
