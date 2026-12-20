"""F3b. Extend independent histories for censored entry and loss."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import product
from math import log, sqrt
from time import monotonic

import numpy as np

from .common import read, table
from .convention_counts import compile_kernel, histories
from .formation import OUT, CONFIG
from genesis.conventions import Convention
from genesis.randomness import stream

LAST = 12000
CHECK = [120,300,1200,3000,6000,12000]
RATE = [.57,.58,.585,.59]
POWER = [4,8,12,16,20,26]


def job(args):
    kind, loc, k, n = args
    cfg = read(CONFIG)
    r = replace(Convention(**cfg["rule"]), local=loc)
    cap = 1 << k
    rng = stream(cfg["seed"], "longer", kind, str(loc), str(cap))
    retain = kind == "after"
    result, extra = histories(rng, r, cap, n, LAST, cfg["thresholds"], stop=not retain,
                              after=1000 if retain else 0)
    stop, size, first, orientation, dead, fell, loss, back, loose, strict, remains = result.T
    rows = []
    if not retain:
        # One simultaneous family for the two one-sided bounds across all
        # 25 treatment cells and all six reporting times.
        delta = sqrt(log(2*(len(RATE)*len(POWER)+1)*len(CHECK)/.05)/(2*n))
        for t in CHECK:
            a, b = np.sum((first>0)&(first<=t)), np.sum((dead>0)&(dead<=t))
            if a+b > n or np.any((dead>0)&(first>0)):
                raise ArithmeticError("entry and prior extinction cannot overlap")
            rows.append(dict(type=kind, local=loc, capacity=cap, n=n, t=t, entry=a, prior_loss=b,
                             undecided=n-a-b, lower=a/n, upper=1-b/n,
                             low_band=max(0.,a/n-delta), high_band=min(1.,1-b/n+delta)))
        return rows
    x = extra[:,0,:12]
    active = x.sum(axis=1)
    passes = (active == cap) & (np.maximum(x[:,0],x[:,10]) >= .9*cap)
    entered = first>0
    known = entered & ((first <= LAST-1000) | (dead > 0))
    live = (dead == 0) | (dead > first+1000)
    if np.any(known & (live != (active>0))) or np.any(~known & (active>0)):
        raise ArithmeticError("invalid staggered checkpoint")
    count = int(entered.sum())
    unknown = int((entered&~known).sum())
    a, b = int((active > 0).sum()), int(passes.sum())
    after = entered & (dead>0)
    summary = dict(type=kind, local=loc, capacity=cap, n=n, entered=count,
                   left=(loss>0).sum(), lost_fill=(fell>0).sum(), returns=(back>0).sum(),
                   later_death=after.sum(), end_alive=(size>0).sum(), end_agree=remains.sum(),
                   unknown1000=unknown, live1000=a, agree1000=b,
                   survival_min=a/count if count else "", survival_max=(a+unknown)/count if count else "",
                   meet_min=b/count if count else "", meet_max=(b+unknown)/count if count else "")
    return [summary]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    compile_kernel()
    t = monotonic()
    with ProcessPoolExecutor(args.workers) as pool:
        cases = [("extend", loc, k, 1024) for loc, k in product(RATE, POWER)]
        cases.append(("replicate", .57, 12, 8192))
        ret = [("after", loc, k, 1024) for loc, k in product([.57, .8],[2,3,4,5,6,8])]
        for name, tasks in (("deadlines",cases),("later",ret)):
            rows = []
            for i, group in enumerate(pool.map(job, tasks)):
                rows.extend(group)
                if i % 6 == 5 or i == len(tasks)-1:
                    print(name, i+1, round(monotonic()-t, 1), flush=True)
            table(OUT/f"{name}.csv", rows)
