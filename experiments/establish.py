"""F3. Frozen grid on first establishment, fixed-horizon occupancy and loss."""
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


def wilson(x, n, z=1.959963984540054):
    center = (x+z*z/2)/(n+z*z)
    dist = z*sqrt(x*(1-x/n)+z*z/4)/(n+z*z)
    return max(0., center-dist), min(1., center+dist)


def launch(spec):
    cfg, kind, loc, power = spec
    path = kind == "history"
    rule = replace(Convention(**cfg["rule"]), local=loc)
    K = 1 << power
    n = cfg[{"history":"history_worlds","primary":"worlds","control":"controls_worlds"}[kind]]
    times = cfg["checkpoints"] if path else []
    rng = stream(cfg["seed"], "formation", kind, str(loc), str(K))
    result, all_t = histories(rng, rule, K, n, cfg["horizon"], cfg["thresholds"],
                              checkpoints=times, stop=not path)
    stop, size, first, orientation, extinct, fell, loss, back, loose, strict, remains = result.T
    yes = first > 0
    if np.any((orientation != 0) != yes) or np.any(first > stop) or np.any(
           (size == 0) != (extinct > 0)) or np.any(yes & ((loose == 0) | (loose > first))):
        raise ArithmeticError("inconsistent first-entry bookkeeping")
    hit = int(yes.sum())
    lo, hi = wilson(hit, n)
    if hit:
        q10, q50, q90 = np.quantile(first[yes], [.1, .5, .9])
    else:
        q10 = q50 = q90 = ""
    summary = dict(kind=kind, local=loc, capacity=K, trials=n, entered=hit,
                   fraction=hit/n, lo=lo, hi=hi, positive=(orientation > 0).sum(),
                   negative=(orientation < 0).sum(), failed_first=((extinct > 0) & ~yes).sum(),
                   censored=((extinct == 0) & ~yes).sum(), q10=q10, median=q50, q90=q90)
    if not path:
        delta = sqrt(log(2*len(cfg["powers"])*len(cfg["locals"])/.05)/(2*n))
        summary.update(sim_lo=max(0.,hit/n-delta) if kind=="primary" else "",
                       sim_hi=min(1.,hit/n+delta) if kind=="primary" else "")
        return summary, []
    if np.any((strict > 0) & ((first == 0) | (strict < first))):
        raise ArithmeticError("strict criterion precedes weaker one")
    summary.update(loose=(loose > 0).sum(), strict=(strict > 0).sum(),
                   left=(loss > 0).sum(), fill_lost=(fell > 0).sum(),
                   returned=(back > 0).sum(), later_empty=((extinct > 0) & yes).sum(),
                   survives=(size > 0).sum(), meets=remains.sum(), density=np.mean(size/K))
    snapshots = []
    for j, t in enumerate(times):
        x = all_t[:, j]
        counts = x[:, :12].reshape(n, 2, 2, 3)
        prior, plus = x[:,12:].T
        mass = counts.sum(axis=(1,2,3))
        coherent = np.maximum(counts[:,0,0,0], counts[:,1,1,1])
        source = counts[:,0].sum(axis=(1,2))
        readers = counts[:,:,0].sum(axis=(1,2))
        valid = counts[:,:,:,:2].sum(axis=(1,2,3))
        seen = counts[:,:,0,0].sum(axis=1)+counts[:,:,1,1].sum(axis=1)
        # Chance matches per site with independently selected previous writer.
        public = ((readers.astype(float)*plus+(mass-readers)*(prior-plus))/np.maximum(1,prior))
        if (np.any(public > mass+1.e-7) or np.any(seen > valid)
            or np.any(valid > prior) or (t == cfg["horizon"] and not np.all(size == mass))):
            raise ArithmeticError("assignment counts inconsistent")
        match_prob = .5*(mass-valid)+rule.same*seen+(1-rule.same)*(valid-seen)
        expected = rule.reset*(match_prob-rule.setting*mass)
        values = dict(live=mass>0, density=mass/K, fill=mass==K, aligned=coherent/K,
                      valid=valid/K, matched=seen/K, actual_excess=(seen-.5*valid)/K,
                      public=public/K, public_excess=(public-.5*mass)/K,
                      writer_bias=(2*source-mass)/K, reader_bias=(2*readers-mass)/K,
                      expected_work=expected/K)
        block = dict(local=loc, capacity=K, trials=n, time=t)
        for name, vector in values.items():
            block[name] = np.mean(vector)
            block["se_"+name] = np.std(vector, ddof=1)/sqrt(n)
        snapshots.append(block)
    return summary, snapshots


def run(workers):
    cfg = read(CONFIG)
    compile_kernel()
    t = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        for experiment, name in (("primary", "entry"), ("control", "limits"),
                                 ("history", "horizons")):
            rates = cfg[{"primary":"locals","control":"controls","history":"history_locals"}[experiment]]
            caps = cfg["history_powers" if experiment == "history" else "powers"]
            jobs = [(cfg, experiment, local, p) for local, p in product(rates, caps)]
            summaries, profiles = [], []
            for summary, records in pool.map(launch, jobs):
                summaries.append(summary)
                profiles.extend(records)
                if len(summaries) % len(caps) == 0:
                    print(experiment, summary["local"], round(monotonic()-t, 1), flush=True)
            table(OUT/f"{name}.csv", summaries)
            if profiles:
                table(OUT/"snapshots.csv", profiles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args().workers)
