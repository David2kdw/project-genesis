"""Cross-check F1 individual dynamics, exact tiny chains and F3 census noise."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from math import sqrt
import time

import numpy as np

from .common import read, table
from .convention_counts import histories, transition, compile_kernel
from .convention_exact import exact, law, founder_law
from .formation import OUT, CONFIG
from genesis.conventions import Convention
from genesis.marks import MarkHistory, Sites, SiteRule
from genesis.randomness import stream
from genesis.formation import projected


def census_key(c):
    return tuple(np.repeat(np.arange(12), c.ravel()))


def small(cap):
    cfg = read(CONFIG)
    rule = Convention(**cfg["rule"])
    states, mat = law(rule, cap)
    Q = mat[1:, 1:]
    start = founder_law(states, cap)[1:]
    lifetime = np.linalg.solve(np.eye(len(Q))-Q, np.ones(len(Q)))
    mean = start @ lifetime
    second = start @ np.linalg.solve(np.eye(len(Q))-Q, 2*lifetime-1.)
    remaining = start.copy()
    horizon, trials = 1300, 100000
    rng = stream(cfg["seed"], "check", "tiny", str(cap))
    stats, _ = histories(rng, rule, cap, trials, horizon, cfg["thresholds"], stop=False)
    times = np.where(stats[:, 4] == 0, horizon, stats[:, 4])
    rows = []
    for t in range(horizon+1):
        if t in (1, 5, 10, 25, 50, 100, 150, horizon):
            rate = remaining.sum()
            m = np.mean((stats[:,4] == 0) | (stats[:,4] > t))
            residual = abs(rate-m)/sqrt(max(1.e-18, rate*(1-rate)/trials))
            rows.append(dict(capacity=cap, matrix=len(mat), row_error=abs(mat.sum(1)-1).max(),
                             t=t, survive=rate, finite=m, std_error=residual, mean=mean,
                             measured=times.mean(), mean_z=(times.mean()-mean)/
                             sqrt((second-mean**2)/trials), trials=trials, censored=(stats[:,4]==0).sum()))
        remaining = remaining @ Q
    return rows


def sample_sites(model, sites):
    K = len(sites)
    x = model.rng["initial"].integers(0, 2, size=K)
    w, r, k = np.array([s if s else (-1, -1, 2) for s in sites]).T
    m = np.where(k == 2, model.rng["initial"].integers(0, 2, size=K), (x+k) % 2)
    model.sites = Sites(w, r, k, x, m, np.where(w >= 0, np.arange(K), -1),
                        np.full(K, -1), np.zeros(K, dtype=bool), np.full(K,-1))
    frame = model.step()
    step = frame.summary()
    if not (step["effort"] == frame.issued.sum() and 0 <= step["delivered"] <= step["effort"]
            and step["after"] == min(K, step["delivered"])
            and np.all(frame.delivered <= frame.issued)):
        raise ArithmeticError("ticket accounting failed")
    return frame.after.census(2)


def hand(job):
    case, sites = job
    cfg = read(CONFIG)
    cap = len(sites)
    rule = replace(Convention(**cfg["rule"]), change=.07)
    expected = exact(rule, sites)
    rows = []
    for engine, trials in (("site", 24000), ("counts", 250000)):
        if engine == "site":
            model = MarkHistory(SiteRule(rule, cap), cfg["seed"]+143+case)
            cs = np.array([sample_sites(model, sites) for _ in range(trials)])
        else:
            rng = stream(cfg["seed"], "check", "assignment", str(case))
            state = np.zeros((2,2,3), dtype=np.int64)
            for site in sites:
                if site:
                    state[site] += 1
            cs = transition(rng, rule, cap, np.broadcast_to(state, (trials, 2, 2, 3)))
        observed = defaultdict(int)
        unique, counts = np.unique(cs.reshape(trials, -1), axis=0, return_counts=True)
        for c, reps in zip(unique, counts):
            observed[census_key(c)] = reps
        if set(observed)-set(expected):
            raise ArithmeticError("unreachable child census")
        for key, chance in sorted(expected.items()):
            measured = observed[key]/trials
            standard = sqrt(chance*(1-chance)/trials)
            rows.append(dict(case=case, source=str(sites), engine=engine, n=trials,
                             child=".".join(map(str,key)) or "empty", theory=chance,
                             observed=observed[key], fraction=measured,
                             mcse=standard, zscore=(measured-chance)/standard
                             if min(chance, 1-chance)*trials >= 15 else ""))
    return rows


def matching_check(local):
    cfg = read(CONFIG)
    rule = replace(Convention(**cfg["rule"]), local=local)
    cap = 1 << 24
    rng = stream(cfg["seed"], "check", "variance", str(local))
    snapshots = [1, 2, 5, 10, 15, 30, 60]
    n = 16384
    _, records = histories(rng, rule, cap, n, max(snapshots), cfg["thresholds"],
                           checkpoints=snapshots, stop=False)
    rows = []
    for t, y, gain, cov, var in projected(rule, max(snapshots)):
        if t not in snapshots:
            continue
        z = records[:, snapshots.index(t), :12].reshape(n, 2, 2, 3)
        W = (z[:,0]-z[:,1]).sum(axis=(1,2))/sqrt(cap)
        R = (z[:,:,0]-z[:,:,1]).sum(axis=(1,2))/sqrt(cap)
        m = (z[:,:,:,0]-z[:,:,:,1]).astype(float)
        K = m.sum(axis=(1,2))/sqrt(cap)
        U = (m[:,0,0]+m[:,1,1]-m[:,0,1]-m[:,1,0])/sqrt(cap)
        axis = gain/(gain @ gain)
        projection = np.column_stack((W, R, U, K)) @ axis
        for target, prediction, product in (("var_w", cov[:,0,0].sum(), W**2),
                                             ("var_r", cov[:,1,1].sum(), R**2),
                                             ("joint", cov[:,0,1].sum(), W*R),
                                             ("effective", var.sum(), projection**2)):
            observed, se = product.mean(), product.std(ddof=1)/sqrt(n)
            rows.append(dict(local=local, capacity=cap, n=n, t=t, metric=target,
                             theory=prediction, raw_moment=observed, mcse=se,
                             zscore=(observed-prediction)/se))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    compile_kernel()
    start_time = time.monotonic()
    with ProcessPoolExecutor(args.workers) as pool:
        for fn, params, name in (
            (hand, list(enumerate([[(0,0,0), (1,0,1), None],
                                   [(1,0,0), (1,1,1), (0,1,2)],
                                   [(1,1,2), None, None]])), "assignments"),
            (small, [1, 2, 3], "tiny"),
            (matching_check, [.5, .57, .59], "noise")):
            table(OUT/f"{name}.csv", (r for group in pool.map(fn, params) for r in group))
            print(name, round(time.monotonic()-start_time, 2), flush=True)
