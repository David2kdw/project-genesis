"""Whose evidence survives the snow? Exact censuses plus first visits."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import comb, lgamma, log
from pathlib import Path

import numpy as np

from ..models.orders import (NoDirectory, census, comparable, erase, explore, guess,
                             jobs, reference_entropy, without_names)
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "orders"
SEED = 5543109
KINDS = ("villages", "references", "mesh")
CENSUS = ((256, 32), (1024, 32), (4096, 24), (16384, 12))
VISITS = ((256, 512), (4096, 512), (65536, 512), (1048576, 256), (16777216, 128))


def snapshot(arg):
    n, rep = arg
    k = round(log(n)**2/2)
    N = comb(n, 2)
    rng = np.random.default_rng([SEED, n, rep])
    days = rng.permutation(n)
    random_loss = rng.choice(n, k, replace=False)
    ties = rng.permutation(n)
    notes, curves = [], []
    for code, kind in enumerate(KINDS):
        rng = np.random.default_rng([SEED, n, rep, code+1])
        key = dict(n=n, k=k, rep=rep, design=kind)
        a, b = jobs(kind, days, k, rng)
        m = len(a)
        hits, novel, deg = guess(n, a, b)
        hist = census(n, a, b)
        F, two = hist[-1], hist[min(len(hist)-1, 1)]
        for j, q in enumerate(hist, 1):
            curves.append(dict(**key, at_most=j, pairs=q, fraction=q/N))
        ub = np.log1p(deg).sum()
        row = dict(**key, jobs=m, guessed=hits, new_guess=novel,
                   new_cert=(F-m)/(N-m), new_cert2=(two-m)/(N-m),
                   used=m/N, cert=F/N, cert2=two/N, longest=len(hist),
                   proof_half_all=next((j for j, x in enumerate(hist, 1) if 2*x >= N), ""),
                   info_low=max(0., ub-2*n)/lgamma(n+1),
                   info_high=min(1., ub/lgamma(n+1)))
        high = np.lexsort((ties, -deg))[:k]
        for tag, cut in (("random", random_loss), ("busy", high)):
            u, v = erase(n, a, b, cut)
            left, short, end = census(n, u, v, ends_only=True)
            row[tag+"_jobs_left"] = left/m
            row[tag+"_cert2"] = short/N
            row[tag+"_cert"] = end/N
        notes.append(row)
    return notes, curves


def visitor(arg):
    n, start, stop = arg
    p = log(n)**2/n
    cap = min(n, 2048)
    visits = []
    for rep in range(start, stop):
        rng = np.random.default_rng([SEED, n, rep, 7])
        world = NoDirectory(rng, n, p)
        path, cost = explore(world.page, 0, 1, cap)
        if path and not world.check(path):
            raise ValueError("not a valid witness")
        reads = world.articles
        if world.first_two_guess is None:
            if cost != 1 or len(path) != 2:
                raise ValueError("missing page")
            world.page(1)
        visits.append(dict(n=n, rep=rep, cap=cap, guess=world.first_two_guess,
                           visits=cost, read_with_repeats=reads,
                           found=int(path is not None), length=len(path)-1 if path else ""))
    return visits


def benchmarks(out):
    rates, anon = [], []
    for n in (256, 1024, 4096, 16384, 65536, 1048576, 16777216):
        price = lgamma(n+1)/log(2)
        for rule, p in (("small", log(n)**.5/n),
                        ("one", log(n)/n),
                        ("table", price/comb(n, 2)),
                        ("extra", log(n)**2/n)):
            full = comparable(n, p)
            rates.append(dict(n=n, rule=rule, p=p, edges=p*comb(n, 2), full_bits=price,
                              fraction=full, novel=(full-p)/(1-p),
                              limit=0. if rule in ("small", "one") else
                              (1.-log(2)/2)**2 if rule == "table" else 1.))
        k = round(log(n)**2/2)
        h = reference_entropy(n, k)
        anon.append(dict(n=n, k=k, counts_bits=h/log(2), labelled_bits=(h+lgamma(k+1))/log(2),
                         full_bits=price, new_cert=k/(k+2), proof=k+1,
                         upper_plus_one=without_names(k, k+1),
                         upper_110=without_names(k, k+k//10)))
    dump(out, "benchmark", rates)
    dump(out, "anonymous", anon)


def run(out: Path, workers=1):
    out.mkdir(exist_ok=True, parents=True)
    records, curves, visits = [], [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        all_census = [(n, r) for n, reps in CENSUS for r in range(reps)]
        all_visit = [(n, r, min(r+8, reps)) for n, reps in VISITS for r in range(0, reps, 8)]
        for notes, cdf in pool.map(snapshot, all_census):
            records.extend(notes)
            curves.extend(cdf)
        dump(out, "jobs", records)
        dump(out, "length", curves)
        for batch in pool.map(visitor, all_visit):
            visits.extend(batch)
    dump(out, "visits", visits)
    benchmarks(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    run(args.out, args.workers)
