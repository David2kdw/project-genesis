"""Finite histories, limiting trajectories and attempts at breaking them."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.calibration import (
    choose, components, conflicts, couples, flashes, initial, learn, limit,
    separation, shortcuts, stats, without,
)

ROOT = Path(__file__).resolve().parents[1]
SEED = 2210241905
BASIC = ("local", "common", "safe")
DAYS = frozenset((0, 1, 8, 16, 24, 36, 48, 52, 64, 80))


@dataclass(frozen=True)
class Setup:
    name: str
    n: int
    days: int = 80
    seed_group: float = 1.
    degree: float = 4.
    q: int = 8
    policies: tuple = BASIC
    embargo: bool = False
    hops: int | None = None
    direct: bool = False
    align: bool | None = None
    never: bool = False


def replicate(job):
    s, run = job
    n, q = s.n, s.q
    # Separate exogenous times, true offsets, guesses and test flashes.
    # All policies in a run meet *the same* opportunities and offsets.
    # Variations with the same (run, n) are paired, not extra replicates.
    rng, sky, bets, beam = [
        np.random.default_rng([SEED, n, run, j]) for j in range(4)]
    links = {p: initial(n, round(s.seed_group*n)) for p in s.policies}
    if s.align is not None:
        if n % 4:
            raise ValueError("two quarters require n divisible by four")
        first = initial(n, n//4)
        start = np.concatenate((first, first+n//4))
        links = {p: start for p in s.policies}
        mismatch = np.random.default_rng([SEED, n, run, 4]).integers(1, q)
    prior = links[s.policies[0]]
    if s.never:
        used = np.zeros(n*n, dtype=bool)
        used[n*prior[:, 0]+prior[:, 1]] = True
    last = np.zeros(n, np.int64)
    rows = []
    for day in range(s.days+1):
        theta = sky.integers(q, size=n)
        if day == 0 and s.align is not None:
            # Stratify exactly on agreement of the two origins. A common
            # shift on the second group leaves its internal readings'
            # differences unchanged.
            shift = theta[0] - theta[n//4] + (0 if s.align else mismatch)
            theta[n//4:n//2] = (theta[n//4:n//2]+shift) % q
        # With never=True, each originally untried pair is offered on at
        # most one day; conditional hazards give equal daily marginals.
        degree = s.degree/(1-day*s.degree/n) if s.never else s.degree
        pairs = couples(rng, n, degree)
        if s.never:
            ids = pairs[:, 0]*n+pairs[:, 1]
            pairs = pairs[~used[ids]]
            used[ids] = True
        if s.embargo:
            pairs = without(pairs, prior, n)
        truth = separation(theta, pairs, q)
        draws = bets.integers(q, size=len(pairs))
        for p in s.policies:
            old = links[p]
            # The initial group is an exogenous calibration, not a
            # long path we expect to traverse within the first deadline.
            if s.direct or s.hops is not None and day:
                light = beam.integers(q, size=len(old))
                readings = flashes(theta, old, light, q)
                state = learn(n, q, old, readings, s.hops if day else None)
            else:
                state = shortcuts(theta, q, old)
            guess = separation(last, pairs, q) if p == "archive" else draws
            rule = p
            if p.startswith("switch-"):
                rule = "common" if day < int(p[7:]) else "local"
            trial = choose(state, pairs, q, rule, guess)
            hit = trial.attempted & (trial.prediction == truth)
            if not hit[trial.certified].all():
                raise AssertionError("inferred relation was wrong")
            links[p] = pairs[hit]
            top, second, whole = stats(
                state.root if s.hops is None else components(n, old))
            assured = stats(state.root)[2]
            # For archive the large group is physically there, but
            # readers are forbidden to calibrate against the new sky.
            if p in ("none", "archive"):
                assured = 0.
            measure = rule in ('local', 'islands') and s.hops is None and day in DAYS
            guaranteed = conflicts(state, pairs, trial, q) if measure else -1
            if measure and guaranteed > int((~hit).sum()):
                raise AssertionError("claimed too many necessary errors")
            rows.append(dict(
                setup=s.name, n=n, run=run, policy=p, t=day,
                largest=top, second=second, possible=whole, learned=assured,
                offered=len(pairs), tried=int(trial.attempted.sum()),
                certain=int(trial.certified.sum()), hits=int(hit.sum()),
                miss_floor=guaranteed))
        prior = pairs
        last = theta
    return rows


def series(data):
    groups = defaultdict(list)
    for r in data:
        groups[r["setup"], r["n"], r["policy"], r["t"]].append(r)
    for (name, n, pol, day), rows in groups.items():
        largest = np.array([r["largest"] for r in rows])/n
        tail = np.quantile(largest, [.1, .5, .9])
        def mean(k):
            return sum(r[k] for r in rows)/len(rows)
        yield dict(setup=name, n=n, policy=pol, t=day, runs=len(rows),
                   avg=largest.mean(), sd=largest.std(ddof=1), p10=tail[0],
                   p50=tail[1], p90=tail[2], above_half=int((largest > .5).sum()),
                   second_fraction=mean("second")/n, all=mean("possible"),
                   known=mean("learned"), opportunities=mean("offered"),
                   trials=mean("tried"), inferred=mean("certain"),
                   successes=mean("hits"), floor=mean("miss_floor"))


def grid():
    for p in BASIC:
        for j in range(501):
            x = j/500
            yield dict(q=8, d=4, policy=p, x=x, tomorrow=limit(x, policy=p))


def paths():
    for p in BASIC:
        for x0 in (0., .3, .44, .45, .6, 1.):
            x = x0
            for t in range(81):
                yield dict(q=8, d=4, policy=p, x0=x0, t=t, x=x)
                x = limit(x, policy=p)


def plan():
    for n in (1024, 4096, 16384):
        yield Setup("reset", n), 64
    yield Setup("blank", 4096, seed_group=0., policies=BASIC[:2]), 32
    yield Setup("embargo", 4096, policies=BASIC[:2], embargo=True), 32
    yield Setup("control", 4096, 32, policies=("archive", "none")), 32
    for hops in (4, 7, 10, 14):
        yield Setup(f"limited-{hops}", 4096, 36, policies=("local",),
                    hops=hops), 32
    for portion in (.3, .4, .44, .45, .5, .6):
        yield Setup(f"found-{int(100*portion)}", 4096, 48, portion,
                    policies=("local",)), 48
    # A control undoing the claim that one hypothesis always fails.
    yield Setup("many", 4096, degree=5., policies=BASIC[:2]), 32


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"calibration")
    cli.add_argument("--workers", type=int, default=1)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for test in (grid, paths):
        dump(args.out, test.__name__, list(test()))
    summaries, raw = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as workers:
        for setup, runs in plan():
            out = workers.map(replicate, ((setup, j) for j in range(runs)))
            data = [r for batch in out for r in batch]
            summaries.extend(series(data))
            raw.extend(r for r in data if r["t"] == setup.days or
                       setup.name == "reset" and r["t"] in DAYS)
            print(setup.name, setup.n, runs, flush=True)
    dump(args.out, "series", summaries)
    dump(args.out, "sample", raw)


if __name__ == "__main__":
    main()
