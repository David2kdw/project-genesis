"""Paired interventions after a calm spell. See journal 13 for design."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
from pathlib import Path
from statistics import mean

import numpy as np

from phase2.experiments.paths import ARMS, REPEATS, ROOT, generator, simulate
from phase2.experiments.tables import dump
from phase2.models.progeny import chances
from phase2.models.sweep import HIGH, Setup, diagnostic, generation

CALM = (0, 4, 8, 12, 16, 24, 32, 64, 128, 256)
HORIZON = 60
SETUP = Setup()


def assay(x):
    probabilities = chances(HIGH, HORIZON, SETUP)
    data = {}
    for method, table in probabilities.items():
        p = table[tuple(x)]
        data[method+"_single"] = p.mean()
        with np.errstate(divide="ignore"):
            data[method+"_all"] = -np.expm1(np.log1p(-p).sum())
    return data


def branch(x, prior, rep, time, method):
    # Use the identical random stream for the first loan/write season only.
    rng = generator(2, prior, rep, time, int(method != "normal"))
    y, _, n = generation(x, HIGH, SETUP, rng,
                          width=None if method == "normal" else 12,
                          inherit_width=method != "loan")
    rng = generator(3, prior, rep, time, ("normal", "loan", "write").index(method))
    for _ in range(1, HORIZON):
        if y.shape[1] == 0:
            break
        y, _, _ = generation(y, HIGH, SETUP, rng)
    return {method+"_first": n, method+"_end": y.shape[1]}


def trial(prior, rep):
    s = SETUP
    if prior == 0:
        assert s == ARMS[0].setup and ARMS[0].name == "steps"
        x, _ = simulate(0, rep, collect=False)
        if 2*x.shape[1] < s.capacity:
            return []
    else:
        x = s.grid.blank(s.capacity)
        rng = generator(4, rep)
        for _ in range(540):
            x, _, _ = generation(x, 2, s, rng)
        if 2*x.shape[1] < s.capacity:
            return []
    rng = generator(5, prior, rep)
    rows = []
    for t in range(1+max(CALM)):
        if t:
            x, _, _ = generation(x, 2, s, rng)
        if t not in CALM:
            continue
        if not x.shape[1]:
            raise ArithmeticError("Empty founder pool during the easy extension")
        row = dict(history=("steps", "easy_only")[prior], replica=rep, calm=t)
        row.update(diagnostic(x))
        row.update(assay(x))
        for method in ("normal", "loan", "write"):
            row.update(branch(x, prior, rep, t, method))
        if row["loan_first"] != row["write_first"]:
            raise AssertionError("Matched first step failed")
        rows.append(row)
    return rows


def summary(rows):
    out = []
    for group, group_rows in groupby(rows, key=lambda r: (r["history"], r["calm"])):
        cohort = list(group_rows)
        row = dict(history=group[0], calm=group[1], histories=len(cohort))
        for field in ("emitters", "mean_width", "short", "ready", "latent", "potential",
                      "with_dozen", "normal_single", "loan_single", "write_single",
                      "random_single", "normal_all", "loan_all", "write_all",
                      "random_all", "normal_first", "loan_first", "write_first"):
            row[field] = mean(float(x[field]) for x in cohort)
        gap = []
        for method in ("normal", "loan", "write"):
            counts = [r[method+"_end"] for r in cohort]
            row[method+"_live"] = sum(n > 0 for n in counts)
            row[method+"_half"] = sum(n >= SETUP.capacity//2 for n in counts)
            if method != "normal":
                gap.append(np.array(counts) >= SETUP.capacity//2)
        row["write_only"] = np.count_nonzero(gap[1] & ~gap[0])
        row["loan_only"] = np.count_nonzero(gap[0] & ~gap[1])
        out.append(row)
    return out


def work(key):
    return trial(*key)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=ROOT/"results"/"returning")
    cli.add_argument("--workers", type=int, default=1)
    cli.add_argument("--repeats", type=int, default=REPEATS)
    args = cli.parse_args()
    if args.repeats < 1 or args.workers < 1:
        cli.error("positive workers and repeats required")
    args.out.mkdir(parents=True, exist_ok=True)
    tasks = [(prior, rep) for prior in (0, 1) for rep in range(args.repeats)]
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for j, batch in enumerate(pool.map(work, tasks)):
            rows.extend(batch)
            if j % 16 == 15:
                print("Collected", j+1, "of", len(tasks), flush=True)
    rows.sort(key=lambda r: (r["history"], r["calm"], r["replica"]))
    dump(args.out, "responses", rows)
    dump(args.out, "summary", summary(rows))


if __name__ == "__main__":
    main()
