"""Reproduce phase2/results/lead from the repository root.

    python -m phase2.experiments.lead --workers 3
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from math import ceil, sqrt
from pathlib import Path

import numpy as np

from phase2.models.gates import (
    Gate, deadline, gamma_survival, independent_times, linear_survival, replay,
    spectral_survival,
)

ROOT = Path(__file__).resolve().parents[1]
SEED = 220124037
CHECKS = [1, 4, 16, 64, 256, 1024]
REPLAYS = 120_000
PAIR_TRIALS = 120_000
X = 1.
SPECS = [
    "fixed", "linear", "linear_speed002", "linear_speed02",
    "linear_random_response", "linear_extra_gate", "sqrt", "sqrt_speed02",
    "sqrt_random_response",
]


def rng(family: int, run_id: int) -> np.random.Generator:
    return np.random.Generator(np.random.PCG64([SEED, family, run_id]))


def dump(root: Path, name: str, rows: list[dict]):
    def pretty(v):
        if isinstance(v, (float, np.floating)):
            return format(v, ".12g")
        return v

    with (root / f"{name}.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: pretty(v) for k, v in row.items()})


def case(name: str) -> list[Gate]:
    gates = []
    for i in range(1, max(CHECKS) + 1):
        length = {"fixed": 1., "linear": i, "sqrt": sqrt(i)}[name.split("_")[0]]
        if name.endswith("random_response"):
            gates.append(Gate(length, 1.0))
        else:
            gap = {"speed002": 0.002, "speed02": 0.02}.get(name.split("_")[-1], 0.)
            gates.append(Gate.corridor(length, 1., gap))
        if name.endswith("extra_gate"):
            gates.append(Gate(1.))
    return gates


def experiment(name: str) -> list[dict]:
    gates = case(name)
    factor = 2 if name.endswith("extra_gate") else 1
    checks = [n * factor for n in CHECKS]
    rows = []
    for r in replay(gates, X, REPLAYS, rng(0, SPECS.index(name)), checks):
        n = r.n // factor
        ref = ref2 = d = h = None
        if not any(g.spread for g in gates[:r.n]):
            ref = spectral_survival(np.array([g.rate for g in gates[:r.n]]), X)
        if name == "fixed":
            ref2 = gamma_survival(n, X)
            h, d = deadline(n, X)
        elif name == "linear":
            ref2 = linear_survival(n, X)
        if ref2 is not None and abs(ref - ref2) > 1.e-9:
            raise ArithmeticError(f"Quadratures disagree for {name} at {n}")
        rows.append(dict(
            experiment=name, n=n, gates=r.n, final_scale=gates[r.n-factor].scale,
            R=r.R, trials=r.trials, surviving=r.surviving, S=r.survival,
            S_se=sqrt(r.survival * (1 - r.survival) / r.trials),
            mean=r.mean, mean_se=r.mean_se,
            given_positive=r.gaps.mean() if r.surviving else None,
            given_positive_median=np.median(r.gaps) if r.surviving else None,
            S_spectral=ref, S_other=ref2, best_h=h, D=d))
    return rows


def separate(name: str) -> list[dict]:
    """Independent dates at each checkpoint, no sharing across checkpoints."""
    rows = []
    for j, n in enumerate(CHECKS):
        rates = np.array([g.rate for g in case(name)[:n]])
        generator = rng(1 + SPECS.index(name), j)
        a = independent_times(rates, PAIR_TRIALS, generator)
        b = independent_times(rates, PAIR_TRIALS, generator)
        se = np.mean(abs(a - b) < X)
        sort = np.mean(a < b + X)
        ties = np.count_nonzero(a == b + X)
        h = d_obs = d = None
        if name == "fixed":
            h, d = deadline(n, X)
            d_obs = np.mean((h - X < a) & (a <= h))
        rows.append(dict(
            experiment=name, n=n, independent_pairs=PAIR_TRIALS,
            abs_diff_below_x=se, S_spectral=spectral_survival(rates, X),
            sort_correct=sort, ties=ties, best_h=h, D_obs=d_obs, D=d,
        ))
    return rows


def allocation() -> list[dict]:
    """Same N, integer number of rate-one points. Different allocation rules."""
    rows = []
    for n in CHECKS + [4096, 16384, 65536]:
        gradual = np.array([ceil(sqrt(i)) for i in range(1, n + 1)])
        budget = int(gradual.sum())
        k, rest = divmod(budget, n)
        uniform = np.concatenate([np.full(rest, k + 1), np.full(n - rest, k)])
        proportional = np.full(n, sqrt(n))
        for rule, m in (("continuing", gradual), ("known_end", uniform),
                        ("reference_more_points", proportional)):
            rows.append(dict(
                n=n, allocation=rule, points=int(m.sum()), first=int(m[0]),
                last=int(m[-1]), R2=np.sum(1. / m**2),
                S=spectral_survival(m, X)))
    return rows


def follow_up(batch: int) -> dict:
    """Post hoc check of the largest standardized deviation in the first table."""
    name = "sqrt_speed02"
    r, = replay(case(name), X, REPLAYS, rng(12, batch), [1024])
    return dict(experiment=name, n=1024, batch=batch, trials=r.trials, S=r.survival,
                surviving=r.surviving, mean=r.mean, mean_se=r.mean_se)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "lead")
    args = parser.parse_args()
    if not 1 <= args.workers <= 4:
        parser.error("Choose from 1 to 4 worker processes.")
    args.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        group = [pool.submit(experiment, s) for s in SPECS]
        pairs = [pool.submit(separate, n) for n in ("fixed", "linear")]
        budget = pool.submit(allocation)
        audit = [pool.submit(follow_up, b) for b in range(10)]
        dump(args.out, "shared", [r for g in group for r in g.result()])
        dump(args.out, "independent", [r for g in pairs for r in g.result()])
        dump(args.out, "horizons", budget.result())
        dump(args.out, "follow-up", [a.result() for a in audit])
    print(f"Wrote shared, independent, horizons and follow-up to {args.out}")


if __name__ == "__main__":
    main()
