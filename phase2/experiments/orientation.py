"""Reproduce the mirror and jitter calculations from the repository root."""
from __future__ import annotations

import argparse
from dataclasses import asdict
from itertools import product
from pathlib import Path

import numpy as np

from phase2.experiments.tables import dump
from phase2.models.jitter import near_edge, paired
from phase2.models.pulses import Store

ROOT = Path(__file__).resolve().parents[1]
P = 2.
SEED = 220124041


def mirror() -> list[dict]:
    """Exact enumeration in 45 equal bins. All shifts considered in the proof."""
    trains = []
    rows = []
    for name, offsets in (("forward", [0, 10, 16]), ("reverse", [0, 6, 16])):
        train = np.zeros(45, dtype=int)
        train[offsets] = 1
        pair = np.array([train @ np.roll(train, -d) for d in range(45)])
        triple = (train * np.roll(train, -10)) @ np.roll(train, -16)
        trains.append(pair)
        g = np.diff([offsets[-1] - 45] + offsets) / 10.
        cal = Store().calendar(g)
        for d in range(45):
            rows.append(dict(direction=name, passive_peak=cal.peak,
                             hot_yield=cal.harvest_bound, phase_bins=45,
                             single=train.sum(), lag_bins=d, pair_11=pair[d],
                             triple_111_0_10_16=triple if d == 10 else None))
    if not np.array_equal(*trains):
        raise ArithmeticError("Reversed pair counts differ")
    return rows


def bounds() -> list[dict]:
    rows = []
    for delta in (.2, .1, .02, .005, .002, .001, .0002, 1.e-5, 1.e-6):
        w = near_edge(Store(), P, delta)
        lo, up = w.by(10**12)
        # Keep near-certainty from rounding to a displayed lower bound of 1.
        rows.append(dict(**asdict(w), lower_by_trillion_capped=min(.99999, lo),
                         upper_by_trillion=up))
    return rows


def clocks() -> list[dict]:
    rows = []
    for i, (b, j, mode) in enumerate(product([8., 15.], [.40, .65, .78, .88],
                                             ["date", "gap"])):
        store = Store(.6, b)
        off, on = store.jitter_edges(P)
        if mode == "gap":
            on = (P - store.h)/2
        rng = np.random.Generator(np.random.PCG64([SEED, i]))
        r = paired(store, P, j, mode, 1024, 12000, rng)
        rows.append(dict(**asdict(r), failure_edge=off, start_edge=on))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "orientation")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for f in (mirror, bounds, clocks):
        data = f()
        dump(args.out, f.__name__, data)
        print(f"{f.__name__}: {len(data)} rows", flush=True)


if __name__ == "__main__":
    main()
