"""Exchange indistinguishable tuned procedures at two different interfaces."""
from __future__ import annotations

import argparse
from itertools import product
from pathlib import Path

from phase2.experiments.tables import dump
from phase2.models.sweep import BASE, HIGH, track


def crossing():
    rows = []
    ideal = {s: BASE.ideal(1, s)[:, 0] for s in (-1, 1)}
    for motor, ref, mounted in product((-1, 1), (-1, 1), (False, True)):
        key = ideal[motor].copy()
        key[3] = ideal[ref][3]
        for flip in (0, 1):
            correct, same = 0, 0
            for j in range(HIGH):
                route, chosen = track(key, HIGH, j, flip, after_motor=mounted)
                gold, answer = track(ideal[1], HIGH, j, flip)
                if j != answer:
                    raise AssertionError("Reference procedure failed")
                same += int(route == gold)
                correct += int(chosen == j)
            rows.append(dict(motor=motor, reference=(key[3]-1)//8,
                             read="mounted_at_zero" if mounted else "before_motor",
                             flip=flip, total=HIGH, correct=correct, same_kicks=same))
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1]/"results"/"paths")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    dump(args.out, "hands", crossing())


if __name__ == "__main__":
    main()
