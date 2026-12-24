"""Post hoc audit of which *complete* old exam scenes occurred during selection.

Replays the paired trial stream at q=1/2 in the ordinary environment. The
identity of the parents does not affect random number consumption.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from ..models import seams as m
from .seams import Case, ROUNDS, RUNS, SEED
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "lessons"


def counts(sea):
    days = np.arange(len(sea.light))
    hidden = sea.light == 0
    obscured = hidden.sum(axis=1)
    neighbouring = hidden[days, sea.target] | hidden[days, sea.target+1]
    return Counter(clear=int((obscured == 0).sum()),
                   blur=int(((obscured == 1) & neighbouring).sum()),
                   local_visible=int((~neighbouring).sum()),
                   days=len(days))


def audit(run):
    rng = np.random.default_rng([SEED, run])
    s = Case("E").setting
    empty = m.blank(s.parents)
    total = Counter()
    for _ in range(ROUNDS):
        m.copies(rng, empty, s)
        total.update(counts(m.boards(rng, s.days, s.n, s.q, s.kind)))
        rng.permutation(s.cohort)
    end = counts(m.boards(rng, 256, s.n, s.q, s.kind))
    return dict(run=run, **total, **{"final_"+key: val for key, val in end.items()})


def generate(out, workers):
    out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        dump(out, "exposures", list(pool.map(audit, range(RUNS))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    generate(args.out, args.workers)
