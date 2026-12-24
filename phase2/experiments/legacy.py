"""Daily totals, an old decision, and a new calibration. See theory/29."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from pathlib import Path

from ..models.front import after, values
from ..models.legacy import calendars, evidence, position_counts
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "legacy"
SENSES = 16
FEE = Q(4)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    baseline, noise = [], []
    windows = values(192, SENSES, FEE)
    for sites in (2, 4, 8):
        for d in (6, 12, 13, 17, 20, 24):
            two = calendars(d, sites)
            if any(position_counts(two["one"], i) != position_counts(two["many"], i)
                   for i in range(-1, d*sites+1)):
                raise ValueError
            for kind, pairs in two.items():
                durations = [b-a for a, b in pairs]
                w = [windows[n] for n in durations]
                clues = [after(SENSES, n if s.informed > 0 else 0).retained
                         for n, s in zip(durations, w, strict=True)]
                baseline.append(dict(sites=sites, segment=d, allocation=kind,
                                     mixed_days=sum(durations), built=sum(s.informed > 0 for s in w),
                                     informed=float(sum(s.informed for s in w)),
                                     later=float(sum((1+c)/2 for c in clues)),
                                     surprised=float(sum(s.surprised for s in w)),
                                     later_blind=float(sum((1+s.kept)/2 for s in w))))
    for e in map(Q, ("0", ".01", ".05", ".10", ".20", ".30")):
        gain = Q(0)
        for n in range(193):
            ev = evidence(n, SENSES, e)
            noise.append(dict(error=float(e), days=n, correct=float(ev.correct),
                              next_extra=float(ev.extra), later=float(ev.later), gross=float(gain),
                              net_if_bought=float(gain-FEE),
                              ceiling=float((1-2*e)*windows[n].gross-FEE)))
            gain += ev.extra
    dump(out, "twice", baseline)
    dump(out, "clouds", noise)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
