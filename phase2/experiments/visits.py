"""Reopen a school for visitors who can first arrive on any day. Note 32."""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from pathlib import Path

from ..models.visits import Streak, Visit, floor_rate, need, unique
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "visits"


def row(v, listens):
    missed = floor_rate(v.m, v.target, v.horizon, v.marked, listens)
    shared = isinstance(v, Visit)
    if not (v.used <= listens <= v.horizon) or (not shared and listens != v.horizon):
        raise ValueError
    if not v.cost >= missed:
        raise ArithmeticError
    return dict(code="dates" if shared else "runs", marked=int(v.marked),
                m=v.m, horizon=v.horizon, listens=listens, target=float(v.target),
                words=v.words, r=v.r, span=v.b if shared else v.tries,
                occupied=v.used, period=v.period, listen_cap=v.used-v.r*v.words
                if shared else v.horizon, found=float(v.heard), if_enabled=float(v.chance),
                enable=float(v.send), cost_per_day=float(v.cost),
                cost_times_H=float(v.cost*v.horizon),
                floor_times_H=float(missed*v.horizon))


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    rows = []
    for mark in (True, False):
        rows.append(row(Visit(16, 4096, 8, 1 if mark else 6, mark), 2048))
        for h in (100_000, 1_000_000):
            rows.append(row(Visit(16, h, 8, 1 if mark else 6, mark), h))
            rows.append(row(Streak(16, h, 9, 2048, mark), h))
        rows.append(row(Visit(4096, 100_000, 8, 1 if mark else 7, mark, words=2), 4096))
        rows.append(row(Visit(16384, 100_000, 6, 1 if mark else 8, mark, words=3), 1600))
    dump(out, "rates", rows)
    base = []
    for m in (2, 4, 16, 64, 256, 1024):
        for q in (Q(1, 2), Q(9, 10), Q(99, 100)):
            k = need(m, q)
            base.append(dict(m=m, target=float(q), days=k, before=float(unique(m, k-1)),
                             reached=float(unique(m, k)), cost_times_H=k/2))
    dump(out, "ordinary", base)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
