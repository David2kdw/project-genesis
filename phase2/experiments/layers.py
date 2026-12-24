"""New calendars arising from other calendars. See theory/30-31."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from math import inf
from pathlib import Path

from ..models.layers import Atmosphere, MODES
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "layers"
DEPTH = 192
LAG = 2
SEED = 20427043
CHANCES = (0., .01, .1, .5, 1.)


@dataclass(frozen=True)
class Case:
    width: int
    mode: str
    mix: int  # index in CHANCES
    m: int
    runs: int

    def columns(self):
        return dict(width=self.width, mode=self.mode, m=self.m, private=CHANCES[self.mix])

    def seed(self, index):
        code = ((self.width*3+MODES.index(self.mode))*5+self.mix)*1024+self.m
        return SEED+code*10_000+index


def design():
    for width in (7, 8, 9, 16):
        for mode in MODES:
            for j in range(5):
                yield Case(width, mode, j, 16, 1024)
    for width in (15, 17, 31, 32, 33):
        for mode in MODES:
            for j in (0, 4):
                yield Case(width, mode, j, 16, 256)
    for width in (8, 16):
        for mode in MODES:
            for m in (2, 4, 64, 256):
                yield Case(width, mode, 4, m, 512)


def sample(arg):
    c, start, n = arg
    time = sorted({c.width, 2*c.width, 4*c.width, 8, 16, 32, 64, 128, DEPTH})
    counts = {t: Counter() for t in time}
    empties = Counter()
    init = [0]+[inf]*(c.width-1)
    for i in range(start, start+n):
        field = Atmosphere(c.seed(i), c.m, CHANCES[c.mix], c.mode, LAG)
        for t, (row, short) in enumerate(field.history(init, DEPTH), 1):
            if t in counts:
                moment = min(row)
                if moment < inf:
                    k = counts[t]
                    k["alive"] += 1
                    k["timely"] += moment <= 8*t
                    k["first_sum"] += moment
                    k["short"] += short
                    k["total"] += len(row)-row.count(inf)
        empties[t if min(row) == inf else DEPTH+1] += 1
    return c, counts, empties


def trace(out):
    rows = []
    for w in (7, 8, 16):
        for mode in MODES:
            for j in (0, 4):
                c = Case(w, mode, j, 16, 1)
                f = Atmosphere(c.seed(0), c.m, CHANCES[j], mode, LAG)
                init = [0]+[inf]*(w-1)
                data = [(init, 0)]+list(f.history(init, 64))
                for t, (dates, short) in enumerate(data):
                    rows.append(dict(**c.columns(), seed=c.seed(0), layer=t, short=short,
                                     calendar=" ".join("-" if x == inf else str(x) for x in dates)))
    dump(out, "sample", rows)


def run(out, workers):
    data = list(design())
    part = 128
    if workers < 1 or any(c.runs % part for c in data):
        raise ValueError
    samples = [(c, i, part) for c in data for i in range(0, c.runs, part)]
    totals, stops = {c: {} for c in data}, {c: Counter() for c in data}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, (c, d, s) in enumerate(pool.map(sample, samples), start=1):
            for t, k in d.items():
                totals[c].setdefault(t, Counter()).update(k)
            stops[c].update(s)
            if i % 64 == 0:
                print(i, "/", len(samples), flush=True)
    rows, empty = [], []
    for c in data:
        if sum(stops[c].values()) != c.runs or min(stops[c]) < c.width:
            raise ArithmeticError("roots or edges inconsistent")
        if c.mix == 0 and c.mode != "silent":
            expected = c.width if not c.width & (c.width-1) else DEPTH+1
            if stops[c] != {expected: c.runs}:
                raise ArithmeticError("shared marked case inconsistent with Rule 60")
        for t, n in sorted(stops[c].items()):
            empty.append(dict(**c.columns(), first_empty=t, n=n))
        for t, k in sorted(totals[c].items()):
            a = k["alive"]
            if a != sum(n for j, n in stops[c].items() if j > t):
                raise ArithmeticError("alive after end")
            rows.append(dict(**c.columns(), seed0=c.seed(0), runs=c.runs, depth=t,
                             alive=a, timely=k["timely"], fraction=a/c.runs,
                             by_deadline=k["timely"]/c.runs,
                             first=k["first_sum"]/a if a else "",
                             share=k["total"]/(c.width*c.runs),
                             short_share=k["short"]/(c.width*c.runs)))
    out.mkdir(exist_ok=True, parents=True)
    dump(out, "survival", rows)
    dump(out, "length", empty)
    trace(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    run(args.out, args.workers)
