"""Finite contrasts for visibility of individual opportunities (T70–72)."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from ..models import schools
from ..models.weather import optimal, floor_rate, cap_rate, crossings, ladder, square
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "weather"


def census():
    n = 3
    for g in map(F, ("1/4", "1/2", "3/4")):
        grouped = defaultdict(list)
        for graph in schools.layers(n):
            qs = schools.possible((graph,)*n, (0,)*n, (1 << n)-1)
            lo = optimal(graph, g, common=True)
            w = optimal(graph, g)
            early = optimal(graph, g, forecast=True)
            if not (lo == floor_rate(qs, g) <= w <= cap_rate(qs, g)
                    and w <= early <= w + (1-g)/(2-g)):
                raise AssertionError((graph, qs, lo, w, early))
            grouped[qs].append((lo, w, early))
        for qs, vals in sorted(grouped.items()):
            worst, late, early = zip(*vals)
            if len(set(worst)) != 1 or min(late) != min(worst):
                raise AssertionError((qs, vals))
            yield dict(g=g, Q="".join(map(str, qs)), graphs=len(vals),
                       common=worst[0], late_max=max(late), early_max=max(early),
                       early_min=min(early), better_sky=sum(y > x for x, y, z in vals),
                       better_news=sum(z > y for x, y, z in vals))
    schools.clear()


def squares():
    for s, l in ((2, 2), (5, 6), (10, 11), (20, 23), (50, 57),
                 (100, 115), (200, 229), (500, 573), (1000, 1146)):
        x, y = square(s, l)
        q = F(s-1, s)
        assert y-x == q*q*(1-q**l)*s/(s+l)
        yield dict(s=s, length=l, n=s*s*(s+l), column=float(x),
                   row=float(y), gap=float(y-x))


def news():
    for s in (4, 10, 20, 50, 100):
        n = 0
        early = late = F()
        for j, (width, a, b) in enumerate(ladder(s, 10*s)):
            n += width
            early += a
            late += b
            if j in [2*s, 4*s, 6*s, 8*s, 10*s]:
                yield dict(s=s, length=j, n=n, last=width, late=float(late/n),
                           early=float(early/n), gap=float((early-late)/n),
                           upper=float(F(s-1, 2*s-1)))


def local():
    for h in (2, 4, 6, 8, 10, 12):
        a = b = 0
        for bits in product((0, 1), repeat=h):
            expected = tuple(sorted(bits, reverse=True))
            a += crossings(bits, False) == expected
            b += crossings(bits, True) == expected
        yield dict(width=h, rows=h*(h-1), waves=1 << h, batch=a, interleaved=b)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    for name, row in (("tiny", census), ("square", squares), ("news", news),
                      ("local", local)):
        dump(out, name, list(row()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
