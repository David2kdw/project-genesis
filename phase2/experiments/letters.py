"""Witnesses with two receivers' clocks (derivations 59–62)."""
import argparse
from math import exp
from fractions import Fraction
from pathlib import Path

from .tables import dump
from ..models.letters import atlas, radial, retain

OUT = Path(__file__).resolve().parents[1]/"results"/"letters"


def counts():
    for a in (1, Fraction(3, 2), 2, 4, 10, 100):
        row = dict(acceleration=a)
        for stop in (True, False):
            m = 0
            while retain(a, m+1, stop=stop):
                m += 1
            row["stop" if stop else "pass"] = m
        yield row


def receipts():
    for a, turns, stop in (
            (Fraction(3, 2), (10**5, 10**16), False),
            (2, (10**5, 10**16, 10**10), False),
            (2, (10**5, 10**16), True),
            (4, [10**10]*8, False),
            (4, [10**10]*4, True)):
        for row in radial(a, turns, stop=stop):
            yield dict(acceleration=a, stop=int(stop), **row)


def maps():
    for age in (6, 8, 10, 16, 20, 24, 30, 36, 40, 56):
        for b in (-1.25, -.5, 0., .5, 1.):
            a = 1+b*exp(-age/2)
            yield dict(age=age, offset=b, acceleration=repr(a), **atlas(age, a))


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    dump(out, "counts", list(counts()))
    dump(out, "atlas", list(maps()))
    dump(out, "receipts", list(receipts()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
