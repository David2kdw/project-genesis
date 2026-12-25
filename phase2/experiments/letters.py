"""Witnesses with two receivers' clocks (derivations 59–62)."""
import argparse
from fractions import Fraction
from pathlib import Path

from .tables import dump
from ..models.letters import radial, retain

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


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    dump(out, "counts", list(counts()))
    dump(out, "receipts", list(receipts()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
