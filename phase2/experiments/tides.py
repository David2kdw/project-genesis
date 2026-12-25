"""T87. Exact audit of local commitments, central rescue and early warning."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from ..models.tides import Season, theory, weather
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"tides"


def audit():
    for n, k in ((1, 2), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (4, 2)):
        modes = [("single", i) for i in range(n+1)] + [
            ("common", 0), ("common", 1), ("early", 0)]
        for (kind, m), (p, d) in product(modes, (
            (Q(1, 10), Q(1, 25)), (Q(1, n), Q(1, 3)),
            (Q(1, 10**6), Q(1, 10**8)), (Q(1, 2*n), Q(1, 2))
        )):
            system = Season(n, k, d, weather(n, p, max(m, 1), kind), bool(m))
            values, passes = system.optimum()
            penalty, target = theory(n, k, p, d, m, kind == "early")
            if target != values[0]:
                raise ArithmeticError((n, k, kind, p, d, m, target, values[0]))
            yield dict(n=n, k=k, law=kind, m=m, p=p, d=d, states=len(values),
                       passes=passes, penalty=penalty, optimum=values[0],
                       prediction=target, value=float(target))


def chart():
    n, k, p, span = 64, 2, Q(1, 10**6), 1700
    for d in map(Q, ("0", "1/100000000", "1/1000000", "1/1700")):
        for law, m in [("single", i) for i in (0, 1, 2, 8, 32, 64)]+[
            ("common", 1), ("early", 0)]:
            penalty, value = theory(n, k, p, d, m, law == "early")
            w = p if law == "common" else n*p
            # Condition on observing span consecutive warm seasons.
            no_tide = (1-w)**span
            no_help = (1-p*m)**span
            yield dict(n=n, k=k, p=float(p), d=float(d), law=law, m=m,
                       penalty=float(penalty), value=float(value), span=span,
                       no_tide=float(no_tide), no_help=float(no_help))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    data = list(audit())
    dump(out, "audit", data)
    dump(out, "coast", list(chart()))
    print(len(data), "systems,", sum(x["states"] for x in data), "states")


if __name__ == "__main__":
    main()
