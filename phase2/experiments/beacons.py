"""T88. Exact equilibria, changing signal reliability and cyclic externalities."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

from ..models.beacons import (
    Coast, WAIT, BRIGHT, OPEN, equilibria, accuracy,
)
from .tables import dump

OUT = Path(__file__).resolve().parents[1]/"results"/"beacons"
NAMES = "wdbo"


def code(profile):
    return "".join(NAMES[r] for r in profile)


def few_bays():
    # Separate regimes include a tie at a bright report, a tie at the
    # first choice, and a region where following only bright is sustainable.
    parameters = [
        ("9/10", "0", "1/20", "0"),
        ("9/10", "1/25", "1/20", "0"),
        ("9/10", "2/25", "1/20", "0"),
        ("9/10", "1/25", "1/20", "1/100"),
        ("9/10", "6/95", "1/20", "0"),
        ("1/3", "0", "1/7", "0"),
        ("1/2", "0", "1/10", "0"),
        ("2/5", "1/30", "1/8", "1/20"),
        ("3/5", "1/10", "1/8", "0"),
        ("19/20", "1/3", "1/3", "0"),
    ]
    for n, (r, f, s, h) in product(range(2, 6), parameters):
        coast = Coast(n, Q(r), Q(f), Q(s), Q(h))
        prediction = coast.prediction()
        observed = tuple(equilibria(coast))
        if (prediction not in observed or (OPEN,)*n not in observed
                or any(x < y for p in observed for x, y in zip(p, prediction, strict=True))
                or prediction != coast.least()[0]):
            raise ArithmeticError((coast, observed, prediction))
        yield dict(n=n, hit=r, false=f, short=s, absent=h, profiles=2*4**(n-1),
                   count=len(observed), pure=" ".join(map(code, observed)),
                   lowest=code(prediction), full_only=int(len(observed) == 1))


def chart():
    for n, f, h in product((10, 11, 12, 14, 15, 64),
                           (Q(), Q(1, 50), Q(1, 25), Q(6, 95), Q(2, 25)),
                           (Q(), Q(1, 100))):
        c = Coast(n, Q(9, 10), f, Q(1, 20), h)
        trial = (WAIT,)+(BRIGHT,)*(n-1)
        u, z = c.with_relay(c.short), c.with_relay(Q(1))
        if u != c.rates(trial)[-1] or z != c.rates(trial, True)[-1]:
            raise ArithmeticError(c)
        rules, changes = c.least()
        naive, updates = c.least(True)
        if rules != c.prediction() or naive != c.prediction(True):
            raise ArithmeticError("mismatch")
        bright = c.hit*c.short+c.false*(1-c.short)
        regret = max(0, (7*c.short*c.hit-3*bright)/4)
        full = (OPEN,)*n
        yield dict(n=n, hit=c.hit, false=f, short=c.short, absent=h,
                   low_lit=float(c.evidence(c.short)[1]),
                   high_dark=float(c.evidence(1-h)[0]),
                   relay_base=float(u), relay_if_first=float(z),
                   relay_first_net=float((7*z-3)/4), full_only=int(rules == full),
                   least=code(rules), changes=changes, last=float(c.rates(rules)[-1]),
                   naive=code(naive), naive_changes=updates,
                   false_events_full=float((n-1)*h*f),
                   gain_wait=float(regret))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    if (accuracy((0,)), accuracy((1,)), accuracy((0, 1))) != (Q(1, 8), Q(1, 8), 1):
        raise ArithmeticError("prediction mismatch")
    census = list(few_bays())
    cases = list(chart())
    dump(out, "census", census)
    dump(out, "circle", cases)
    print(sum(row["profiles"] for row in census), "profiles,", len(cases), "longer coasts")


if __name__ == "__main__":
    main()
