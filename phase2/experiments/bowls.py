"""Independent calendars and a lost domestic partner, T76–79."""
from argparse import ArgumentParser
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np

from ..models import bowls as b
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "bowls"
SEED = 997


def forecasts():
    for m in (4, 18, 38, 98):
        x, morning, evening = b.harbor(3, m)
        for t in (range(2*m+1) if m < 20 else (0, 1, 2, m//2, m, 3*m//2, 2*m)):
            prediction = 4*(m+1)+2*sum(max(2*c-t, 0) for c in range(1, m+1))
            a = b.by_year(morning[:2], t)
            z = b.by_year(evening[:2], t)
            if a+z != prediction:
                raise AssertionError((m, t))
            yield dict(beans=m, days=len(x), year=t, am=a, pm=z,
                       total=a+z, prediction=prediction)


def score(x, f, p, group, loans):
    m = len(x)
    changed = b.relabel(f, p)
    if not np.array_equal(b.rows(f), b.rows(changed)):
        raise ValueError("new dates changed input counts")
    sub = changed[list(group)]
    total = int(b.sustainable(sub).sum())
    cost = None
    if loans:
        keep, given, taken = b.traffic(sub)
        if int(keep.sum()) != total:
            raise AssertionError("hub and direct optimum disagree")
        cost = int(given.sum())
    # Every non-loop arc of PM is the reverse of an AM arc. Loops
    # need not be at the same vertices, but never need a transfer.
    return dict(moved=np.count_nonzero(p != np.arange(m)), entries=p.size,
                changed=np.count_nonzero(f != changed), full=2*sub.size,
                keep=2*total, share=total/sub.size,
                loans=None if cost is None else 2*cost)


def cases():
    for n, m in ((3, 18), (3, 38), (3, 98), (4, 27)):
        x, f, _ = b.harbor(n, m)
        street, step, k, marked = b.squares(x, m)
        rng = np.random.default_rng(SEED)
        one = b.shuffle(rng, x, [0]*n, .1)
        rng = np.random.default_rng(SEED)
        two = b.shuffle(rng, x, [0]*(n-1)+[1], .1)
        for s in range(2, n):
            for group in combinations(range(n), s):
                for name, perm in (("common", one), ("square", street), ("two", two)):
                    detail = n == 3 and group == (0, 2)
                    result = score(x, f, perm, group, detail)
                    yield dict(n=n, beans=m, group="".join(map(str, group)), case=name,
                               step=step if name == "square" else None,
                               side=k if name == "square" else None,
                               marked=len(marked) if name == "square" else None,
                               **result)


def draws():
    for n, m, count in ((3, 18, 32), (3, 38, 32), (3, 98, 32)):
        x, f, _ = b.harbor(n, m)
        for i, rate in enumerate((1/m**1.5, 1/m, 4/m, .1, 1/sqrt(m), .25)):
            for j in range(count):
                rng = np.random.default_rng(np.random.SeedSequence([SEED, n, m, i, j]))
                perm = b.shuffle(rng, x, [0, 0, 1], rate)
                row = score(x, f, perm, (0, 2), False)
                yield dict(beans=m, example=i, rate=rate, trial=j, **{
                    k: v for k, v in row.items() if v is not None})


def summary(data):
    for m, i in sorted({(r["beans"], r["example"]) for r in data}):
        subset = [r for r in data if r["beans"] == m and r["example"] == i]
        values = np.array([r["share"] for r in subset])
        fraction = [r["changed"]/r["entries"] for r in subset]
        yield dict(beans=m, example=i, rate=subset[0]["rate"], draws=len(values),
                   changed=np.mean(fraction), avg=values.mean(), lo=values.min(),
                   hi=values.max(), se=values.std(ddof=1)/sqrt(len(values)))


def exhibit():
    """Both integer upper bounds and actual rosters in the AM layer."""
    x, f, _ = b.harbor(3, 98)
    group = [0, 2]
    perm = b.shuffle(np.random.default_rng(SEED), x, [0, 0, 1], .1)
    sub = b.relabel(f, perm)[group]
    designs = {}
    for name, fee in (("open", None), ("cap", (12, 1))):
        keep, given, taken, price = b.traffic(sub, fee, prices=True)
        designs[name] = (keep, price)
    for j in range(len(x)):
        row = dict(day=j, perm0=perm[0, j], perm2=perm[2, j])
        for key, (live, price) in designs.items():
            row.update({key+"_slots": int(live[0, j])+2*int(live[1, j]),
                        key+"_price0": price[0, j], key+"_price2": price[1, j],
                        key+"_hub": price[2, j]})
        yield row


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    dump(out, "witness", list(exhibit()))
    dump(out, "history", list(forecasts()))
    dump(out, "ports", list(cases()))
    data = list(draws())
    dump(out, "replicates", data)
    dump(out, "summary", list(summary(data)))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
