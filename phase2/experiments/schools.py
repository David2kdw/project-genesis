"""Do optimal histories for separate horizons fit together?"""
import argparse
from collections import Counter
from itertools import product
from pathlib import Path

from ..models import schools as sch
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "schools"


def word(seq):
    return ".".join(map(str, seq))


def uniform(n=3):
    total, exact, examples = Counter(), Counter(), {}
    for layer in sch.layers(n):
        q = sch.possible((layer,)*(n+1), (0,)*(n+1), (1 << n)-1)
        f = sch.stationary(layer)
        if f != tuple(min(y+j*b for j, y in enumerate(q)) for b in range(n+1)):
            raise AssertionError((layer, q, f))
        if q != tuple(max(y-j*b for b, y in enumerate(f)) for j in range(n+2)):
            raise AssertionError(("inverse", layer, q, f))
        if q[-1] != q[-2]:
            raise AssertionError("too long")
        key = q, f
        total[key] += 1
        if any(sch.possible((fixed,)*(n+1), (0,)*(n+1), (1 << n)-1) == q
               for fixed in sch.frozen(layer)):
            exact[key] += 1
        else:
            examples.setdefault(key, layer)
    for key in sorted(total):
        q, f = key
        yield dict(n=n, noaid=word(q), maintained=word(f), graphs=total[key],
                   freeze=exact[key], change=total[key]-exact[key],
                   first_change=word(examples.get(key, ())))
    sch.clear()


def changing(n=2, length=3):
    graph_count, histories, adaptive, losses = 0, 0, 0, Counter()
    full = (1 << n)-1
    for schedule in product(sch.layers(n), repeat=length):
        table = sch.intervals(schedule, full)
        for gifts in product(range(n+1), repeat=length):
            aim = sch.possible(schedule, gifts, full)
            chosen = sch.history(schedule, gifts, full)
            if sch.forecast(table, gifts) != aim or tuple(map(int.bit_count, chosen)) != aim:
                raise AssertionError((schedule, gifts, chosen, aim))
            histories += 1
            live = full
            # A deliberately myopic control, break ties using the smallest mask.
            for layer, gift in zip(schedule, gifts, strict=True):
                states = sch.reachable(layer, live, gift)
                live = min(states, key=lambda s: (-s.bit_count(), s))
            losses[aim[-1]-live.bit_count()] += 1
            adaptive += (chosen[-1].bit_count() != live.bit_count())
        graph_count += 1
        if graph_count % 512 == 0:
            sch.clear()
    sch.clear()
    return dict(n=n, length=length, networks=graph_count, cases=histories,
                all_optimal=histories, myopic_suboptimal=adaptive,
                gap=word([losses[d] for d in range(n+1)]))


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    dump(out, "fixed", [row for n in (2, 3) for row in uniform(n)])
    dump(out, "varying", [changing()])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
