"""Angular availability, private tests and deadline changes. CNS5 input optional.

No downloads, only aggregate tables. From repository root use
  python -m phase2.experiments.ellipse --catalogue .local/cns5.tsv
"""
from __future__ import annotations

from argparse import ArgumentParser
from pathlib import Path
from collections import Counter

import numpy as np
from scipy.constants import light_year, parsec

from experiments import cns5
from ..models.ellipse import links, sweep, Lottery
from ..models.witnesses import thin
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "ellipse"
K = (2, 8, 32, 64)
SPARE = (.125, .25, .5, .75, 1., 1.25, 1.5, 1.75, 1.999999)
SEED = 185741


def strip(k, distant, start=-1):
    r = 4*k*k
    w = 3*np.arange(k-1)-(k-2)*1.5
    row = [(r, u) for u in w]
    return np.array([(start, 0)]+row+[(2*r+3*i, 0) for i in range(distant)])


def example(out):
    rows = []
    for k in K:
        n = 100
        lot = Lottery.make(k, k+n)
        for start, a in ((-1., 1.), (-1., 2.25), (1/3, 1.)):
            g = links(strip(k, n, start), a)
            e = g.individual()
            m = g.samples(e)
            if g.inward or not (m[k:] == (1 if e.sum() == 1 else k-1)).all():
                raise ArithmeticError("strip geometry")
            rows.append(dict(k=k, first_x=start, spare=a, n=len(g), early=e.sum(),
                             row_iid=lot.accuracy(m[1:k]).mean(),
                             far_iid=lot.accuracy(m[k:]).mean(),
                             far_agree=min(k, 1+m[k])/k, mean_iid=lot.accuracy(m).mean()))
    dump(out, "strip", rows)


def catalogue(data):
    a = cns5.verify(data)
    a = a[(a[:, 6] >= 40) & (np.isnan(a[:, 1]) | (a[:, 2] == 1))]
    x = cns5.coordinates(a)*(parsec/light_year)
    take = thin(x, 1., np.argsort(np.linalg.norm(x, axis=1), kind="stable"))
    if len(take) != 4845:
        raise ArithmeticError("different station list")
    return x[take]


def report(g, lot, delta, at, event, side, prefix):
    s = g.slack
    a = event.slack
    previous = 0 if at == 0 else s[at-1]
    b = at+event.arcs
    following = SPARE[-1] if b == len(s) else s[b]
    t1, t2 = (a+previous)/2, (a+following)/2
    old, new = g.restrict(t1), g.restrict(t2)
    e1, e2 = old.individual(), new.individual()
    m1, m2 = old.samples(e1), new.samples(e2)
    direct = sum(lot.value[j]-lot.value[i] for i, j in zip(m1, m2))
    if direct != delta:
        raise ArithmeticError("extreme step mismatch")
    return dict(**prefix, k=lot.choices, side=side, before=t1, at=a, after=t2,
                early1=e1.sum(), early2=e2.sum(), stop=event.stop, start=event.start,
                more=event.increase, less=event.decrease, rate1=lot.accuracy(m1).mean(),
                rate2=lot.accuracy(m2).mean(), delta_wins=delta/lot.denominator)

def score(g, lots, key):
    early = g.individual()
    m = g.samples(early)
    last = np.array_split(np.arange(len(g)), 4)[-1]
    for k, lot in lots.items():
        cap = np.minimum(1., (g.capacity+1)/k)
        values = lot.accuracy(m)
        cut, value = g.cut(lot)
        if abs(lot.accuracy(g.samples(np.arange(len(g)) < cut)).mean()-value) > 1.e-12:
            raise ArithmeticError("prefix cut mismatch")
        yield dict(**key, k=k, n=len(g), links=len(g.head), early=early.sum(),
                   farthest_early=g.radius[early].max(), heard=m.mean(),
                   private=values.mean(), outer=values[last].mean(),
                   upper=cap.mean(), inside=cut, prefix=value,
                   inside_radius=g.radius[cut-1] if cut else 0.)


def short_days(g, lots, key):
    # Common random draws for all durations, cutoffs and probabilities.
    marks = np.random.default_rng(SEED).random((32, len(g)))
    for p in (.01, .05, .2):
        profiles = np.array([g.individual(draw < p) for draw in marks])
        used = np.array([g.samples(e) for e in profiles])
        for k, lot in lots.items():
            rate = lot.accuracy(used).mean(axis=1)
            yield dict(**key, k=k, p=p, histories=len(marks),
                       short=(marks < p).sum(axis=1).mean(),
                       early=profiles.sum(axis=1).mean(),
                       mean=rate.mean(), low=rate.min(), high=rate.max())


def count(g, lots, key):
    diff = Counter({0: len(g)})
    advance = Counter()
    improve, decline, bigger, smaller = Counter(), Counter(), {}, {}
    arc = 0
    for event in sweep(g):
        diff.update(event.change)
        advance.update(dict(steps=1, arcs=event.arcs, more=event.start > event.stop,
                            fewer=event.start < event.stop, acts=event.stop+event.start > 0,
                            affected=event.increase+event.decrease > 0))
        if event.change:
            for k, lot in lots.items():
                jump = event.delta(lot)
                if jump:
                    log = bigger if jump > 0 else smaller
                    (improve if jump > 0 else decline)[k] += 1
                    if k not in log or abs(jump) > abs(log[k][0]):
                        log[k] = (jump, arc, event)
        arc += event.arcs
    if arc != len(g.tail) or diff != Counter(g.samples(g.individual())):
        raise ArithmeticError("incremental timing mismatch")
    rows, extremes = [], []
    for k, lot in lots.items():
        rows.append(dict(**key, k=k, **advance, better=improve[k], worse=decline[k],
                         equal=advance["steps"]-improve[k]-decline[k]))
        for side, log in (("loss", smaller), ("gain", bigger)):
            if k in log:
                extremes.append(report(g, lot, *log[k], side, key))
    return rows, extremes


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--catalogue", type=Path)
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    example(out)
    if args.catalogue is not None:
        cloud = links(catalogue(args.catalogue.read_bytes()), SPARE[-1])
        if cloud.inward or np.min(np.diff(cloud.slack)) < 1.e-10 or cloud.slack[0] <= 0:
            raise ArithmeticError("resolve near-tie or inward edge")
        lots = {k: Lottery.make(k, int(cloud.capacity.max())) for k in K}
        steps, changes, scores, shorts = [], [], [], []
        for distance in (10, 20, 40, np.inf):
            graph = cloud.restrict(reach=distance)
            key = dict(reach="all" if not np.isfinite(distance) else distance)
            part, picks = count(graph, lots, key)
            steps += part
            changes += picks
            for spare in SPARE:
                g = graph.restrict(spare)
                point = dict(**key, spare=spare)
                scores.extend(score(g, lots, point))
                if spare in (.25, 1., SPARE[-1]):
                    shorts.extend(short_days(g, lots, point))
        for name, rows in (("steps", steps), ("changes", changes),
                           ("scores", scores), ("short", shorts)):
            dump(out, name, rows)


if __name__ == "__main__":
    main()
