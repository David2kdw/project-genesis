"""Post hoc re-use of the frozen seam policies as unwitting instructors.

No simulation of the observer's learning. Its value is calculated at the
Bayesian optimum, given exactly the readings described in notes 23–24.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

from ..models.seam_exam import exam, scenes
from ..models import seams as m
from .seams import FEE, N, OUT as STUDY, SEED, conditions
from .tables import dump

OUT = STUDY.parent / "listeners"
C = FEE/16
D = .5-C


def anchors(w, n, echo):
    """Given the question and where an actual probe was made, was its
    response already known? Exhaust the clear/blur/two challenges.
    """
    q = defaultdict(list)
    a, b = m.score_tables(w[None, :])
    for board in scenes(n):
        pattern = board.as_board([np.arange(n)]).codes()[0]
        act, probe = a[0, pattern], b[0, pattern]
        tied = np.count_nonzero(act == act.max()) > 1
        ask = int(probe.max()) + int(w[m.ECHO])*(tied and echo) > act.max()
        tests = probe == probe.max()
        if not ask:
            value = 0
        elif len(board.possible) == 1:
            value = 1
        else:
            value = 1 - tests[list(board.possible)].sum()/tests.sum()
        q[board.exam].append(value)
    return {name: np.mean(rows) for name, rows in q.items()}


def mixtures(w, n, echo):
    anchor = anchors(w, n, echo)
    result = exam(w, n, echo, fee=FEE)
    out = {}
    for kind in ("blur", "two"):
        tau = (anchor["clear"] + anchor[kind])/2
        yield_old = (result["clear_net"] + result[kind+"_net"])/2
        regret = 1-C/2-yield_old
        if (C*anchor["clear"] + .5*anchor[kind])/2 > regret+1e-10:
            raise ArithmeticError("regret bound")
        for name, value in dict(old=yield_old, tau=tau, one=D*tau,
                                eight=D*(1-(1-tau)**8)).items():
            out[kind+"_"+name] = value
    return out


def ordinary(w, echo, run):
    """The same reference sea used for the original held-out comparisons."""
    rng = np.random.default_rng([SEED, run, 2])
    sea = m.boards(rng, 4096, N, .5)
    a = m.choose(w[None, :], sea.codes(), echo=echo)
    posterior = sea.posterior()
    # The observer knows the location of the *actual* query.
    p = posterior[np.arange(len(posterior)), a.test[0]]
    ask = a.ask[0]
    benefit = ask * np.maximum(abs(p-.5)-C, 0)
    certain = (p == 0) | (p == 1)
    return dict(sea_old=m.check(a, posterior, FEE)["net"].mean(),
                sea_one=benefit.mean(), sea_certain=(benefit*certain).mean(),
                sea_uncertain=(benefit*(~certain)).mean())


def perfect(n, q):
    """Optimal informed one-seam policy. Skip if indifferent."""
    result = m.oracle(n, q, FEE)
    ans = 0
    for d, mass in zip(result["d"], result["mass"], strict=True):
        if d > 1 and 1/d > C:
            ans += mass * max(.5-1/d-C, 0)
    return dict(q=q, old=result["passive"]+result["gain"], one=ans)


def generate(out, source=STUDY):
    out.mkdir(parents=True, exist_ok=True)
    groups = {case.name: case.setting.echo for case in conditions()}
    rows = []
    by_group = defaultdict(list)
    with (source / "weights.csv").open() as fh:
        for rec in csv.DictReader(fh):
            name = rec["case"]
            run = int(rec["run"])
            w = np.array([int(rec[f"w{i}"]) for i in range(m.DIM)], np.int16)
            echo = groups[name]
            scores = {**mixtures(w, N, echo), **ordinary(w, echo, run)}
            rows.append(dict(case=name, run=run, **scores))
            by_group[name].append(scores)
    summaries = []
    for name, block in by_group.items():
        for key in block[0]:
            x = np.array([s[key] for s in block])
            summaries.append(dict(case=name, measure=key, runs=len(x), mean=x.mean(),
                                  sd=x.std(ddof=1), se=x.std(ddof=1)/np.sqrt(len(x))))
    dump(out, "scores", rows)
    dump(out, "groups", summaries)
    dump(out, "perfect", [perfect(N, q) for q in np.linspace(0, 1, 101)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=STUDY)
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    generate(args.out, args.source)
