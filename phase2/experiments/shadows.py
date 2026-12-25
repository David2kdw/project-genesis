"""Outage, resupply and vacancies that change dates. Derivations 73–75."""
import argparse
from itertools import permutations
from math import factorial, sqrt
from pathlib import Path

import numpy as np
from scipy.special import exp1

from ..models.shadows import (aid, fold, keep_guardians, optimum, q_table,
                              rotating, tail)
from .tables import dump

OUT = Path(__file__).resolve().parents[1] / "results" / "shadows"
SEED = 7531433
DRAWS = 512


def exact(n=8):
    inv = np.array(list(permutations(range(n))))
    for r in range(1, n//2+1):
        q = q_table(fold(inv, r))
        for k in range(1, n+1):
            count = np.count_nonzero(q[:, -1] >= k)
            expected = tail(n, r, k)*factorial(n)
            if expected != count:
                raise AssertionError((n, r, k))
            yield dict(n=n, r=r, k=k, total=len(q), observed=count,
                       predicted=expected, mean_final=q[:, -1].mean())


def sample(n, r, draws=DRAWS):
    seed = np.random.SeedSequence([SEED, n, r])
    rng = np.random.Generator(np.random.PCG64(seed))
    for j in range(0, draws, 32):
        inv = np.stack([rng.permutation(n) for _ in range(min(draws-j, 32))])
        q = q_table(fold(inv, r))
        rows = {("cycles", 0, sqrt(np.pi)/2): q[:, -1]*(sqrt(r)/n)}
        for x in (.125, .25, .5, 1, 2, 4, 8):
            t = int(n*x/r)
            rows["Q", x, 1/(1+x)] = q[:, min(t, q.shape[1]-1)]/n
        for b in (.015625, .0625, .25, .5, 1):
            first, late = aid(q, int(b*r), b*r/n)
            rows["flexible", b, 2*sqrt(b)-b] = first
            rows["late", b, b*np.exp(b)*exp1(b)] = late
        yield rows


def summary():
    for a in range(6, 11):
        r = 2**a
        n = r*r//4
        batches = list(sample(n, r))
        for key in batches[0]:
            stat, x, limit = key
            v = np.concatenate([row[key] for row in batches])
            yield dict(n=n, r=r, draws=len(v), stat=stat, x=x, avg=v.mean(),
                       se=v.std(ddof=1)/sqrt(len(v)), lo=v.min(), hi=v.max(),
                       limit=limit)


def absence():
    for r, length in ((2, 1), (4, 2), (6, 3), (8, 5), (12, 5)):
        h = tuple((i+1) % r for i in range(r))
        n = 2*r*(length+1)
        for step, span in ((0, r), (1, 1), (-1, r//2)):
            calendar = rotating(r, length, step, 2*r*length)
            live = list(keep_guardians(h, length, calendar))
            for t in sorted({1, length, 2*length, r*length//2,
                             r*length, 2*r*length}):
                best = optimum(h, length, calendar[:t])
                predicted = n-2*min(t, span*length)
                if not live[t] == best == predicted:
                    raise AssertionError((r, length, step, t, live[t], best))
                yield dict(r=r, length=length, step=step, year=t, full=n,
                           best=best, guardians=live[t], predicted=predicted)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in (("cycles", exact), ("rotations", absence), ("random", summary)):
        dump(out, name, list(rows()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    run(p.parse_args().out)
