"""I4 deterministic benchmarks, exhaustive small schedules and finite-size risk."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.horizons import geometric,plan,power
from genesis.visit_risk import best_equal,best_cap,first_worst,return_worst
from .common import table

OUT = Path("results/visit_grid")
CURVES = ("geometric01","geometric20","slow","critical","fast","step","floor")
TINY = ("geometric20","critical","jump","floor")


def envelope(name,b):
    if name in ("geometric01","geometric20"):
        return geometric(b,{"geometric01":.01,"geometric20":.2}[name])
    if name in ("slow","critical","fast"):
        return power(b,{"slow":.5,"critical":1.,"fast":2.}[name])
    if name=="floor":
        return .25+.75*geometric(b,.3)
    if name=="step":
        return .6**(np.arange(b+1)//4)
    if name=="jump":
        return (np.arange(b+1)<4).astype(float)
    raise ValueError(name)


def row(name,b):
    h = envelope(name,b)
    a = plan(h)
    n,m,e = best_equal(h)
    t = first_worst(a.counts,h).risk if a.J else None
    k,q = best_cap(a)
    y = return_worst(a,a.cap).risk
    z = return_worst(a,k).risk
    return dict(name=name,**a.summary(),H_end=h[-1],area=a.area,
                equal_n=n,equal_m=m,equal_pi=e.fraction,equal_mse=e.mse,
                first_pi=t.fraction if t else None,first_mse=t.mse if t else .25,
                return_pi=y.fraction,return_mse=y.mse,
                other_cap=k,other_bound=q,other_pi=z.fraction,other_mse=z.mse)


def partitions(b,top=None):
    if not b:
        yield ()
    else:
        for j in range(min(b,top) if top else b,0,-1):
            for rest in partitions(b-j,j):
                yield (j,*rest)


def code(n):
    return " ".join(map(str,n))


@lru_cache(maxsize=None)
def cost(name,n):
    return first_worst(n,envelope(name,len(n))).risk.mse


def small(name,maximum=18):
    best = np.inf
    key = ()
    count = 0
    for b in range(1,maximum+1):
        here = [(cost(name,n),n) for n in partitions(b)]
        full,terms = min(here)
        count += len(here)
        if full<best:
            best,key = full,terms
        a = plan(envelope(name,b))
        new = cost(name,tuple(a.counts)) if a.J else .25
        equal = best_equal(a.upper)[-1].mse
        yield dict(name=name,budget=b,exact_cost=len(here),through=count,
                   all_spent=full,all_spent_profile=code(terms),best=best,
                   best_profile=code(key),ever=equal,proposed=code(a.counts),
                   proposed_mse=new,capped_best=min(.25,best),capped_proposed=min(.25,new))


def main():
    table(OUT/"partitions.csv",(r for k in TINY for r in small(k)))
    rows = []
    for name in CURVES:
        for i in range(4,21):
            rows.append(row(name,2**i))
        print(name,rows[-1]["budget"],flush=True)
    table(OUT/"risks.csv",rows)


if __name__=="__main__":
    main()
