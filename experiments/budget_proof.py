"""Independent exact bounds for the matched mutual-information switch at 7 and 8."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

from .ages import OUT
from .common import table


@lru_cache(None)
def grouped(counts):
    # Unknowns are total flow per nonempty posterior group, followed by the
    # common covariance-times-flow level (which equals the minimum variance).
    # Solve the augmented block matrix with rational Gauss-Jordan elimination.
    rows = []
    k = len(counts)
    for i,(p,n) in enumerate(counts):
        d = (F(1,8)+2*p*(1-p))/n
        rows.append([2*p*q+d*(i==j) for j,(q,_) in enumerate(counts)]+[F(-1),F(0)])
    rows.append([F(1)]*k+[F(0),F(1)])
    for i in range(k+1):
        pivot = rows[i][i]
        assert pivot
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(k+1):
            if i!=j:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i],strict=True)]
    return rows[-1][-1]


def rational(m, law):
    hist = Counter(tuple(sorted(Counter(seq).items())) for seq in product(law,repeat=m))
    loss = mass = F(0)
    for counts,v in hist.items():
        prob = v*prod(law[key]**k for key,k in counts)
        loss += prob*grouped(counts)
        mass += prob
    assert mass==1
    return loss


def checks():
    assert 2**198<3**125 and 3**75<2**119
    for n in (7,8):
        x = rational(n,{F(1,4):F(1,2), F(3,4):F(1,2)})
        lo,hi = [rational(n,{F(0):q/2,F(1):q/2,F(1,2):1-q})
                 for q in (F(19,100),F(188,1000))]
        if not ((n==7 and x<lo<hi) or (n==8 and lo<hi<x)):
            raise ArithmeticError("no strict reversal")
        yield dict(m=n, exact_noisy=x, exact_lo=lo, exact_hi=hi,
                   noisy=float(x), erased_lo=float(lo),erased_hi=float(hi))


if __name__=="__main__":
    rows = list(checks())
    table(OUT/"seven_eight.csv",rows)
    for row in rows:
        print(row)
