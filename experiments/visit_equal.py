"""Finite equal-exposure risk bounds with rational arithmetic."""
from __future__ import annotations

from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as Q
from pathlib import Path

from genesis.equal_visits import (ambiguity,bernoulli_lower,ever,pair_tv,
                                  polynomial,raw_variance_lower)
from .common import table

OUT = Path("results/visit_equal")
FLOORS = (Q(1,100),Q(1,1000),Q(1,10000))
VISITS = tuple(2**i for i in range(2,13))
FIELDS = (100,10000,1000000,10000000000)
MAXK = 64
FACTORS = tuple(Q(i,64) for i in range(1,13))


def decimal(x,up=False):
    with localcontext() as ctx:
        ctx.prec = 14
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def lower_set(m,e):
    for k in range(1,min(m,MAXK+1)):
        for factor in FACTORS:
            b = k*factor/m
            if e>=b:
                continue
            tv = pair_tv(m,k,b)
            if tv<Q(1,min(FIELDS)):
                yield k,b,tv,ambiguity(k,e,b)


def upper_set(m,e,full):
    yield ever(m,e)
    yield full
    for k in range(1,min(m,MAXK+1)):
        yield polynomial(m,k,e)
        if 2*k<=m:
            for j in (1,2,4,8):
                b = Q(j*k,m)
                if e<b<1:
                    yield polynomial(m,k,e,b)


def benchmark(m,e):
    delta = ambiguity(m,e)
    pop = delta**2/4
    full = polynomial(m,m,e)
    if full.bias!=delta/2:
        raise ArithmeticError("population discrepancy")
    danger = raw_variance_lower(m,e)
    upper = list(upper_set(m,e,full))
    lower = list(lower_set(m,e))
    for n in FIELDS:
        simple = bernoulli_lower(n)
        mid,k,b,tv,gap = max([(Q(0),0,0,0,0)]+[
           ((1-n*tv)*g*g/4,k,b,tv,g) for k,b,tv,g in lower if n*tv<1])
        lo,method = max((mid,"pair"),(simple,"bernoulli"),(pop,"population"))
        risks = [u.upper(n) for u in upper]
        i = min(range(len(upper)),key=lambda j:risks[j][0])
        hi,w = risks[i]
        u = upper[i]
        if not lo<=hi<=Q(1,4):
            raise ArithmeticError("crossed risk bounds")
        yield dict(floor=str(e),visits=m,fields=n,ambiguity=decimal(delta),
                   population=decimal(pop),bernoulli=decimal(simple),
                   pair=decimal(mid),degree=k,endpoint=str(b),gap=decimal(gap),
                   total_tv=decimal(n*tv,True) if k else "",
                   lower=decimal(lo),reason=method,
                   upper=decimal(hi,True),rule=u.name,k=u.degree,b=str(u.endpoint),
                   weight=decimal(w),ever=decimal(risks[0][0],True),
                   full_shrunk=decimal(risks[1][0],True),
                   full_raw_lower=decimal(danger/n))


def main():
    rows = []
    for e in FLOORS:
        for m in VISITS:
            rows.extend(benchmark(m,e))
            print(e,m,len(rows),rows[-1]["reason"],flush=True)
    table(OUT/"limits.csv",rows)


if __name__=="__main__":
    main()
