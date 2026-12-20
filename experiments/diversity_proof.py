"""Deterministic margins for the critical number of sources."""
from fractions import Fraction
from pathlib import Path

from genesis.conventions import Convention
from genesis.diversity import equilibria,minimum
from .common import table,read
from .provision_proof import a,b,num,check,bound,cover

OUT = Path("results/diversity")


def envelopes():
    """Tangents to coverage with one retry by all first-time losers."""
    for q,u,v in ((".9",".5","1.03"),("1.2","1.03","1.75")):
        t = num(q)
        first = cover(t)
        S = cover(2*t-first)
        derivative = (1-S)*(1+first)
        for w in (u,v):
            z = num(w)
            top = S + (z-t)*derivative
            if top.lo<=0:
                raise ArithmeticError("bad sign")
            yield check("envelope",q+"_at_"+w,z-num("7/4")*top*top)


def margins():
    yield from envelopes()
    for row in bound():
        if row["case"]=="thin":
            yield row
    yield check("minimum","coefficient_at_12",num(".92")-num("11/12"))
    yield check("minimum","strict_delay_potential",a/b-num(".75"))
    x = num(".256")
    yield check("minimum","growth_at_13",cover(x*(a+b*num("12/13")*x))-x)


def table_rows():
    rule = Convention(**read("configs/provision.json")["rule"])
    for k in range(1,21):
        y = equilibria(k,rule)
        if bool(y)!=(k>=13) or minimum(rule)!=13:
            raise ArithmeticError("critical richness mismatch")
        yield dict(k=k,h=float(Fraction(k-1,k)),lower=y[0] if y else None,
                   upper=y[-1] if y else None)


if __name__=="__main__":
    table(OUT/"certificate.csv",margins())
    table(OUT/"boundary.csv",table_rows())
