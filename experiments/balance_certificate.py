"""Exact collapse checks for the two skew-current balance controls."""
from fractions import Fraction

from .balance import OUT,design
from .provision_proof import a,b,cover,num,check,Box
from .common import table


def advance(x,w):
    m = sum(w)
    z = [i*(a+b*(m-y)) for i,y in zip(x,w)]
    u = sum(z)
    factor = cover(u)/u
    return [g*factor for g in z]


def certify(c,arm,K):
    x,w = ([num(Fraction(int(i),K)) for i in v] for v in c.counts)
    if arm=="previous":
        w = [sum(w)/c.r]*c.r
    elif arm!="unaltered":
        raise ValueError("wrong control")
    for t in range(51):
        u,v = sum(x),sum(w)
        largest = Box(max(u.lo,v.lo),max(u.hi,v.hi))
        gap = num(".13")-largest
        if gap.lo>0:
            return dict(history=c.i,r=c.r,step=t,**check(arm,"lower_basin",gap))
        x,w = advance(x,w),x
    raise ArithmeticError("failed to certify by step 50")


def rows():
    cfg,cells = design()
    K = cfg["base"]*cfg["multiplier"]
    for c in cells:
        for arm in ("unaltered","previous"):
            yield certify(c,arm,K)


if __name__=="__main__":
    table(OUT/"collapse.csv",rows())
