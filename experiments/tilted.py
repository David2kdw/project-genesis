"""Use the asymptotic work tilt at the matched total-energy budgets, E2d."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import product
from math import floor,log

from genesis.reserve import ideal
from genesis.reserve_exact import Ladder,ln_fraction
from genesis.settled import Settled

from .control import OUT,GRID,SETTINGS,decimal,residual
from .common import table


def scale_interval(r,k,bits=48):
    """Enclose smaller positive root s+s**(-k)=r+r**(-k)."""
    r=Q(r)
    lam=r+r**(-k)
    if (k+1)*r<=k*lam:
        return r,r
    lo,hi=Q(1),r
    for _ in range(bits):
        z=(lo+hi)/2
        sign=z+z**(-k)-lam
        if sign==0:
            return z,z
        if sign>0:
            lo=z
        else:
            hi=z
    if lo<=1 or hi>=r:
        raise ArithmeticError("unresolved near-critical root")
    return lo,hi


def resolve(r,k,n):
    """Use logarithms only to guess floors. Check every placement exactly."""
    r=Q(r)
    cap=r**(k+n)
    c=(r+r**(-k))/2
    for precision in (48,80,160):
        lo,hi=scale_interval(r,k,precision)
        s=float((lo+hi)/2)
        m=round(log(float(cap))/log(s))
        if lo==hi:
            while lo**m>cap:
                m-=1
            while lo**(m+1)<=cap:
                m+=1
            bonus=[residual(cap/lo**(m-j),c) for j in range(k)]
            return m,lo,hi,bonus
        m=floor(log(float(cap))/log(s))
        if not hi**m<=cap<lo**(m+1):
            continue
        bonus=[]
        for j in range(k):
            t=floor((log(float(cap))-(m-j)*log(s))/-log(float(c)))
            if t<0 or not (cap*c**t>=hi**(m-j) and cap*c**(t+1)<lo**(m-j)):
                break
            bonus.append(t)
        if len(bonus)==k:
            return m,lo,hi,bonus
    raise ArithmeticError("a residual threshold needs algebraic comparison")


def tilted(arg):
    (rr,k),n=arg
    r=Q(rr)
    obj=Settled(r,k,r**(n+k))
    m,lo,hi,bonus=resolve(r,k,n)
    law=[float(obj.p),float(1-obj.p)]
    theta,best=ideal(law,-log(float(obj.c)))
    if abs(float((lo+hi)/2/obj.lam)-best[0])>1.e-10:
        raise ArithmeticError("Rényi tilt did not reproduce ladder scale")
    ladder=Ladder(m-k,obj.p,k)
    visits=[bonus[j] if j<k else 0 for j in range(m-k+1)]
    salvage=(1-obj.p)*ladder.full_reward(visits)
    fixed=ladder.full_mean()
    total=fixed+salvage
    if total>obj.mean:
        raise ArithmeticError("tilted duration exceeded feedback upper bound")
    return dict(ratio=rr,k=k,units=n,energy=(n+k)*log(float(r)),theta=theta,
                setting=best[0],lower=str(lo),upper=str(hi),steps=m,
                bonus_counts=" ".join(map(str,bonus)),top=obj.n,
                fixed=decimal(fixed),bonus=float(salvage),total=decimal(total),
                log_total=ln_fraction(total),log_optimal=ln_fraction(obj.mean),
                feedback_ratio=float(obj.mean/total))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        table(OUT/"tilt.csv",pool.map(tilted,product(SETTINGS,GRID)))
