"""Verify the archived E2d interval cover from scratch, without policy iteration.

Read only the rational numbers, integer nanocycle bounds, and depth. For each
excursion test the one-sided inequality at its advertised *rounded* bound.
"""
from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

from .common import table


ROOT=Path("results/control")
SCALE=10**9


def check(task):
    summary,branches=task
    r,k,n=Q(summary["ratio"]),int(summary["k"]),int(summary["units"])
    depth=int(summary["depth"])
    p=r**(k+1)/(1+r**(k+1))
    c,cap=r/(2*p),r**(k+n)
    a,b=p.as_integer_ratio()
    before=Q(1,2)
    stop=1-1/(2*c*cap)
    upper=int(summary["upper_ceil_nano"])
    lower=int(summary["lower_floor_nano"])
    thresholds=[]
    x=Q(1)
    while x<=cap:
        thresholds.append(x)
        x=x/c
    powers=[b**i for i in range(depth+1)]

    def residual(left,right,renew,over):
        h=2*c*right
        l=2*c*(1-left)
        # Build the reachable tree forward with branch stocks held as exact
        # Fractions. The key is the number of adverse outcomes at a given depth.
        states={0:cap}
        levels=[]
        for t in range(depth+1):
            horizon=powers[depth-t]
            work={}
            nxt={}
            for i,x in states.items():
                if t>0 and x>=cap:
                    work[i]=(renew*horizon,False)
                elif x*l<1:
                    work[i]=(sum(x>=v for v in thresholds[1:])*SCALE*horizon,False)
                elif t==depth:
                    work[i]=(renew if over else 0,False)
                else:
                    rebate=sum(x>=v for v in thresholds[1:])*SCALE*horizon if over else 0
                    work[i]=(rebate,True)
                    if i in nxt and nxt[i]!=x*h:
                        raise ArithmeticError("inconsistent stock assignment")
                    nxt[i]=x*h
                    nxt[i+1]=x*l
            levels.append((horizon,work))
            states=nxt
            if not states:
                break
        values={}
        for horizon,row in reversed(levels):
            values={i:max(w,SCALE*horizon+a*values[i]+(b-a)*values[i+1]) if active else w
                    for i,(w,active) in row.items()}
        return values[0]-renew*powers[depth]

    if len(branches)!=int(summary["cells"]) or upper<lower or depth<len(thresholds):
        raise ArithmeticError("missing cells or invalid bounds")
    total=0
    for branch in branches:
        l,u=Q(branch["left"]),Q(branch["right"])
        z=int(branch["upper_ceil_nano"])
        if l!=before or u<=l or z>upper or int(branch["depth"])!=depth:
            raise ArithmeticError("coverage or rounding failure")
        if residual(l,u,z,True)>0:
            raise ArithmeticError("advertised upper bound did not pass")
        before=u
        total+=1
    if before!=stop:
        raise ArithmeticError("endpoint missing")
    parameter=Q(summary["setting"])
    if not Q(1,2)<=parameter<=stop or residual(parameter,parameter,lower,False)<0:
        raise ArithmeticError("lower witness failed")
    return dict(ratio=str(r),units=n,depth=depth,intervals=total,
                orientation=1,lower_ok=1,upper_ok=1,coverage_ok=1)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    def read(name):
        with (ROOT/name).open() as fp:
            return list(csv.DictReader(fp))
    cases=read("stationary.csv")
    cells=read("cover.csv")
    def key(row):
        return (row["ratio"],row["units"])
    if {key(t) for t in cases}!={(r,str(n)) for r in ("6/5","4/3","3/2") for n in range(4)}:
        raise ArithmeticError("missing regimes")
    with ProcessPoolExecutor(args.workers) as pool:
        rows=pool.map(check,((t,[l for l in cells if key(l)==key(t)]) for t in cases))
        table(ROOT/"verified.csv",rows)
