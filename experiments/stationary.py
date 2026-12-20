"""E2d. Certify deterministic stationary benchmarks with an excursion tree."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from heapq import heappush,heappop
from itertools import product

from genesis.settled import Settled
from genesis.stationary import excursion

from .common import table
from .control import OUT


def dyadic_certificate(arg,*,depth=384,max_cells=128,tolerance=Q(1,100000)):
    r,n=arg
    obj=Settled(r,3,Q(r)**(n+3))
    a=Q(1,2)
    b=1-1/(obj.cap*obj.lam)
    best=Q(0)
    loc=a
    queue=[]
    visits=0
    passes=0
    def bound(l,u,upper):
        nonlocal visits,passes
        value,size,iterations=excursion(obj.cap,obj.c,obj.p,l,u,depth,upper=upper)
        visits+=size
        passes+=iterations
        return value

    def push(l,u):
        heappush(queue,(-bound(l,u,True),l,u))

    def point(x):
        nonlocal best,loc
        value=bound(x,x,False)
        if value>best:
            best,loc=value,x

    for x in sorted({a,b,obj.p,1/obj.lam}):
        if a<=x<=b:
            point(x)
    push(a,b)
    while len(queue)<max_cells and -queue[0][0]>best*(1+tolerance):
        _,l,u=heappop(queue)
        center=(l+u)/2
        point(center)
        push(l,center)
        push(center,u)
    high=-queue[0][0]
    if high<best or best>obj.mean:
        raise ArithmeticError("invalid continuum bound")
    min_excess=obj.mean/high-1
    record=dict(ratio=r,k=3,units=n,depth=depth,visits=visits,passes=passes,
                cells=len(queue),setting=str(loc),setting_float=float(loc),
                lower=float(best),upper=float(high),
                lower_floor_nano=int(best*10**9),upper_ceil_nano=-((-high*10**9)//1),
                relative_width=float(high/best-1),
                optimal=float(obj.mean),min_excess=float(min_excess),
                strict=int(min_excess>0),full_certificate=int(obj.cutoff is not None or obj.bridge))
    # Every leaf interval is closed, including the extreme cost boundaries.
    leaves=[]
    previous=a
    for neg,l,u in sorted(queue,key=lambda row:row[1]):
        if l!=previous or u<=l:
            raise ArithmeticError("gap in coverage")
        previous=u
        leaves.append(dict(ratio=r,units=n,depth=depth,left=str(l),right=str(u),
                           upper=float(-neg),upper_ceil_nano=-((neg*10**9)//1)))
    if previous!=b:
        raise ArithmeticError("incomplete certificate")
    return record,leaves


def solve(args):
    return dyadic_certificate(args[0],depth=args[1],max_cells=args[2])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--depth",type=int,default=384)
    parser.add_argument("--cells",type=int,default=128)
    parser.add_argument("--trial",action="store_true")
    flags=parser.parse_args()
    jobs=list(product(("6/5","4/3","3/2"),range(4)))
    with ProcessPoolExecutor(flags.workers) as pool:
        rows,parts=zip(*pool.map(solve,((a,flags.depth,flags.cells) for a in jobs)))
    for row in rows:
        print(*(round(v,6) if isinstance(v,float) else v for k,v in row.items() if k not in ("k","setting")))
    if not flags.trial:
        table(OUT/"stationary.csv",rows)
        table(OUT/"cover.csv",(leaf for group in parts for leaf in group))
