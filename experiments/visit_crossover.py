"""I4h. Cost crossover between the two raw families on comparable model classes."""
from __future__ import annotations

from heapq import heappush,heappop
from math import isqrt

import numpy as np
from scipy.optimize import minimize_scalar

from .common import table
from .visit_grid import OUT
from .visit_relax import slopes,relief,trial
from genesis.visit_risk import first_worst


def witness(b,lo,hi):
    r = 1./(hi+1)
    s = 1./np.arange(1,lo+1)-1./(lo+1)

    def evaluate(p,design=False):
        z = p*s
        q = z*(1.-z)
        # Terms j>=2 are increasing on the relevant probability interval.
        q[0] = min(q[0],(p*(1.-r))*(1.-p*(1.-r)))
        d = slopes(q)
        n = relief(d,b)
        v = np.sum(d/n)+(p*r)**2
        return (v,n) if design else v

    r0 = minimize_scalar(lambda p:-evaluate(p),bounds=(.5,1.),method="bounded",
                         options={"xatol":1.e-6})
    p = max((.5,r0.x,1.),key=evaluate)
    v,n = evaluate(p,True)
    return p,v,n


def search(b,tol=.00025):
    best,key = np.inf,None
    todo,finished = [],[]

    def propose(lo,hi):
        nonlocal best,key
        p,v,n = witness(b,lo,hi)
        heappush(todo,(v,lo,hi,p))
        if v>=best:
            return
        h = 1./np.arange(1,lo+2)
        for w in trial(n,b):
            if w[0]<.25/best or w.sum()>b or np.any(w<1):
                continue
            r = first_worst(w,h).risk.mse
            if r<best:
                best,key = r,w

    propose(1,b)
    while todo:
        v,i,j,p = heappop(todo)
        if i==j or v>=best*(1.-tol):
            finished.append(dict(budget=b,lo=i,hi=j,pi=round(p,10)))
        else:
            k = isqrt(i*j) if j>4*i else (i+j)//2
            propose(i,k)
            propose(k+1,j)
    return key,sorted(finished,key=lambda row:row["lo"])


def main():
    records,criteria = [],[]
    for k in range(7,33):
        b = 2**k
        choice,parts = search(b)
        records.extend(dict(budget=b,date=j,reach=x) for j,x in enumerate(choice,1))
        criteria.extend(parts)
        print(k,len(choice),len(parts),flush=True)
    table(OUT/"wide_decisions.csv",records)
    table(OUT/"wide_witnesses.csv",criteria)


if __name__=="__main__":
    main()
