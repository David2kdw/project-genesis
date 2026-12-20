"""I4g. Continuous lower bounds and rounded schedules for the reciprocal envelope."""
from __future__ import annotations

from dataclasses import dataclass
from math import isqrt
from heapq import heappush,heappop
from functools import lru_cache

import numpy as np
from scipy.optimize import isotonic_regression,minimize_scalar

from genesis.horizons import plan,power
from genesis.visit_risk import first_worst,best_equal
from .common import table
from .visit_grid import OUT


def adverse(j,pi,c):
    """Variance terms V(F_j), with no first hits beyond j up to the last depth."""
    f = pi*(1./np.arange(1,j+1,dtype=float)-c)
    return f*(1.-f)


def slopes(q):
    d = isotonic_regression(q-np.r_[q[1:],0.],increasing=False).x
    if d[-1]<-2.e-12:
        raise ArithmeticError("negative fitted drop")
    return np.maximum(d,0.)


def relief(d,budget):
    """Minimize sum(d_i / n_i) with n_i >= 1 in the continuous relaxation."""
    j = len(d)
    if budget<j:
        raise ValueError("insufficient visits")
    if budget==j or d[0]<=0:
        return np.ones(j)
    w = np.sqrt(d)
    denom = np.cumsum(w)
    # Number of terms above their lower limit, in a water-filling solution.
    t = budget-j
    k = np.count_nonzero((t+np.arange(1,j+1))*w>denom)
    n = np.ones(j)
    n[:k] = w[:k]*((t+k)/w[:k].sum())
    if np.min(n)<1.-1.e-8 or abs(n.sum()-budget)>32*np.finfo(float).eps*budget:
        raise ArithmeticError("continuous profile")
    return n


@dataclass(frozen=True,slots=True)
class Choice:
    lo: int
    hi: int
    pi: float
    late: float
    lower: float


def dual(j,end,budget,late):
    """A single adverse world provides a valid lower bound over a depth interval."""
    c = 1./(end+1) if late else 0.
    def value(p):
        q = adverse(j,p,c)
        d = slopes(q)
        return (p*c)**2+np.sum(d/relief(d,budget))
    r = minimize_scalar(lambda p:-value(p),method="bounded",
                        bounds=(.5,1.),options={"xatol":2.e-6})
    if not r.success:
        raise ArithmeticError("adversary")
    low,p = max((value(x),x) for x in (.5,r.x,1.))
    return Choice(j,end,p,c,float(low))


def trial(n,b):
    """Three feasible roundings, including two that preserve every plateau."""
    v = np.maximum(1.,np.floor(n)).astype(np.int64)
    left = b-v.sum()
    if left<0:
        raise ArithmeticError("rounding")
    yield v
    if 0<left<len(v):
        order = np.argsort(v-n,kind="stable")
        u = v.copy()
        u[order[:left]] += 1
        yield u
        # Add full tied groups only. Save any remaining visits.
        ks = np.r_[0,np.flatnonzero(n[1:]!=n[:-1])+1,len(n)]
        s = np.diff(ks)
        u = v.copy()
        for i in np.argsort((v-n)[ks[:-1]],kind="stable"):
            if s[i]<=left and (not i or u[ks[i]-1]>u[ks[i]]):
                u[ks[i]:ks[i+1]] += 1
                left -= s[i]
                if not left:
                    break
        yield u


def search(b,tolerance=.0005):
    h = power(b,1.)
    k,m,r = best_equal(h)
    best = r.mse
    best_n = np.full(m,k)
    a = plan(h)
    queue,pruned = [],[]
    evals,trial_count = 0,0

    def candidate(n):
        nonlocal best,best_n,trial_count
        if not len(n) or n.sum()>b or np.any(n[:-1]<n[1:]):
            raise ArithmeticError("integer candidate")
        if n[0]<1/(4*best):  # immediate hits give variance 1/(4*N_1)
            return
        v = first_worst(n,h[:len(n)+1]).risk.mse
        trial_count += 1
        if v<best:
            best,best_n = v,n

    @lru_cache(maxsize=32)
    def early(j):
        return dual(j,j,b,False)

    def push(lo,hi):
        nonlocal evals
        # On every relevant profile the lower-bound distribution reaches
        # the same h_j=c at lo and stays there through hi.
        low = dual(lo,hi,b,True)
        base = early(lo)
        winner = low if low.lower>=base.lower else Choice(lo,hi,base.pi,0.,base.lower)
        evals += 1
        heappush(queue,(winner.lower,lo,hi,winner))
        if winner.lower<best:
            d = slopes(adverse(lo,winner.pi,winner.late))
            for n in trial(relief(d,b),b):
                candidate(n)

    if a.J:
        candidate(a.counts)
    push(1,b)
    while queue:
        lower,lo,hi,who = heappop(queue)
        if lo==hi or lower>=best*(1.-tolerance):
            pruned.append(who)
            continue
        middle = isqrt(lo*hi) if hi>4*lo else (lo+hi)//2
        push(lo,middle)
        push(middle+1,hi)
    parts = sorted(pruned,key=lambda x:x.lo)
    if (parts[0].lo!=1 or parts[-1].hi!=b or
            any(x.hi+1!=y.lo for x,y in zip(parts,parts[1:]))):
        raise ArithmeticError("depth coverage")
    lb = min(x.lower for x in parts)
    if best+1.e-11<lb:
        raise ArithmeticError("bounds reversed")
    row = dict(budget=b,intervals=len(parts),nodes=evals,profiles=trial_count,
               lower=lb,upper=best,relative=best/lb-1.,length=len(best_n),
               n=int(best_n[0]),end=int(best_n[-1]),used=int(np.sum(best_n)),
               equal=r.mse,threshold=first_worst(a.counts,h).risk.mse if a.J else .25)
    return row,best_n,parts


def main():
    summaries,lower,profiles = [],[],[]
    for i in range(4,21):
        b = 1<<i
        row,n,parts = search(b)
        print(b,len(parts),round(row["relative"],7),len(n),row["upper"],flush=True)
        summaries.append(row)
        lower.extend(dict(budget=b,from_depth=w.lo,to_depth=w.hi,
                          fraction=w.pi,c=w.late,lower=w.lower) for w in parts)
        profiles.extend(dict(budget=b,j=j,fields=v) for j,v in enumerate(n,1))
    table(OUT/"relax.csv",summaries)
    table(OUT/"dual.csv",lower)
    table(OUT/"profiles.csv",profiles)


if __name__=="__main__":
    main()
