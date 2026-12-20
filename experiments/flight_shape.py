"""D1b route identity. Small conditional permutation tests with no resampling."""
from __future__ import annotations

from functools import lru_cache
from itertools import combinations,permutations
from math import factorial

import numpy as np
from scipy.spatial.distance import cdist

from .common import table


@lru_cache(maxsize=None)
def indexes(k):
    return np.array(list(permutations(range(k))),dtype=int)


def counts(cost):
    """Count all permutations with cost <= trace, bracket near ties.

    Split at k rows. Condition on the k assigned columns. Then all first
    and second partial sums combine freely. Sort and use prefix counts.
    """
    n = len(cost)
    if cost.shape!=(n,n) or n<2 or n>10 or not np.isfinite(cost).all():
        raise ValueError("need finite square costs, n=2...10")
    k = n//2
    top,bottom = indexes(k),indexes(n-k)
    first,last = np.arange(k),np.arange(k,n)
    target = np.trace(cost)
    tol = 1.e-12*max(1.,abs(target))
    below,upto,total = 0,0,0
    for cols in combinations(range(n),k):
        other = np.array([i for i in range(n) if i not in cols])
        a = cost[first,np.array(cols)[top]].sum(axis=1)
        b = np.sort(cost[last,other[bottom]].sum(axis=1))
        below += int(np.searchsorted(b,(target-tol)-a,side="left").sum())
        upto += int(np.searchsorted(b,(target+tol)-a,side="right").sum())
        total += len(a)*len(b)
    if total!=factorial(n) or not 0<=below<upto<=total:
        raise ArithmeticError("permutation count failed")
    return below,upto,total


def matrices(left,right):
    n = len(left)
    a = np.asarray([r[0] for r in left])
    b = np.asarray([r[0] for r in right])
    lengths = np.abs(np.array([r[1] for r in left])[:,None]-np.array([r[1] for r in right]))
    sq = ((a[:,None]-b)**2).sum(axis=-1).mean(axis=-1)
    near = np.zeros((n,n))
    for i,j in np.ndindex(n,n):
        d = cdist(a[i],b[j])
        near[i,j] = .5*(d.min(axis=0).mean()+d.min(axis=1).mean())
    return {"mse":sq,"nearest":near,"length":lengths}


def report(rows,routes,dest,eligible,cut):
    out,mats = [],[]
    cache = {}
    for rule in cut:
        include = {b:set() for b in range(1,6)}
        for r in rows:
            if (r["arm"]=="chain" and r["spec"]=="main" and int(r["trial"])==12
                    and eligible(r,rule)):
                include[int(r["block"])].add(int(r["unit"]))
        for b,c in combinations(range(1,6),2):
            ids = tuple(sorted(include[b] & include[c]))
            n = len(ids)
            left = [routes["chain",b,i] for i in ids]
            right = [routes["chain",c,i] for i in ids]
            common = sum(len(set(x[2]) & set(y[2])) for x,y in zip(left,right))
            if common!=(n if c==b+1 else 0):
                raise ValueError("unexpected overlap in individuals")
            for measure,arr in matrices(left,right).items():
                combo = dict(rule=rule,first=b,second=c,gap=c-b,metric=measure)
                key = (ids,b,c,measure)
                if key not in cache:
                    cache[key] = counts(arr)
                below,upto,total = cache[key]
                match = np.trace(arr)/n
                diff = (arr.sum()-np.trace(arr))/(n*(n-1))
                out.append(dict(**combo,n=n,shared=common,
                                within=match,across=diff,ratio=match/diff,
                                null_mean=arr.mean(),below=below,ties=upto-below,
                                permutations=total,p=upto/total,adjusted=min(1.,10*upto/total)))
                for i,j in np.ndindex(n,n):
                    mats.append(dict(**combo,unit_left=ids[i],unit_right=ids[j],distance=arr[i,j]))
    table(dest/"identity.csv",out)
    table(dest/"distances.csv",mats)
