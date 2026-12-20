"""D2j. Partial selection and stopping costs in finite and Poisson-sized archives."""
from __future__ import annotations

from itertools import product
from math import floor

import numpy as np

from .common import table
from .rare import REAL,OUT,SIZES,counts,index_cost,indexed,entropy,independent,g,use_means


def partial(m,p,k,s):
    """Select up to k, as a random uniform set or as the first k fresh traces."""
    x,w = counts(m,p)
    selected = np.minimum(x,k)
    prop = (x-selected)/np.maximum(1,m-selected)
    loss = w @ use_means(m,s,selected,prop)
    count = w @ selected
    inspections = count/p
    scan_bits = inspections*entropy(p)
    # H(count) + E log2[choose(m,N)/choose(M,N)] for uniform selection.
    events = np.r_[w[:k],w[k:].sum()]
    events = events[events>0]
    ratio = np.zeros_like(x)
    for j in range(k):
        ratio[j+1:] += np.log2((m-j)/(x[j+1:]-j))
    random_bits = w @ ratio - events @ np.log2(events)
    return scan_bits,count,loss,random_bits


def prefix(m,p,s,n):
    """Independent fixed block of n exact dates, blank elsewhere."""
    if n==0:
        return REAL(use_means(m,s,0,p,p*(1-p)/m))
    k,w = counts(n,p)
    rest = np.maximum(1,m-k)
    q = p*(m-n)/rest
    var = p*(1-p)*(m-n)/(rest**2)
    return w @ use_means(m,s,k,q,var)


def match(m,p,s,bits):
    """Interpolate two stopping thresholds and compare rounded inspection effort."""
    target = bits*p/entropy(p)
    n,w = counts(m,p)
    j,e = 0,REAL(0)
    lo = partial(m,p,0,s)[2]
    while j<m:
        inc = w[j+1:].sum()
        hi = partial(m,p,j+1,s)[2]
        if target<=e+inc:
            alpha = (target-e)/inc
            loss = (1-alpha)*lo+alpha*hi
            visits = target/p
            t = floor(visits)
            beta = visits-t
            c = prefix(m,p,s,t)
            d = prefix(m,p,s,t+1) if t<m else c
            return j,alpha,loss,visits,c,(1-beta)*c+beta*d
        if not inc:
            break
        lo = hi
        e += inc
        j += 1
    raise ArithmeticError("request too close to saturation for truncated table")


def finite():
    for i,k,s in product(SIZES,(1,2,4),(.01,.125,1.,5.)):
        m = 2**i
        p = 2.**(-.75*i)
        bits,_ = index_cost(m,p,k)
        joint = indexed(m,p,k,s)[0]
        ind = independent(m,p,bits,s)[0]
        scan,n,loss,random = partial(m,p,k,s)
        j,alpha,adaptive,cost,fixed,block = match(m,p,s,bits)
        yield dict(m=m,k=k,s=s,p=p,bits=bits,all_or_blank=joint,independent=ind,
                   partial=loss,partial_uniform_bits=random,partial_scan_bits=scan,
                   partial_fresh=n,partial_inspections=n/p,matched_base=j,
                   matched_extra_probability=alpha,matched_stopped=adaptive,
                   matched_inspections=cost,matched_block=block,floor_block=fixed,
                   nominal_inspection_saving=1-cost/m)


def poisson_limits(lam,k,s):
    """At mp -> lam, match the expected number of confirmed fresh traces."""
    if not lam>0 or not k>=0 or not s>0:
        raise ValueError("need positive lam, s and nonnegative budget")
    n,w = counts(None,lam)
    a,b = counts(None,min(lam,k))
    full = w @ g(n,s)
    ind = b @ g(a,s)
    if k>=lam:
        return ind,full,full,"",""
    accumulated = REAL(0)
    for j in range(len(w)-1):
        at_risk = w[j+1:].sum()
        if accumulated+at_risk>=k:
            prob = (k-accumulated)/at_risk
            capped = w @ g(np.minimum(n,j),s)
            joint = capped+(k-accumulated)*(g(j+1,s)-g(j,s))
            return ind,joint,full,j,prob
        accumulated += at_risk
    raise ArithmeticError("unresolved Poisson threshold")


def short():
    for lam,k,s in product((1.,4.,16.),(.5,1.,2.,4.,8.,16.),(.125,1.)):
        ind,joint,full,j,prob = poisson_limits(lam,k,s)
        yield dict(lam=lam,k=k,s=s,independent=ind,stopped=joint,full=full,
                   base=j,extra_probability=prob,saturated=int(k>=lam))


if __name__=="__main__":
    table(OUT/"stopping.csv",finite())
    table(OUT/"scarce.csv",short())
