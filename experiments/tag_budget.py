"""D2d. Direct contrasts, repeated records and equal mutual information."""
from __future__ import annotations

from functools import lru_cache
from itertools import product
from math import log,log1p

import numpy as np
from scipy.special import hyp1f1
from scipy.optimize import brentq
from scipy.stats import binom,poisson

from genesis.relations import Relations
from .ages import OUT
from .common import table
from .tag_exact import EXAMPLES
from .tags import Spectrum,patterns

LEVELS = (0.001,.01,.05,.1,.2,.25,.3,.4,.45,.49)
RECORDS = (2,3,4,5,6,7,8,16,32,64)
MANY = (8,32,128,512,2048)
VARIANCES = (.01,.125,1.,1.25,1.5,5.)
S_CRIT = 1/(4*log(2)-2)


def information(d):
    """Mutual information in bits for constant absolute posterior confidence d."""
    if d==1.:
        return 1.
    if not 0<=d<=1:
        raise ValueError("confidence in [0,1] required")
    return ((1+d)*log1p(d)+(1-d)*log1p(-d))/(2*log(2))


def magnitude(bits):
    if not 0<=bits<=1:
        raise ValueError("use at most one bit per date")
    return brentq(lambda x:information(x)-bits,0.,1.,xtol=1.e-15)


def conditional(counts,p,s):
    """Sherman-Morrison form with nonnegative terms, no eigenvalue cancellation."""
    v = np.asarray(p)
    w = np.asarray(counts)/(s+2*v*(1-v))
    a = np.sum(w,axis=-1)
    c = np.sum(w*v**2,axis=-1)
    mixed = sum(w[...,i]*w[...,j]*(v[i]-v[j])**2
                for i in range(len(v)) for j in range(i))
    return (1+2*c)/(a+2*mixed)


def constant(m,s,d):
    k = np.arange(m+1)
    weights = binom.pmf(k,m,.5)
    var = conditional(np.stack((k,m-k),axis=-1),[(1+d)/2,(1-d)/2],s)
    return float((weights@var)/weights.sum())


@lru_cache(maxsize=256)
def sparse_counts(m):
    """All cases through 128 dated records, conditional on the count."""
    k,j = np.tril_indices(min(m,128)+1)
    w = binom.pmf(j,k,.5)
    return k,np.stack((j,k-j,m-k),axis=-1),w


def erasure(m,s,q):
    if m>128 and m*q>0:
        # P(K >= 129) <= (e * E[K]/129)^129 by the exponential moment.
        if m*q>=129 or 129*(1+log(m*q/129))>log(1.e-50):
            raise ValueError("insufficient coverage of the binomial tail")
    k,counts,weight = sparse_counts(m)
    # k ~ Bin(m,q), observed old count j ~ Bin(k,1/2)
    w = binom.pmf(np.arange(k[-1]+1),m,q)[k]*weight
    if abs(w.sum()-1)>1.e-11:
        raise ArithmeticError("count weights")
    loss = conditional(counts,[1.,0.,.5],s)
    return float((w@loss)/w.sum())


def asymptotic(s,d,q):
    if d<=0 or q<=0:
        raise ValueError("need informative tags")
    return ((s+.5*(1-d*d))*(1+1/d**2),s*(s+.5)/(s+.5*q)+s/q)


def limits(s,b):
    a = 2*s
    return .5/(1+2*log(2)*b/(a+1)), .5*hyp1f1(1,1+a,-b)


def direct(s,b):
    k = np.arange(int(b+40*np.sqrt(b+1)+150))
    p = poisson.pmf(k,b)
    if abs(p.sum()-1)>1e-10:
        raise ArithmeticError("poisson tail")
    return float((p@(s/(2*s+k)))/p.sum())


def critical(s):
    if s>=S_CRIT:
        return None
    def test(b):
        x,y = limits(s,b)
        return y-x
    hi = 2.
    while test(hi)>0:
        hi *= 2
    return brentq(test,1.e-4,hi)


def base():
    for s in (.125,1.,.01,.0001):
        for p in LEVELS:
            d = 1-2*p
            q = information(d)
            for name,(edges,_,_) in EXAMPLES.items():
                g = Relations(len(edges),edges,noise=s)
                a = g.untagged(.5,.25)[1]-Spectrum(g).gain(d*d)
                h = patterns(len(edges))
                k = np.count_nonzero(h,axis=1)
                w = (q*.5)**k * (1-q)**(len(edges)-k)
                b = w @ g.binary(h)[1]
                yield dict(shape=name,m=len(edges),noise=s,wrong=p,bits=q,
                           noisy=a,erased=b,diff=b-a)
            for m in RECORDS:
                x,y = constant(m,s,d),erasure(m,s,q)
                yield dict(shape="parallel",m=m,noise=s,wrong=p,bits=q,
                           noisy=x,erased=y,diff=y-x)


def many():
    for m,b,s in product(MANY,(.1,1.,2.,4.,8.),VARIANCES):
        d = magnitude(b/m)
        a = constant(m,s,d)
        c = erasure(m,s,b/m)
        low,high = limits(s,b)
        if abs(high-direct(s,b))>1.e-12:
            raise ArithmeticError("fixed-budget Poisson limit")
        yield dict(m=m,total_bits=b,noise=s,d=d,noisy=a,erased=c,diff=c-a,
                   noisy_limit=low,erased_limit=high,limit_diff=high-low)


def cases():
    for p,s in product(LEVELS,(.125,1.,.01,.0001)):
        d = 1-2*p
        q = information(d)
        a,b = asymptotic(s,d,q)
        x = q*(1-d*d)/(2*(d*d-q))
        if (a-b)*(x-s)<0:
            raise ArithmeticError("threshold sign")
        yield dict(wrong=p,noise=s,bits=q,noisy_const=a,erased_const=b,threshold=x)


def boundaries():
    for s in VARIANCES:
        b = critical(s)
        for ref in ([.125,8.,128.,2048.] if b is None else [.5*b,b,2*b]):
            low,high = limits(s,ref)
            value = direct(s,ref)
            if abs(value-high)>1.e-11:
                raise ArithmeticError("boundary check")
            yield dict(noise=s,root=b or "",budget=ref,noisy=low,erased=high,
                       diff=high-low,poisson=value,error=abs(value-high))


if __name__=="__main__":
    table(OUT/"budgets.csv",base())
    table(OUT/"per_edge.csv",cases())
    table(OUT/"many.csv",many())
    table(OUT/"boundaries.csv",boundaries())
