"""D2i. Risk envelopes for independent date reports and whole-archive index selection."""
from __future__ import annotations

from itertools import product
from math import ceil, e, log2
from pathlib import Path

import numpy as np

from .common import table

OUT = Path("results/rare")
SIZES = (8,12,16,20,24,32,40)
REAL = np.longdouble
LN2 = np.log(REAL(2))


def counts(m,p):
    """Finite binomial (m) or Poisson (m=None, p=mean) nonnegative support.

    The discarded probability is at most exp(-128) by a Chernoff bound.
    Products start at the mode, preserving even extremely small blank odds
    on systems with extended-range long doubles.
    """
    p = REAL(p)
    if m is None:
        if not 0<=p<=4096:
            raise ValueError("invalid Poisson mean")
        mean,mode = p,int(p)
    else:
        if not isinstance(m,int) or m<1 or not 0<=p<=1 or p*m>4096:
            raise ValueError("small-mean binomial required")
        mean,mode = m*p,int((m+1)*p)
    hi = ceil(e*float(mean))+129
    if m is not None:
        hi = min(m,hi)
    index = np.arange(hi+1,dtype=REAL)
    wt = np.zeros_like(index)
    if p==0 or (m is not None and p==1):
        wt[0 if p==0 else m] = 1
        return index,wt
    ratio = (p/index[1:] if m is None else (m-index[1:]+1)*p/((1-p)*index[1:]))
    wt[mode] = 1
    wt[mode+1:] = ratio[mode:].cumprod()
    wt[:mode] = (1/ratio[:mode][::-1]).cumprod()[::-1]
    return index,wt/wt.sum()


def entropy(p):
    p = REAL(p)
    if not 0<=p<=1:
        raise ValueError("invalid probability")
    if p==0 or p==1:
        return REAL(0)
    return -(p*np.log(p)+(1-p)*np.log1p(-p))/LN2


def index_cost(m,p,k):
    """Mutual information in bits and probability of blank output."""
    if not isinstance(k,int) or not (0<=k<=m):
        raise ValueError("invalid selection size")
    n,w = counts(m,p)
    if not k:
        return REAL(0),REAL(0)
    blank = min(REAL(1),w[:k].sum())
    log_ratio = np.zeros_like(n[k:])
    for j in range(k):
        log_ratio += np.log((m-j)/(n[k:]-j))
    return entropy(blank)+w[k:] @ log_ratio/LN2,blank


def g(n,s):
    """Known-old risk with n direct, independently noisy current records."""
    return 2*s/(s+2*n)


def exact_ages(m,n,s):
    """Full date information, with the common origin unknown."""
    old = 1-n/m
    return s/m+old**2*s/(n*old+s/2)


def use_means(m,s,k,q,var=0.):
    """Risk of shrinkage with k selected fresh and an unknown remainder.

    q is the conditional mean of the fresh *proportion* in the remainder,
    var is its conditional variance. k=m uses only the fresh average.
    """
    n = np.maximum(1,m-k)
    w = 2*k/(s+2*k)
    mse = w*w*s/np.maximum(k,1)+(1-w)**2*(2*((1-q)**2+var)+s/n)
    return np.where(k==m,s/m,mse)


def indexed(m,p,k,s):
    n,mass = counts(m,p)
    selected = np.where(n>=k,k,0)
    prop = (n-selected)/np.maximum(1,m-selected)
    losses = use_means(m,s,selected,prop)
    return mass @ losses,mass @ selected


def independent(m,p,bits,s):
    """Use independent exact dates with blanks, reporting only selected-fresh to the reader."""
    if not 0<p<1 or bits<0 or s<=0:
        raise ValueError("invalid protocol")
    rate = bits/(m*entropy(p))
    if rate>1+1.e-15:
        raise ValueError("budget exceeds dates' entropy")
    rate = min(REAL(1),rate)
    n,mass = counts(m,p*rate)
    q = p*(1-rate)/(1-p*rate)
    v = q*(1-q)/np.maximum(1,m-n)
    loss = use_means(m,s,n,q,v)
    return mass @ loss,mass @ n,mass[0],rate


def curve(m,p,k,s):
    n,mass = counts(m,p)
    bits,blank = index_cost(m,p,k)
    cost = k*log2(1/p)
    risk,num = indexed(m,p,k,s)
    ind,found,miss,rate = independent(m,p,bits,s)
    alt,alt_n,alt_zero,alt_rate = independent(m,p,cost,s)
    cnt,pw = counts(None,k)
    full = mass @ exact_ages(m,n,s)
    oracle = mass @ g(n,s)
    no_date = use_means(m,s,0,p,p*(1-p)/m)
    # Scientific text avoids rounding e^-1024 to zero in float64.
    tiny = np.format_float_scientific(blank,precision=12)
    return dict(m=m,p=p,k=k,s=s,fresh=m*p,log_bits=cost,index_bits=bits,
                index_units=bits/log2(1/p),index_blank=tiny,index_n=num,
                revealer=rate,independent_n=found,independent_blank=miss,
                nominal_revealer=alt_rate,nominal_n=alt_n,nominal_blank=alt_zero,
                known_old_and_dates=oracle,dates=full,unmarked_mean=float(no_date),
                indexed=risk,independent=ind,nominal=alt,
                limit_index=g(k,s),limit_independent=pw @ g(cnt,s))


if __name__=="__main__":
    table(OUT/"rare.csv",(curve(2**i,2.**(-.75*i),k,s)
        for i,k,s in product(SIZES,(1,2,4),(.01,.125,1.,5.))))
