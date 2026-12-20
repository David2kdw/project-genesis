"""D2j. Independent conditional simulation plus analytic fourth moments."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import sqrt

import numpy as np
from scipy.stats import binom

from .common import table
from .rare import OUT,curve

SIZE = 2**21
BATCH = 2**16


def weights(m,k,s):
    """Two per-position weights, for the selected and unselected sets."""
    return (np.where(k==m,1./m,np.where(k==0,0.,2/(s+2*k))),
            np.where(k==m,0.,s/((s+2*k)*np.maximum(m-k,1))))


def moments(m,p,s,k,r):
    """Conditional bivariate-normal error moments, averaged over both date protocols."""
    fresh = np.arange(min(m+1,129))[:,None]
    n = np.arange(fresh.size)[None,:]
    prob = binom.pmf(fresh,m,p)*binom.pmf(n,fresh,r)
    prob /= prob.sum()
    j = np.where(fresh<k,0,k)
    a,b = weights(m,j,s)
    d,e = weights(m,n,s)
    changed = 2*(m-fresh)**2
    vi = b*b*changed+s*(j*a*a+(m-j)*b*b)
    vn = e*e*changed+s*(n*d*d+(m-n)*e*e)
    # Conditional on sizes, overlap of two independent uniform fresh subsets.
    mean = j*n/np.maximum(fresh,1)
    var = mean*(fresh-j)*(fresh-n)/np.maximum(1,fresh*(fresh-1))
    u = b*e*changed+s*(j*a*e+n*b*d+(m-j-n)*b*e)
    v = s*(a-b)*(d-e)
    square = (u+v*mean)**2+v*v*var
    fourth = np.array([(3*vi*vi*prob).sum(),(3*vn*vn*prob).sum(),
                       ((3*(vi*vi+vn*vn)-2*vi*vn-4*square)*prob).sum()])
    x,y = (prob*vi).sum(),(prob*vn).sum()
    means = np.array([x,y,x-y])
    return means,fourth-means*means


def draw(rng,m,p,s,k,r,batch):
    fresh = rng.binomial(m,p,size=batch)
    n = rng.binomial(fresh,r)
    j = np.where(fresh<k,0,k)
    shared = rng.hypergeometric(n,fresh-n,j)
    sizes = np.stack([shared,j-shared,n-shared,m-(j+n-shared)])
    both,one,two,neither = rng.normal(size=sizes.shape)*np.sqrt(sizes*s)
    base = (m-fresh)*rng.normal(scale=sqrt(2.),size=batch)+neither
    a,b = weights(m,j,s)
    d,e = weights(m,n,s)
    ei = a*(both+one)+b*(base+two)
    en = d*(both+two)+e*(base+one)
    return np.stack((ei**2,en**2,ei**2-en**2))


def run(item):
    i,(m,k,s) = item
    p = m**(-.75)
    row = curve(m,p,k,s)
    r = float(row["revealer"])
    goal = np.array([row["indexed"],row["independent"],row["indexed"]-row["independent"]])
    mu,var = moments(m,p,s,k,r)
    if np.max(abs(mu-goal))>1.e-12 or min(var)<=0:
        raise ArithmeticError("direct count and conditional moment predictions disagree")
    seed = 62920000+i
    rng = np.random.default_rng(seed)
    avg = np.zeros(3)
    ms = np.zeros(3)
    for _ in range(SIZE//BATCH):
        samples = draw(rng,m,p,s,k,r,BATCH)
        avg += samples.sum(axis=-1)/SIZE
        ms += (samples**2).sum(axis=-1)/SIZE
    out = []
    for j,key in enumerate(("index","ind","index_minus_ind")):
        se = sqrt(var[j]/SIZE)
        out.append(dict(m=m,k=k,s=s,n=SIZE,seed=seed,quantity=key,pred=mu[j],
                        analytic_difference=mu[j]-goal[j],fourth=var[j]+mu[j]**2,
                        theoretical_se=se,mean=avg[j],se=sqrt((ms[j]-avg[j]**2)/(SIZE-1)),
                        z=(avg[j]-mu[j])/se))
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    jobs = enumerate(product((256,4096),(1,4),(.125,1.)))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        table(OUT/"repeat.csv",(row for block in pool.map(run,jobs) for row in block))
