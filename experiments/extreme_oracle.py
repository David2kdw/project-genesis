"""D2k. Sign oracle risk via a positive one-observation transform and an even power."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from math import ceil,log,pi,sqrt
import argparse

import numpy as np
from scipy.special import roots_legendre

from .common import table
from .extremes import CASES,OUT,SIZES
from .rare import counts,exact_ages


@lru_cache(maxsize=1024)
def panels(length,div,order):
    z,w = roots_legendre(order)
    n = ceil(length*div)
    h = length/(2*n)
    points = h*(2*np.arange(n)[:,None]+1+z)
    return points.ravel(),np.tile(h*w,n)


@lru_cache(maxsize=16)
def transform(div):
    v = np.arange(20*div+1)/div
    w = 1/(div*np.cosh(pi*v/2))
    w[0] *= .5
    return v,w


def sign(m,p,delta,order=20,div=7):
    if m%2 or m<=0 or not 0<p<1 or delta<0:
        raise ValueError("positive even m, valid fraction and nonnegative gap required")
    # Combine both halves of the symmetric one-sample mixture on x >= 0.
    x,w = panels(ceil(delta)+12,2,order)
    wt = w/sqrt(2*pi)*(2*(1-p)*np.exp(-x*x/2)+p*(np.exp(-.5*(x-delta)**2)
                                                     +np.exp(-.5*(x+delta)**2)))
    h = log(p/(1-p))-.5*delta**2
    ell = .5*(np.logaddexp(0.,h+x*delta)-np.logaddexp(0.,h-x*delta))
    r = np.exp(-ell)
    affinity_loss = wt @ (np.expm1(-ell)**2/(1+r*r))
    v,a = transform(div)
    loss = affinity_loss+(np.sin((.5*v[:,None])*ell)**2) @ (wt*4*r/(1+r*r))
    loss = np.minimum(loss,2-loss) # even power
    if loss.min()<0 or loss.max()>=1:
        raise ArithmeticError("transform outside design bounds")
    risk = a @ np.exp(m*np.log1p(-loss))
    affinity_m = np.exp(m*np.log1p(-affinity_loss))
    if risk+1.e-9<affinity_m**2 or risk>affinity_m+1.e-9:
        raise ArithmeticError("sign result outside affinity bounds")
    return np.array([risk,affinity_m**2,affinity_m])


def integrated(m,p,noise,level):
    v,w = panels(24,1,(10,16)[level])
    arr = np.stack([sign(m,p,d,(16,32)[level],(6,9)[level]) for d in v])
    blank = np.exp(m*np.log1p(-p))
    # The three columns tend to blank, blank^2, blank as delta tends to infinity.
    base = np.array([blank,blank*blank,blank])
    noise = np.array(noise)[:,None]
    weights = noise**1.5/sqrt(pi)*(w*v*v)*np.exp(-noise*v*v/4)
    return 2*base+weights @ (arr-base)


def run(job):
    bit,beta = job
    m,p = 2**bit,2.**(-bit*beta)
    trials = [c for i,b,c in CASES if i==bit and b==beta]
    noise = [u if mode=="fixed" else u/log(m) for mode,u in trials]
    coarse = integrated(m,p,noise,0)
    fine = integrated(m,p,noise,1)
    n,w = counts(m,p)
    out = []
    for (regime,u),s,v,z in zip(trials,noise,fine,coarse,strict=True):
        dated = w @ exact_ages(m,n,s)
        out.append(dict(m=m,beta=beta,p=p,regime=regime,u=u,s=s,
                        dates=dated,sign=v[0],affinity_low=v[1],affinity_high=v[2],
                        combined=max(dated,v[0]),abs_change=abs(z[0]-v[0]),
                        rel_change=abs(z[0]/v[0]-1),max_change=np.max(abs(z-v))))
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        groups = pool.map(run,product(SIZES,(.75,.9)))
        table(OUT/"sign.csv",(row for rows in groups for row in rows))
