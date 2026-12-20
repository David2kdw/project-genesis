"""D2k. What remains recoverable from an undated archive when precision changes?"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import ceil,log,sqrt

import numpy as np
from scipy.special import gammainc,ndtr,ndtri

from .common import table
from .rare import OUT,SIZES

N = 131072
CASES = tuple(product(SIZES,(.75,.9),
                      (("fixed",.01),("fixed",.125),("fixed",1.),
                       ("scaled",.25),("scaled",2.),("scaled",8.))))


def boundary(beta):
    if not .5<beta<1:
        raise ValueError("beta must be strictly between 1/2 and 1")
    return beta-.5 if beta<=.75 else (1-sqrt(1-beta))**2


def limit(beta,tau):
    return 2*gammainc(1.5,.5*tau*boundary(beta))


def both(rng,n):
    """Min, max of n standard normals using conditional uniform order statistics."""
    x = np.maximum(1,n)
    u = -np.expm1(-rng.exponential(size=len(n))/x)
    v = -(1-u)*np.expm1(-rng.exponential(size=len(n))/np.maximum(1,n-1))
    first,last = ndtri(u),-ndtri(v)
    return np.where(n>0,first,np.inf),np.where(n==0,-np.inf,np.where(n==1,first,last))


def sample(rng,size,m,p,s):
    """Older level at zero. The target change has the opposite sign to D."""
    pilot = ceil(sqrt(m))
    n = m-pilot
    target = rng.normal(scale=sqrt(2.),size=size)
    center = rng.binomial(pilot,p,size=size)*target/pilot+rng.normal(scale=sqrt(s/pilot),size=size)
    fresh = rng.binomial(n,p,size=size)
    u,v = both(rng,n-fresh)
    x,y = both(rng,fresh)
    a = np.minimum(sqrt(s)*u,sqrt(s)*x+target)-center
    b = np.maximum(sqrt(s)*v,sqrt(s)*y+target)-center
    return target,center,np.where(abs(a)>abs(b),a,b),fresh


def individual(rng,size,m,p,s):
    pilot = ceil(sqrt(m))
    target = rng.normal(scale=sqrt(2.),size=size)
    times = rng.random((size,m))<p
    y = rng.normal(scale=sqrt(s),size=(size,m))+times*target[:,None]
    center = y[:,:pilot].mean(axis=1)
    a = y[:,pilot:].min(axis=1)-center
    b = y[:,pilot:].max(axis=1)-center
    return target,center,np.where(abs(a)>abs(b),a,b),times[:,pilot:].sum(axis=1)


def likelihood(x,n,p,s,level=1):
    """Conditional likelihood of the signed extreme relative to a plug-in old center.

    Approximate the conditional expectation by a finite weighted prior grid.
    Interpolate with a fixed step in the observed absolute extreme.
    """
    if not (0<p<1 and s>0 and n>1 and level in (1,2)):
        raise ValueError("invalid archive or grid resolution")
    sd = sqrt(s)
    step = min(.02,sd/6)/level
    d = np.linspace(-14,14,2*ceil(14/step)+1)
    inc = min(.01,sd/24)/level
    a = abs(x)
    grid = np.arange(ceil(a.max()/inc)+2)*inc
    result = np.zeros_like(grid)
    for j in range(1,len(grid),128):
        t = grid[j:j+128,None]/sd
        b = d/sd
        # P(|Y|>x), avoiding subtraction from a CDF rounded to one.
        tail = (1-p)*2*ndtr(-t)+p*(ndtr(b-t)+ndtr(-t-b))
        logpdf = np.logaddexp(np.log1p(-p)-.5*t*t,log(p)-.5*(t-b)**2)
        loglike = logpdf+(n-1)*np.log1p(-tail)-.25*d*d
        wt = np.exp(loglike-loglike.max(axis=1,keepdims=True))
        wt[:,[0,-1]] *= .5
        result[j:j+128] = wt @ d/wt.sum(axis=1)
    if not np.isfinite(result).all():
        raise ArithmeticError("invalid posterior on change grid")
    return np.sign(x)*np.interp(a,grid,result)


def loss_pack(data,m,beta,p,s):
    truth,center,x,fresh = data
    scale = sqrt(2*s*log(m))
    shifted = np.sign(x)*(abs(x)-sqrt(1-beta)*scale)
    estimate = np.where(abs(x)>scale,shifted,0.)
    n = m-ceil(sqrt(m))
    bayes = likelihood(x,n,p,s)
    e = (center+estimate-truth)**2
    b = (center+bayes-truth)**2
    return {"extreme":e,"plug":b,"paired":b-e,"pilot":(center-truth)**2,
            "no_fresh":fresh==0,"gate":estimate!=0,"amplitude":abs(x)},bayes


def run(item):
    i,(bit,beta,(regime,u)),direct = item
    m,p = 2**bit,2.**(-bit*beta)
    s = u if regime=="fixed" else u/log(m)
    seed = 64300000+i if direct else 64100000+i
    rng = np.random.default_rng(seed)
    if direct:
        batch = 128 if m==4096 else 512
        pack = [individual(rng,batch,m,p,s) for _ in range(32768//batch)]
        data = [np.concatenate(cols) for cols in zip(*pack,strict=True)]
    else:
        data = sample(rng,N,m,p,s)
    losses,post = loss_pack(data,m,beta,p,s)
    z = dict(m=m,beta=beta,p=p,regime=regime,u=u,s=s,
             n=len(post),seed=seed,mp=m*p,
             no_fresh_theory=np.exp((m-ceil(sqrt(m)))*np.log1p(-p)),
             linear=2*(1-p)**2+(s+2*p*(1-p))/m,
             limit=2. if regime=="fixed" else limit(beta,u))
    for key,val in losses.items():
        z[key] = val.mean()
        z[key+"_se"] = val.std(ddof=1)/sqrt(len(val))
    check = ((bit in (8,24,40)) and (u in (.01,.25,8.))) and not direct
    z["grid_checked"] = int(check)
    if check:
        fine = likelihood(data[2],m-ceil(sqrt(m)),p,s,level=2)
        z["grid_max"] = np.max(abs(fine-post))
        z["grid_rms"] = np.sqrt(np.mean((fine-post)**2))
        z["grid_risk_change"] = np.mean((data[1]+fine-data[0])**2)-z["plug"]
    else:
        z["grid_max"],z["grid_rms"],z["grid_risk_change"] = "","",""
    return z


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [(i,y,False) for i,y in enumerate(CASES)]
        table(OUT/"extremes.csv",pool.map(run,rows))
        direct = [y for y in CASES if y[0] in (8,12) and y[1]==.75 and y[2][0]=="fixed"]
        table(OUT/"extreme_direct.csv",pool.map(run,[(i,y,True) for i,y in enumerate(direct)]))
