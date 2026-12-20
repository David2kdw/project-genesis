"""C3f. Conditional endpoint integration and targeted cube replication."""
from __future__ import annotations

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from math import comb, exp, expm1, log1p, sqrt

import numpy as np
from scipy.integrate import quad

from genesis.fronts import Front
from .common import table
from .network_paths import OUT, SHAPES, full_events, physical

RATES = (16,32,64,128,256,512)
OFFSETS = (-8,-4,-2,-1,0,1,2,4,8)
SIZE = 131072


def slope(r,t,m):
    """Half the expectation of the max of m differences Exp(r)-Exp(t)."""
    p = t/(t+r)
    right = sum((-1)**(j+1)*comb(m,j)*p**j/(r*j) for j in range(1,m+1))
    return (right-(1-p)**m/(m*t))/2


def root_probability(rate,share,busy):
    """Average over the first outbound order statistic and Poisson returns."""
    r,t = rate/3,rate*share
    a = busy-9
    lo,hi = max(0,a),min(5,a+5)
    # Integrate r*exp(-r*x)*(1-exp(-t*clip(x-a,0,5))) over x in [0,5].
    if hi<=lo:
        raise ValueError("only used for busy times within 5 of critical")
    value = exp(-r*lo)*(-expm1(-r*(hi-lo)))
    value -= r/(r+t)*exp(-r*lo-t*(lo-a))*(-expm1(-(r+t)*(hi-lo)))
    value += exp(-r*hi)*(-expm1(-r*(5-hi)))*(-expm1(-t*5))
    return -expm1(3*log1p(-value)) if value<1 else 1.


def root_average(rate,share):
    return quad(lambda t:root_probability(rate,share,t)/2,
                8.5,10.5,points=[9.],epsabs=1.e-13,epsrel=1.e-13)[0]


def critical_root(share,offset):
    r,t = 1./3,share
    q = t/(t+r)*exp(-r*offset) if offset>=0 else 1-r/(r+t)*exp(t*offset)
    return 1-(1-q)**3


def random_thresholds(front,x,y,rate):
    # x,y have rates p_e rather than beta*p_e
    first = x/rate
    live = first<front.width
    last = np.maximum(first,front.width-y/rate)
    times = front.distances(np.where(live,front.delay+first,np.inf))
    high = np.full_like(times,-np.inf)
    for j,e in enumerate(front.edges):
        fresh = live[:,j] & np.isfinite(times[:,e.source])
        delta = (times[fresh,e.source]+e.delay+last[fresh,j]-times[fresh,e.target])
        high[fresh,e.target] = np.maximum(high[fresh,e.target],delta)
    return high


def conditional(shape):
    f = Front.from_navigation(physical(shape),0.,5.)
    direct = shape in ("star","tetra")
    share = 1. if shape=="star" else 1./3
    hi = f.critical_busy()
    limit = float(1.-np.prod(np.clip((10.5-hi)/2,0.,1.)))
    seed = 12000100+SHAPES.index(shape)
    rng = np.random.default_rng(seed)
    p = np.empty((len(RATES),SIZE))
    late = np.empty((len(OFFSETS),SIZE),bool)
    for i in range(0,SIZE,4096):
        x,y = rng.exponential(size=(2,4096,len(f.edges)))/f.weight
        for j,rate in enumerate(RATES):
            t = random_thresholds(f,x,y,rate)
            p[j,i:i+4096] = 1.-np.prod(np.clip((10.5-t)/2,0.,1.),axis=1)
            if rate==128:
                best = (np.max(t,axis=1)-9.)*rate
                for l,offset in enumerate(OFFSETS):
                    late[l,i:i+4096] = best>=offset
    base = dict(shape=shape,seed=seed,samples=SIZE)
    smooth,hard = [],[]
    for j,rate in enumerate(RATES):
        raw = p[j]
        expected = root_average(rate,share) if direct else ""
        envelope = (0. if shape=="star" else
                    min(1.,3*exp(-1.5*rate/3))) if direct else ""
        c = slope(1./3,share,3) if direct else (0. if shape=="path" else "")
        scale = (raw-limit)*rate
        smooth.append(dict(**base,rate=rate,limit=limit,p=raw.mean(),
                           se=raw.std(ddof=1)/sqrt(SIZE),coefficient=scale.mean(),
                           coefficient_se=scale.std(ddof=1)/sqrt(SIZE),asymptotic=c,
                           approximation=expected,error_envelope=envelope))
    for j,offset in enumerate(OFFSETS):
        raw = late[j]
        expected = critical_root(share,offset) if direct else ""
        hard.append(dict(**base,rate=128,v=offset,busy=9.+offset/128,
                         count=raw.sum(),p=raw.mean(),se=raw.std(ddof=1)/sqrt(SIZE),
                         critical_limit=expected))
    return smooth,hard


def cube(pool):
    jobs = [("cube",10.,4.,12300000+i*1024) for i in range(16)]
    rows = list(pool.map(full_events,jobs))
    h,n = sum(r["repeated"] for r in rows),sum(r["worlds"] for r in rows)
    front = Front.from_navigation(physical("cube"),0.,5.)
    m = 262144
    rng = np.random.default_rng(12500000)
    hits = 0
    for _ in range(m//4096):
        _,ready = front.sample(4.,10.,4096,rng)
        hits += int(ready.any(axis=1).sum())
    pooled = (h+hits)/(n+m)
    se = sqrt(pooled*(1-pooled)*(1/n+1/m))
    return dict(full_seed=12300000,n=n,full_count=h,full=h/n,compressed_seed=12500000,
                m=m,short_count=hits,short=hits/m,se=se,z=(h/n-hits/m)/se)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(conditional,SHAPES))
        smooth = [r for x,_ in results for r in x]
        hard = [r for _,x in results for r in x]
        with (OUT/"finite.csv").open(newline="") as f:
            old = {r["shape"]:r for r in csv.DictReader(f)
                   if r["busy"]=="uniform" and float(r["rate"])==128}
        for r in smooth:
            previous = old[r["shape"]]
            r["original_z"] = ""
            if r["rate"]==128:
                se = sqrt(r["se"]**2+r["p"]*(1-r["p"])/int(previous["samples"]))
                r["original_z"] = (float(previous["p"])-r["p"])/se
                print(r,flush=True)
        table(OUT/"smooth.csv",smooth)
        table(OUT/"window.csv",hard)
        row = cube(pool)
        print(row)
        table(OUT/"replication.csv",[row])


if __name__=="__main__":
    main()
