"""Independent immigration and branching check of the G timing transform."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import ceil, log, sqrt

import numpy as np

from genesis.assembly import Scheme
from genesis.passage import Window, calendar, moments
from genesis.randomness import stream
from .common import table


CASES = {
    "default":Scheme(),
    "mixed":Scheme(writer=.32,reader=.34,keep=.31,simultaneous=0,linked=.06),
    "four":Scheme(d=4,local=.99,writer=.40,reader=.28,reader_law=(.5,.25,.125,.125))
}
N = 65536
TARGET = 2**34
M = 2048
DISTANCE = .002
FAMILY = .01


def sample(rule,n,rng):
    rho,_,h = rule.perron()
    age = int(ceil(log(TARGET)/log(rho)))
    incoming = rule.arrival_means(age).sum(axis=1)/rule.d
    u = np.zeros(n,dtype=np.int64)
    v = np.zeros(n,dtype=np.int64)
    law = rule.tickets(True)
    z = np.zeros(2)
    for a,b in incoming:
        # Two-ticket children have correlated classes.
        total = np.zeros(n,dtype=np.int64)
        kept = np.zeros(n,dtype=np.int64)
        for parent,p in zip((u,v),law):
            one_or_two = rng.binomial(parent,1.-p[0])
            double = rng.binomial(one_or_two,p[2]/(1.-p[0]))
            total += one_or_two+double
            kept += rng.binomial(one_or_two,rule.local)
        u = total-kept+rng.poisson(a,n)
        v = kept+rng.poisson(b,n)
        if np.any(u<0) or np.any(v<0) or (u+v).max()>2**55:
            raise ArithmeticError("excessive simulated count")
        z = z@rule.growth()+[a,b]
    second,_,_ = moments(rule)
    late = rule.means().sum(axis=0)/rule.d
    # Variance within families already born. Bound future immigration using
    # *all* arrivals at one more step, then discount to time zero.
    m2 = (z@(second-h**2)+(late@second+(late@h)**2)/rho**2)/rho**(2*age)
    return age,(u*h[0]+v*h[1])/rho**age,m2


def compare(name):
    p = CASES[name]
    rho = p.perron()[0]
    end = ceil(log(M*1.e5)/log(rho))
    ref = calendar({name:p},M,end,window=Window(width=.004,n=32768))[name]
    age,z,mse = sample(p,N,stream(830480554,"branch projection",name))
    _,mean,second = moments(p)
    raw = z**2
    z.sort()
    x = M/rho**np.arange(end+1)
    empirical = 1-np.searchsorted(z,x)/N
    dlo = 1-np.searchsorted(z,x+DISTANCE)/N
    dhi = 1-np.searchsorted(z,x-DISTANCE)/N
    dkw = sqrt(log(2*len(CASES)/FAMILY)/(2*N))
    cheb = mse/DISTANCE**2
    gap = np.maximum(dlo-ref.upper,ref.lower-dhi)
    direct = np.maximum(empirical-ref.upper,ref.lower-empirical)
    out = dict(case=name,n=N,age=age,rho=rho,target_mean=mean,mean=z.mean(),
               se=z.std(ddof=1)/sqrt(N),target_second=second,second=raw.mean(),
               se_second=raw.std(ddof=1)/sqrt(N),max_width=(ref.upper-ref.lower).max(),
               tail=ref.window.tail,alias=ref.window.alias,initial=ref.initial.max(),
               largest_naive=direct.max(),round_naive=direct.argmax(),distance=DISTANCE,
               largest=gap.max(),worst=gap.argmax(),dkw=dkw,chebyshev=cheb,
               above_limit=int(gap.max()>dkw+cheb))
    series = [dict(case=name,time=j,threshold=x[j],lo=ref.lower[j],hi=ref.upper[j],
                   empirical=empirical[j],lo_shift=dlo[j],hi_shift=dhi[j])
              for j in range(len(x))]
    print(name,age,direct.max(),gap.max(),dkw+cheb,flush=True)
    return out,series


def run(workers):
    with ProcessPoolExecutor(workers) as pool:
        values = list(pool.map(compare,CASES))
    table("results/assembly/passage_check.csv",[v[0] for v in values])
    table("results/assembly/passage_series.csv",[row for _,data in values for row in data])


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
