"""Tiny delayed populations. Enumerate assignment subsets and absorbing times.

Independent of the native count sampler and of the diffusion calculation.
"""
from __future__ import annotations

from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb

import numpy as np

from genesis.finite import integer
from genesis.randomness import stream
from .audience_reference import seats
from .common import table
from .saddle import simulate
from .saddle_plan import OUT,design,scenarios


@lru_cache(maxsize=4096)
def ways(K,open,count):
    return tuple(seats(K,open,count,1.))


def path_probs(rule,eta,K,h,now,old):
    """Law of overlap, viable tickets, first coverage, retries, extra coverage."""
    z = defaultdict(float)
    law = rule.delivered()[0]
    full = h*law[0]+(1.-h)*law[-1]
    for subset in combinations(range(K),old):
        n = sum(j<now for j in subset)
        p = np.ones(1)/comb(K,old)
        for i in range(now):
            p = np.convolve(p,full if i<n else law[-1])
        for v,x in enumerate(p):
            for f,y in ways(K,K,v):
                if not y:
                    continue
                for r in range(v-f+1):
                    q = comb(v-f,r)*eta**r*(1.-eta)**(v-f-r)
                    if q:
                        for e,m in ways(K,K-f,r):
                            if m:
                                z[n,v,f,r,e] += x*y*q*m
    return dict(z)


def times(rule,service,K,h,now,old,cut,discount=.1):
    """Mean, variance and transform at a fixed discount from the transient matrix."""
    integer(K,"tiny capacity",2,6)
    states = [(x,y) for x in range(cut+1,K+1) for y in range(K+1)]
    index = {key:i for i,key in enumerate(states)}
    Q = np.zeros((len(states),len(states)))
    for key,i in index.items():
        law = path_probs(rule,service.retry,K,h,*key)
        if abs(sum(law.values())-1.)>1.e-12:
            raise ArithmeticError("missing outcomes")
        for (_,_,f,_,e),p in law.items():
            if f+e>cut:
                Q[i,index[f+e,key[0]]] += p
    I = np.eye(len(Q))
    m = np.linalg.solve(I-Q,np.ones(len(Q)))
    v = np.linalg.solve(I-Q,2*m-1)-m*m
    u = np.linalg.solve(np.exp(discount)*I-Q,1-Q.sum(1))
    j = index[now,old]
    return m[j],v[j],u[j]


def compare(case,rule,service,K=5,h=.91,now=4,old=3,cut=1,n=65536):
    rng = stream(43776522881,"saddle-exact",case)
    B = rule.reset*rule.success*(rule.same-rule.base)*h
    p = path_probs(rule,service.retry,K,h,now,old)
    raw,control,first = simulate(rng,rule,service,B,K,now,old,cut,n,h=h)
    trials = Counter(map(tuple,first))
    if set(trials)-set(p):
        raise ArithmeticError("unknown transition")
    tv = sum(abs(y-trials[k]/n) for k,y in p.items())/2.
    def row(entry,key,target,z):
        se = z.std(ddof=1)/np.sqrt(len(z))
        return dict(case=case,K=K,now=now,old=old,h=h,n=n,cut=entry,measure=key,target=target,
                    estimate=z.mean(),mcse=se,z=(z.mean()-target)/se,first_tv=tv)
    for i,j in enumerate((cut,0)):
        m,v,u = times(rule,service,K,h,now,old,j)
        x = raw[:,i]
        yield row(j,"time",m,x)
        yield row(j,"variance",v,(x-m)**2)
        yield row(j,"laplace",u,np.exp(-.1*x))
        if not i:
            yield row(j,"control",0.,control)
            yield row(j,"adjusted",m,x-control)


def main():
    cfg,_ = design()
    table(OUT/"tiny.csv",[r for settings in scenarios(cfg) for r in compare(*settings)])


if __name__=="__main__":
    main()
