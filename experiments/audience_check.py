"""H2 validation samples, independent of the forecast holdouts."""
from collections import Counter
from math import sqrt

import numpy as np

from genesis.panels import ticket_parts,seated_parts
from genesis.randomness import stream
from .audience import simulate
from .audience_reference import explicit,tiny
from .audience_plan import cases,OUT
from .common import table

SEED = 98367231


def rules():
    for c in cases()[1]:
        if c.K==256 and not c.offset:
            yield c.model
            if c.direction>0.:
                yield c.model.as_neutral()


def stats(a,b):
    x,y = (np.asarray(z,dtype=float) for z in (a,b))
    e = x.mean()-y.mean()
    se = sqrt(x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y))
    return dict(fast=x.mean(),reference=y.mean(),error=e,mcse=se,z=e/se if se else None)


def direct(replication=False):
    seed = 60471129 if replication else SEED
    n,K,T = (65536 if replication else 4096),32,6
    init = {2:([17,4],[3,19]),3:([9,4,7],[7,14,4]),4:([2,6,5,3],[8,5,2,4])}
    keys = ("within","across","viable","first","retries","second","winners","contrast",
            "first_label","pair","dead")
    for i,m in enumerate(rules()):
        if m.delta==0. or (replication and (m.k!=4 or m.delta!=-.8)):
            continue
        x,w = init[m.k]
        rng = stream(seed,"reference",str(i))
        d,z = simulate(stream(seed,"fast",str(i)),m,K,n,[1,T],current=x,previous=w)
        ref = np.empty((n,2,len(keys)))
        for j in range(n):
            q = explicit(rng,m,K,x,w,T)
            for h,a in enumerate((q[0],q[-1])):
                y = a["counts"]
                a["contrast"] = ((y-y.mean())**2).sum()/K
                a["first_label"] = y[0]
                a["pair"] = y[0]*y[-1]
                a["dead"] = int(y.sum()==0)
                ref[j,h] = [a[k] for k in keys]
        d["first_label"] = z[:,:,0]
        d["pair"] = z[:,:,0]*z[:,:,-1]
        d["dead"] = d["winners"]==0
        for h,t in enumerate((1,T)):
            for l,key in enumerate(keys):
                yield dict(k=m.k,delta=m.delta,K=K,replicates=n,T=t,key=key,
                           **stats(d[key][:,h],ref[:,h,l]))


def exact_small():
    K,n = 5,200000
    for j,m in enumerate(rules()):
        x = {2:[2,1],3:[1,2,0],4:[1,0,1,1]}[m.k]
        w = {2:[1,3],3:[1,1,2],4:[0,2,1,1]}[m.k]
        law = tiny(m,K,x,w)
        a,z = simulate(stream(SEED,"tiny",str(j)),m,K,n,[1],current=x,previous=w)
        counts = Counter(zip(a["viable"][:,0],a["first"][:,0],*z[:,0].T))
        if set(counts)-law.keys():
            raise ArithmeticError("observed an impossible event")
        tv = sum(abs(counts.get(o,0)/n-p) for o,p in law.items())/2
        bound = sum(sqrt(p*(1.-p)/n) for p in law.values())/2
        yield dict(k=m.k,delta=m.delta,K=K,replicates=n,events=sum(p>0 for p in law.values()),
                   tv=tv,mean_tv_upper=bound,normalization_error=abs(1.-sum(law.values())))


def covariance(replication=False):
    seed = 60471129 if replication else SEED
    n,K = (524288 if replication else 98304),1<<18
    for j,m in enumerate(rules()):
        if replication and (m.k,m.delta) not in ((2,1.),(2,-1.),(3,0.)):
            continue
        cfg = m.constants()
        u = m.initial(K).sum()/K
        a,z = simulate(stream(seed,"covariance",str(j)),m,K,n,[1])
        cent = m.centre(u,u,K)
        xi = (a["viable"][:,0]-cent[0])/sqrt(K)
        y = (a["winners"][:,0]-cent[2])/sqrt(K)
        q = y-cfg["s"]*xi
        e = (z[:,0,0]-z[:,0,1])/sqrt(2.*K)
        for key,arr,value in (("V",xi**2,cfg["V"]),("W",q**2,cfg["W"]),("U",y**2,cfg["U"]),
                              ("D",a["contrast"][:,0]/(m.k-1),cfg["D"]),
                              ("E_xi_zeta",xi*q,0.),("E_xi_e",xi*e,0.),("E_zeta_e",q*e,0.)):
            yield dict(k=m.k,delta=m.delta,K=K,replicates=n,key=key,
                       **stats(arr,[value,value]))


def centre():
    for m in rules():
        if m.delta!=0.:
            continue
        for K in (24,96,384):
            a = m.initial(K).sum()
            q = seated_parts(ticket_parts(m,K,int(a)),K,m.service.retry)[0]
            true = np.arange(len(q))@q
            _,base,pred = m.centre(a/K,a/K,K)
            yield dict(k=m.k,K=K,A=a,true=true,raw=base,adjusted=pred,raw_error=base-true,
                       error=pred-true,bias_limit=m.constants()["bias"])


if __name__=="__main__":
    table(OUT/"tiny.csv",exact_small())
    table(OUT/"centre.csv",centre())
    table(OUT/"covariance.csv",covariance())
    table(OUT/"direct.csv",direct())
    table(OUT/"covariance_again.csv",covariance(True))
    table(OUT/"direct_again.csv",direct(True))
