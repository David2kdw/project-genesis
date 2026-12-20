"""I4f. Independent repeated surveys with the same first-hit curve but changing returns."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np

from genesis.horizons import first_hits,plan,second_hits
from genesis.randomness import stream
from genesis.visit_risk import best_cap,best_equal,credit_risk,first_risk
from .common import table
from .visit_grid import envelope,OUT

SEED = 90213117
P = .4
REPEATS = 4096
BATCH = 64
CONDITIONS = ("uniform","periodic","rare001","rare01","once","slower","bright","faint")
METHODS = ("equal","nested","return","other")
COLUMNS = ("raw","projected","visits","fields","positives")
BUDGETS = (128,2048,32768)


@dataclass
class Survey:
    name: str
    budget: int
    method: str

    def __post_init__(self):
        if self.name not in CONDITIONS or self.method not in METHODS:
            raise ValueError("unknown survey")
        b = self.budget
        k = self.name
        family = "geometric20" if k in ("bright","faint") else "critical"
        target = "slow" if k=="slower" else family
        self.a = a = plan(envelope(family,b))
        self.silence = h = envelope(target,b) if k!="faint" else .95**np.arange(b+1)
        self.transient = r = {"rare001":.001,"rare01":.01,"once":1.}.get(k,0.)
        self.nested = self.method in ("equal","nested")
        if self.nested:
            if self.method=="equal":
                n,m,_ = best_equal(a.upper)
                self.counts = np.full(m,n)
            else:
                self.counts = a.counts
            self.n = int(self.counts[0])
            self.cap = len(self.counts)
            self.maxima = np.repeat(np.arange(self.cap,0,-1),
                                    np.diff(np.r_[0,self.counts[::-1]]))
            self.risk = first_risk(self.counts,P,h)
            self.cdf = P*(1.-h[1:self.cap+1])
        else:
            self.cap = m = a.cap if self.method=="return" else best_cap(a)[0]
            self.n = b if m==1 else b//2
            d = -np.diff(h[:m+1])
            q = np.minimum.accumulate((1-r)*d+r*d[0])
            self.risk = credit_risk(self.n,P,q)
            self.cdf = 1.-P*q

    def key(self):
        return f"{self.name}_{self.budget}_{self.method}"

    def records(self,x):
        """First times censored after maximum depth, or capped credits per field."""
        if self.nested:
            ok = x<=self.maxima
            # Include a zero weight for T=J+1.
            w = np.r_[0.,1./self.counts,0.]
            raw = (w[x]*ok).sum(axis=1)
            visits = np.minimum(x,self.maxima).sum(axis=1)
            fields = np.full(len(x),self.n)
            first = ok.sum(axis=1)
        else:
            c = np.cumsum(x,axis=1)
            raw = c[:,-1]/self.n
            enough = c[:,-1]>=self.n
            i = np.where(enough,(c>=self.n).argmax(axis=1),self.n-1)
            fields = i+1
            # Each earlier credit at the cap saves the last probe. At
            # the ceiling the final credit is known before its probe.
            earlier = np.arange(self.n)<i[:,None]
            saturated = ((x==self.cap)&earlier).sum(axis=1)
            visits = fields+np.where(enough,self.n-1-saturated,
                                     c[:,-1]-(x==self.cap).sum(axis=1))
            first = ((x>0)&(np.arange(self.n)<=i[:,None])).sum(axis=1)
        if np.any(visits>self.budget) or np.any(fields>visits) or np.any(visits>2*self.n
                if not self.nested else visits>self.counts.sum()):
            raise ArithmeticError("visit accounting")
        return np.column_stack((raw,raw.clip(0.,1.),visits,fields,first))

    def sim(self,rng,n):
        u = rng.random((n,self.n))
        x = np.searchsorted(self.cdf,u,"right")+int(self.nested)
        return self.records(x)

    def direct(self,rng,n):
        """Simulate actual symbols, without the first-hit or return CDF."""
        a = self
        ans = []
        for _ in range(n):
            active = rng.random(a.n)<P
            once = rng.random(a.n)<a.transient
            seen = np.zeros(a.n,bool)
            if a.name=="periodic":
                length = np.floor(2./np.maximum(rng.random(a.n),1.e-18)-1.).astype(np.int64)
                phase = rng.integers(1,length+1)
            elif a.name in ("bright","faint"):
                u = np.full(a.n,.2 if a.name=="bright" else .05)
            elif a.name=="slower":
                u = -np.expm1(-rng.gamma(.5,1.,size=a.n))
            else:
                u = rng.random(a.n)

            def bit(i,j):
                if not active[i] or (once[i] and seen[i]):
                    return False
                hit = ((j-phase[i])%length[i]==0 if a.name=="periodic" else rng.random()<u[i])
                if hit:
                    seen[i] = True
                return hit

            row = (first_hits(a.counts,bit) if a.nested else second_hits(a.budget,a.cap,bit))
            ans.append((row.estimate,row.visits,row.fields,row.positives))
        return np.array(ans)


def run(job):
    a = Survey(*job)
    rng = stream(SEED,"visits",a.key())
    y = np.concatenate([a.sim(rng,BATCH) for _ in range(REPEATS//BATCH)])
    direct = a.direct(stream(SEED,"direct",a.key()),REPEATS) if a.budget==128 else None
    return a,y,direct


def describe(a,v,direct):
    raw,estimate,visits,fields,first = v.T
    r = a.risk
    q = dict(name=a.name,budget=a.budget,method=a.method,reps=len(v),fraction=P,
             planned=a.n,maximum=a.cap,transient=a.transient,expected=r.mean,
             raw_mse=r.mse,raw_bias=r.mean-P)
    measures = dict(raw=raw,loss=(raw-P)**2,estimated=estimate,squared=(estimate-P)**2,
                    bias=estimate-P,visits=visits,fields=fields,positive=first,ceiling=raw>=1.)
    for k,x in measures.items():
        q[k] = x.mean()
        q[k+"_se"] = x.std(ddof=1)/np.sqrt(len(x))
    q["max_paid"] = visits.max()
    checks = []
    if direct is not None:
        for k,x,y in zip(COLUMNS[1:],v.T[1:],direct.T,strict=True):
            err = np.sqrt(x.var(ddof=1)/len(x)+y.var(ddof=1)/len(y))
            checks.append(dict(name=a.name,method=a.method,measure=k,reps=len(x),
                               direct=y.mean(),batched=x.mean(),difference=x.mean()-y.mean(),
                               mcse=err,z=(x.mean()-y.mean())/err if err else None))
    return q,checks


def main(workers):
    records,checks,arrays = [],[],dict(columns=COLUMNS)
    choices = [(k,b,l) for b in BUDGETS for k in CONDITIONS for l in METHODS]
    with ProcessPoolExecutor(workers) as pp:
        for a,v,y in pp.map(run,choices):
            arrays[a.key()] = v
            rec,ck = describe(a,v,y)
            records.append(rec)
            if y is not None:
                arrays[a.key()+"_direct"] = y
            checks.extend(ck)
            print(a.key(),round(rec["squared"],6),flush=True)
    table(OUT/"performance.csv",records)
    table(OUT/"direct.csv",checks)
    np.savez_compressed(OUT/"surveys.npz",**arrays)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    main(parser.parse_args().workers)
