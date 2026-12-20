"""C3e. Independent endpoint solver, limiting factors, growing fan and clique."""
from __future__ import annotations

import csv
import itertools
from math import exp, log, sqrt

import numpy as np

from genesis.fronts import Front, Lane, fan
from .common import table
from .network_paths import BUSY, OUT, RATES, SHAPES, physical

SAMPLES = 16384


def expected(front,busy):
    if busy=="uniform":
        late = np.clip((front.critical_busy()-8.5)/2,0.,1.)
        return float(1.-np.prod(1-late)),None
    slack = front.slack(busy)
    if max(slack)>1e-8:
        return 1.,None
    if max(slack)<-1e-8:
        return 0.,None
    factors = front.critical_factors(busy)
    pmf = [1.]
    for p in factors:
        pmf = np.convolve(pmf,[1-p,p])
    return float(1-pmf[0]),pmf


def fixed():
    with (OUT/"events.csv").open(newline="") as f:
        full = {(r["shape"],float(r["busy"]),float(r["rate"])):r
                for r in csv.DictReader(f)}
    rows,senders = [],[]
    for shape in SHAPES:
        for equal in (False,True):
            if equal and shape not in ("star","path"):
                continue
            f = Front.from_navigation(physical(shape),0.,5.,equal_edges=equal)
            lengths = (9.,) if equal else (*BUSY,"uniform")
            for busy,rate in itertools.product(lengths,RATES):
                seed = 10900000+len(rows)
                rng = np.random.default_rng(seed)
                limit,pmf = expected(f,busy)
                actual_busy = rng.uniform(8.5,10.5,(SAMPLES,f.n)) if busy=="uniform" else busy
                reached,late = f.sample(rate,actual_busy,SAMPLES,rng)
                multiple = late.sum(axis=1)
                repeat = float((multiple>0).mean())
                reference = None if equal else full.get((shape,busy,rate))
                z = ""
                if reference:
                    n = int(reference["worlds"])
                    observed = int(reference["repeated"])/n
                    pooled = (int(reference["repeated"])+int((multiple>0).sum()))/(n+SAMPLES)
                    if min(pooled,1-pooled)*min(n,SAMPLES)>=10:
                        z = (observed-repeat)/sqrt(pooled*(1-pooled)*(1/n+1/SAMPLES))
                pstar = ""
                if not equal and shape=="star" and busy in (9.,10.):
                    pstar = fan(3,rate,busy-9,14-busy)
                high_z = ((repeat-limit)/sqrt(limit*(1-limit)/SAMPLES)
                          if min(limit,1-limit)*SAMPLES>=10 else "")
                fields = dict(shape=shape,n=f.n,equal_edges=int(equal),busy=busy,
                              rate=rate,seed=seed,samples=SAMPLES)
                rows.append(dict(**fields,repeat_count=int((multiple>0).sum()),p=repeat,
                                 all_first=int(np.isfinite(reached).all(axis=1).sum()),
                                 limit=limit,high_rate_z=high_z,vs_engine_z=z,star=pstar))
                if pmf is not None and rate==RATES[-1]:
                    counts = np.bincount(multiple,minlength=f.n+1)
                    for j,(p,k) in enumerate(zip(pmf,counts)):
                        senders.append(dict(**fields,senders=j,observed=k,
                                            empirical=k/SAMPLES,limit=p))
    table(OUT/"finite.csv",rows)
    table(OUT/"senders.csv",senders)
    return rows


def growing():
    # Non-Euclidean abstract clique. Choose h=2, w=5, B=10, a=1, b=4.
    for k in (8,16,32,64,256,1024,100000,100000000):
        if k<=32:
            front = Front(k+1,[Lane(i,j,2.,5.,1./k)
                              for i in range(k+1) for j in range(k+1) if i!=j])
        for j,c in enumerate((-2.,-1.,0.,1.,2.)):
            rate = k*(log(k)+c)
            if rate<=0:
                continue
            star = fan(k,rate,1.,4.)
            approx = fan(k,rate,1.,4.,return_share=1./k)
            error = 1-(1-exp(-2*rate/k))**k if k<1e6 else -np.expm1(k*np.log1p(-exp(-2*rate/k)))
            seed = 10903000+10*k+j
            samples,reactivated,all_first = 0,0,0
            if k<=32:
                rng = np.random.default_rng(seed)
                for _ in range(8):
                    t,late = front.sample(rate,10.,1024,rng)
                    samples += len(t)
                    reactivated += int(late.any(axis=1).sum())
                    all_first += int(np.isfinite(t).all(axis=1).sum())
            yield dict(k=k,c=c,rate=rate,star=star,star_limit=-np.expm1(-exp(-c)),
                       clique_est=approx,clique_error=error,clique_limit=-np.expm1(-.5*exp(-c)),
                       seed=seed if samples else "",n=samples,
                       repeats=reactivated if samples else "",all_first=all_first if samples else "",
                       observed=reactivated/samples if samples else "")


def main():
    rows = fixed()
    for key in ("vs_engine_z","high_rate_z"):
        check = [r for r in rows if r[key]!="" and
                 (key=="vs_engine_z" or r["rate"]==RATES[-1])]
        print(key,len(check),max(check,key=lambda r:abs(r[key])),flush=True)
    table(OUT/"growing.csv",growing())


if __name__=="__main__":
    main()
