"""Independent checks of the generative renewal code against both size limits."""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from genesis.cohorts import Cohorts
from genesis.finite import CountChain
from genesis.policies import Habitat
from genesis.records import Register,Rule

from .common import stats,table


def check_exact():
    rows=[]
    w=32768
    for q,k in [(.12,32),(.01,128)]:
        rule=Rule(switch=q)
        best,fixed,grid=Register(rule).optima()
        chain=CountChain(rule,k)
        cases=[("growth",k//2,best.reliance),("resident",k//2,fixed[0].reliance)]
        if q==.12:
            cases.extend([("pure",16,0.),("grid",16,.225),("all",16,1.),("founder",1,best.reliance)])
        for case,initial,x in cases:
            seed=718790+len(rows)
            habitat=Habitat.fixed(rule,x,k,initial)
            events=Cohorts(habitat,seed,w)
            horizons=[100,1000] if q==.01 else [100]
            expected=chain.survival(x,[initial],horizons)[0][0]
            for i,horizon in enumerate(horizons):
                while events.t<horizon:
                    events.step(measure=False)
                n=int(np.count_nonzero(events.counts[:,0]))
                p=expected[i]
                test=binomtest(n,w,p)
                lo,hi=test.proportion_ci(method="exact")
                rows.append(dict(seed=seed,policy=case,switch=q,capacity=k,initial=initial,
                                 x=x,worlds=w,time=horizon,active=n,predicted=p,observed=n/w,
                                 lower=lo,upper=hi,unadjusted_p=test.pvalue))
    table(Path("results/finite/simulation.csv"),rows)


def check_large():
    rows=[]
    x=.6
    k,w,burn,steps=200000,2048,150,600
    for cfg in [Rule(),Rule(write="external"),Rule(depth=3)]:
        target=Register(cfg).profile(x)
        seed=808137+len(rows)
        model=Cohorts(Habitat.fixed(cfg,x,k,k//2),seed,w)
        sums=np.zeros((2,w))
        visits=np.zeros(w,dtype=int)
        for i in range(steps+burn):
            frame=model.step().values
            if i>=burn:
                valid=(frame["n"]>0)&frame["valid"]
                visits+=valid
                sums[0,valid]+=frame["match_if_read"][valid]
                sums[1,valid]+=np.log(frame["expected_output"][valid])
        live=model.counts[:,0]>0
        for metric,s in zip(("accuracy","growth"),sums):
            estimate=stats(s[visits>0]/visits[visits>0])
            reference=getattr(target,metric)
            rows.append(dict(seed=seed,metric=metric,capacity=k,write=cfg.write,depth=cfg.depth,
                              x=x,worlds=w,steps=steps,burn=burn,active=live.sum(),
                              worlds_measured=np.count_nonzero(visits),target=reference,
                              **estimate,z=(estimate["mean"]-reference)/estimate["mcse"]))
    table(Path("results/finite/large.csv"),rows)


if __name__=="__main__":
    check_exact()
    check_large()
