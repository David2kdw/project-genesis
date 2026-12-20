"""B4d: storage, decoding, and causal influence after complete replacement."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from math import comb
from pathlib import Path

import numpy as np

from genesis.cohorts import Cohorts
from genesis.policies import Change,Habitat

from .common import read,table
from .evolution import mean_se
from .forks import contrast

GAPS=(1,4,12,36)
ARMS=("retain","invert","delete")


def forecast(run,gap):
    """Conditional integration before the gap, for any current register."""
    h=run.habitat
    d=h.rule.depth
    r=1-2*h.rule.switch
    p=1/h.contexts
    keep,vote,alignment=np.zeros((3,run.worlds))
    for i in range(min(d,gap+1)):
        prob=comb(gap,i)*p**i*(1-p)**(gap-i)
        old=run.records[:,:,:d-i]
        sign=np.sign(old.sum(axis=2))
        keep+=prob*np.any(old!=0,axis=2).mean(axis=1)
        vote+=prob*(sign!=0).mean(axis=1)
        alignment+=prob*r**(i+1)*(sign*run.env).mean(axis=1)
    # Gains for one initial .75 reader population, against erasure.
    return dict(retained=keep,readable=vote,delta_p=.75*.5*alignment,
                delta_output=.75*.5*h.rule.spread*np.exp(-.75*h.record_cost)*alignment)


def returners(empty,arm,reliance):
    """Controlled injection, independent of the decimated population's traits."""
    if empty.counts.any():
        raise ValueError("interruption incomplete")
    run=empty.fork(f"new/{arm}/{reliance}",schedule=())
    index=run.policies.labels.index(("coin",reliance))
    run.counts[:,index]=16
    run.episode[:]=run.t+1
    if arm=="delete":
        run.records.fill(0)
        run.times.fill(0)
    if arm=="invert":
        run.records*=-1
    return run


def trial(job):
    h,seed=job
    base=Cohorts(h,seed,256,"prior")
    for _ in range(120):
        base.step(measure=False)
    eligible=base.counts.sum(axis=1)>0
    empty=base.fork("interruption",schedule=(Change(120,reset=True),))
    results={}
    for g in GAPS:
        values={("pred",name):x[eligible] for name,x in forecast(base,g).items()}
        while empty.t<120+g:
            empty.step(measure=False)
        for x in (0.,.75):
            for arm in ARMS:
                fresh=returners(empty,arm,x)
                a=fresh.step().values
                if x==0 or arm=="delete":
                    np.testing.assert_allclose(a["record_gain"],0.)
                if x==.75 and arm=="retain":
                    values["actual","retained"]=(a["retained"]>0)[eligible].astype(float)
                    values["actual","readable"]=a["valid"][eligible].astype(float)
                    values["actual","delta_p"]=a["expected_match"][eligible]-.5
                    values["actual","delta_output"]=a["record_gain"][eligible]
                    np.testing.assert_array_equal(a["prior_episode"],a["retained"])
                if x==.75 and arm=="invert":
                    np.testing.assert_allclose(a["record_gain"][eligible],
                                               -values["actual","delta_output"],atol=1.e-12)
                for t in range(2,61):
                    current=fresh.step(measure=False).values["next_n"]
                    if t in (12,60):
                        values[x,arm,t]=current[eligible]>0
        results[g]=values
    return results


def summarize(q,batches):
    first,late=[],[]
    for g in GAPS:
        values={key:np.concatenate([b[g][key] for b in batches]) for key in batches[0][g]}
        header=dict(q=q,gap=g,original=len(batches)*256,eligible=len(values["actual","retained"]))
        for name in ("retained","readable","delta_p","delta_output"):
            x=values["actual",name]
            predicted=values["pred",name]
            diff,se=mean_se(x-predicted)
            first.append(dict(**header,metric=name,predicted=predicted.mean(),observed=x.mean(),
                              difference=diff,paired_mcse=se,z=diff/se if se else None))
        for t in (12,60):
            for x in (0.,.75):
                main=x==.75 and g in (1,12) and t==60
                for name in ("retain","invert"):
                    outcome=contrast(values[x,name,t],values[x,"delete",t],main,12)
                    late.append(dict(**header,reliance=x,arm=name,time=t,**outcome))
    return first,late


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    args=p.parse_args()
    ref=Habitat.from_dict(read("configs/evolution.json")["habitat"])
    first=[]
    late=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,q in enumerate([.01,.12,.8]):
            h=replace(ref,rule=replace(ref.rule,switch=q))
            batches=list(pool.map(trial,[(h,1320000+i*1000+b) for b in range(16)]))
            r,s=summarize(q,batches)
            first.extend(r)
            late.extend(s)
            print("Completed",q,flush=True)
    if sum(r["primary"] for r in late)!=12:
        raise ArithmeticError("wrong family size")
    dest=Path("results/legacy")
    table(dest/"arrival.csv",first)
    table(dest/"survival.csv",late)


if __name__=="__main__":
    main()
