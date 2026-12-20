"""B4b paired post-establishment trial and fresh timing replication."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.stats import beta,norm

from genesis.cohorts import Cohorts
from genesis.policies import Change,Habitat

from .common import read,table
from .evolution import mean_se

BRANCH=120
TIMES=(1,12,60,120,240)


def treatments():
    return {
        "normal":(),
        "half":(Change(120,240,access=.5),),
        "disabled":(Change(120,240,read="off"),),
        "erase":(Change(120,wipe=True),),
        "latest":(Change(120,240,read="latest"),),
        "other":(Change(120,240,read="other"),),
        "reverse":(Change(120,reverse=True),),
        "reverse_erase":(Change(120,reverse=True,wipe=True),),
        "reverse_pause":(Change(120,reverse=True),Change(120,12,read="off")),
        "pulse12":(Change(120,12,switch=.8),),
        "pulse60":(Change(120,60,switch=.8),),
        "pulse60_half":(Change(120,60,switch=.8,access=.5),),
        "pulse60_pause":(Change(120,60,switch=.8,read="off"),),
    }


def design():
    cfg=read("configs/evolution.json")
    h=Habitat.from_dict(cfg["habitat"])
    for i,k in enumerate([128,512]):
        for j,q in enumerate([.01,.12]):
            population=replace(h,capacity=k,rule=replace(h.rule,switch=q))
            first=932000+i*1000+j*100
            yield population,range(first,first+(16 if k==128 else 8))


def initial(h,seed):
    history=Cohorts(h,seed,256,"prefork")
    past={}
    for t in range(1,BRANCH+1):
        n=history.step(measure=False).values["next_n"]
        if t in (60,120):
            past[t]=n>0
    return history,past


def trial(pair):
    h,seed=pair
    history,past=initial(h,seed)
    values={}
    final=None
    for name,schedule in treatments().items():
        arm=history.fork("fork/"+name,schedule=schedule)
        occupancy=np.zeros(arm.worlds)
        for t in range(1,241):
            n=arm.step(measure=False).values["next_n"]
            occupancy+=n/h.capacity
            if t in TIMES:
                values[name,t,"survival"]=n>0
                values[name,t,"occupancy"]=occupancy/t
        if name=="normal":
            final=arm.env.copy()
        if name in ("half","disabled","erase","latest","other") and not np.array_equal(final,arm.env):
            raise ArithmeticError("treatment changed exogenous orientation")
    blind=Cohorts(replace(h,read="off"),seed,256,"born_blind")
    for t in range(1,361):
        n=blind.step(measure=False).values["next_n"]
        if t in (60,120,180,360):
            values["born_blind",t,"survival"]=n>0
            values["access",t,"survival"]=past[t] if t<=120 else values["normal",t-120,"survival"]
    return values


def probability_limits(successes,n,tail):
    return (0. if not successes else beta.ppf(tail,successes,n-successes+1),
            1. if successes==n else beta.isf(tail,successes+1,n-successes))


def contrast(x,y,primary,family=10):
    n=len(x)
    d=x.astype(float)-y.astype(float)
    mean,se=mean_se(d)
    row=dict(arm_mean=x.mean(),comparison_mean=y.mean(),difference=mean,
             mcse=se,primary=int(primary))
    z=norm.isf(.05/(2*family))
    row["family_lower"]=mean-z*se if primary and se>0 else None
    row["family_upper"]=mean+z*se if primary and se>0 else None
    plus=minus=lo=hi=None
    if x.dtype==bool:
        plus=int((d>0).sum())
        minus=int((d<0).sum())
        # Simultaneous conservative intervals for two binomial marginals.
        alpha=.05/(4*(family if primary else 1))
        a,b=probability_limits(plus,n,alpha)
        c,e=probability_limits(minus,n,alpha)
        lo,hi=a-e,b-c
    return dict(**row,wins=plus,losses=minus,exact_lower=lo,exact_upper=hi)


def summarize(h,batches):
    d={k:np.concatenate([b[k] for b in batches]) for k in batches[0]}
    eligible=d["access",120,"survival"]
    meta=dict(capacity=h.capacity,q=h.rule.switch,initial=len(eligible))
    focus=h.capacity==128
    timing,branches=[],[]
    for t in (60,120,180,360):
        check=focus and h.rule.switch==.01
        comp=contrast(d["access",t,"survival"],d["born_blind",t,"survival"],check)
        timing.append(dict(**meta,time=t,**comp))
    for name in treatments():
        if name=="normal":
            continue
        comparisons=["normal"]
        if name in ("reverse_erase","reverse_pause"):
            comparisons.append("reverse")
        if name in ("pulse60_half","pulse60_pause"):
            comparisons.append("pulse60")
        for base in comparisons:
            for t in TIMES:
                for outcome in ["survival","occupancy"]:
                    primary=focus and t==240 and outcome=="survival" and (
                        (base=="normal" and name in ("half","disabled")) or
                        (base=="reverse" and name=="reverse_erase"))
                    comp=contrast(d[name,t,outcome][eligible],d[base,t,outcome][eligible],primary)
                    branches.append(dict(**meta,eligible=eligible.sum(),arm=name,comparison=base,
                                         horizon=t,outcome=outcome,**comp))
    return timing,branches


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    time_rows,branch_rows=[],[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for h,seeds in design():
            jobs=[(h,s) for s in seeds]
            sample=list(pool.map(trial,jobs))
            t,b=summarize(h,sample)
            time_rows.extend(t)
            branch_rows.extend(b)
            print("Completed",h.capacity,h.rule.switch,len(sample),"batches",flush=True)
    if sum(z["primary"] for z in time_rows+branch_rows)!=10:
        raise ArithmeticError("incorrect family")
    dest=Path("results/forks")
    table(dest/"timing.csv",time_rows)
    table(dest/"interventions.csv",branch_rows)


if __name__=="__main__":
    main()
