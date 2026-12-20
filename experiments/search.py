"""B4c: search for sign changes, then replicate the selected extremes."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.stats import qmc

from genesis.cohorts import Cohorts
from genesis.policies import Habitat

from .common import read,table
from .forks import contrast


def candidates():
    ref=Habitat.from_dict(read("configs/evolution.json")["habitat"])
    design=qmc.Sobol(10,scramble=True,rng=np.random.default_rng(73511)).random_base2(8)
    for p in design:
        rule=replace(ref.rule,high=1.45+1.4*p[0],low=.08+.62*p[1],cue=.505+.335*p[2],
                     switch=.001*400**p[3],error=.002+.148*p[4],depth=(1,3,7)[int(3*p[9])])
        yield replace(ref,rule=rule,capacity=2**(5+int(6*p[7])),contexts=(1,4,16)[int(3*p[8])],
                      sensor_cost=.2*p[5],record_cost=.16*p[6])


def settings(i,h):
    return dict(index=i,capacity=h.capacity,contexts=h.contexts,depth=h.rule.depth,
                H=h.rule.high,L=h.rule.low,u=h.rule.cue,q=h.rule.switch,error=h.rule.error,
                sensor_cost=h.sensor_cost,record_cost=h.record_cost)


def sample(job):
    h,seed=job
    data={}
    for mode in ("access","blind"):
        cfg=h if mode=="access" else replace(h,read="off")
        run=Cohorts(cfg,seed,256,mode)
        total=np.zeros(run.worlds)
        for t in range(1,361):
            n=run.step(measure=False).values["next_n"]
            total+=n/cfg.capacity
            if t in (60,120,180,360):
                data[mode,t,"survival"]=n>0
                data[mode,t,"occupancy"]=total/t
    return data


def summarize(arms,dataset,design):
    screening=dataset=="screen"
    rows=[]
    for i,batches in arms.items():
        values={k:np.concatenate([b[k] for b in batches]) for k in batches[0]}
        for t in ([360] if screening else [60,120,180,360]):
            for metric in ("survival","occupancy"):
                x,y=[values[a,t,metric] for a in ("access","blind")]
                main=(not screening and t==360 and metric=="survival")
                rows.append(dict(**settings(i,design[i]),n=len(x),time=t,metric=metric,
                            **contrast(x,y,main,6)))
    return rows


def run_stage(pool,design,indices,stage):
    start,repeats=(1150000,2) if stage=="screen" else (1250000,16)
    jobs=[(design[i],start+100*i+b) for i in indices for b in range(repeats)]
    outcomes={i:[] for i in indices}
    for j,data in enumerate(pool.map(sample,jobs)):
        outcomes[indices[j//repeats]].append(data)
        if (j+1)%64==0 or j+1==len(jobs):
            print(stage,j+1,"of",len(jobs),flush=True)
    rows=summarize(outcomes,stage,design)
    table(Path("results/search")/(stage+".csv"),rows)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    design=list(candidates())
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results=run_stage(pool,design,list(range(len(design))),"screen")
        diff={r["index"]:r["difference"] for r in results if r["metric"]=="survival"}
        selected=[i for sign in (-1,1) for i in sorted(diff,key=lambda i:(sign*diff[i],i))[:3]]
        if len(set(selected))!=6:
            raise ArithmeticError("tied screen needs a decision")
        run_stage(pool,design,selected,"confirm")


if __name__=="__main__":
    main()
