"""B4f: within-case comparisons over context number and environmental clock."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np

from genesis.cohorts import Cohorts
from .common import table
from .evolution import mean_se
from .forks import contrast
from .search import candidates

CASES=(118,138,244,86,146,175)


def conditions(ref):
    for c in (1,4,16,128):
        h=replace(ref,contexts=c)
        yield f"visits_{c}",h
        if c>1:
            yield f"steps_{c}",replace(h,clock="steps")
        if c in (1,16):
            yield f"short_{c}",replace(h,rule=replace(h.rule,depth=1))
    yield "blind",replace(ref,read="off")


def trial(job):
    h,seed,label=job
    sim=Cohorts(h,seed,256,label)
    result={}
    occupancy=np.zeros(256)
    effect=np.zeros(256)
    for t in range(1,361):
        data=sim.step().values
        n=data["next_n"]
        occupancy+=n/h.capacity
        effect+=data["record_effect"]
        if t in (60,120,180,360):
            result[t,"survival"]=n>0
            result[t,"occupancy"]=occupancy/t
            result[t,"influence"]=effect/t
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    args=p.parse_args()
    base=list(candidates())
    rows,primary=[],[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i in CASES:
            start=1450000+100*i
            arms=dict(conditions(base[i]))
            jobs=[(h,start+b,label) for label,h in arms.items() for b in range(8)]
            data=list(pool.map(trial,jobs))
            full={name:{key:np.concatenate([x[key] for x in data[j*8:j*8+8]])
                         for key in data[0]} for j,name in enumerate(arms)}
            # Coupling check at a different context count and clock.
            check=replace(arms["blind"],contexts=5,clock="steps")
            other=trial((check,start,"blind"))
            for key,val in other.items():
                np.testing.assert_array_equal(val,full["blind"][key][:256])
            for label,h in arms.items():
                for key,x in full[label].items():
                    t,metric=key
                    avg,se=mean_se(x)
                    change,err=mean_se(x.astype(float)-full["blind"][key].astype(float))
                    rows.append(dict(index=i,case=label,contexts=h.contexts,clock=h.clock,
                                     depth=h.rule.depth,worlds=len(x),time=t,metric=metric,
                                     mean=avg,mcse=se,difference=change,difference_mcse=err))
            a,b=[full[key][360,"survival"] for key in ("visits_16","visits_1")]
            primary.append(dict(index=i,worlds=len(a),**contrast(a,b,True,6)))
            print("Completed",i,flush=True)
    table("results/search/contexts.csv",rows)
    table("results/search/primary.csv",primary)


if __name__=="__main__":
    main()
