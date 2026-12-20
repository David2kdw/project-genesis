"""Five post-hoc provenance controls on the fixed 97 checkpoints."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .balance import RAW,design
from .diversity import library,FIELDS,EVENTS,simulate
from .diversity_sample import design as adaptive


def balanced(rng,base,r,n):
    z = np.full((n,r),base//r,dtype=np.int64)
    for row in z:
        row[rng.choice(r,base%r,replace=False)] += 1
    return z


def inputs(cfg,c):
    def even(label):
        rng = stream(cfg["seed"],"balance inputs",c.name,str(c.i),label)
        return balanced(rng,cfg["base"],c.r,cfg["n"])
    x,y = (np.tile(v,(cfg["n"],1)) for v in c.counts)
    u = even("reflection")
    pairs = [(x,y),(x,u),(even("current"),y),(even("both present"),even("both old")),(u,x)]
    return [np.stack([a,b],1) for a,b in pairs]


def sample(job):
    cfg,c,p = job
    K = cfg["multiplier"]*cfg["base"]
    states = inputs(cfg,c)
    if tuple(cfg["arms"])!=("unaltered","previous","current","both","mirror"):
        raise ValueError("arm order")
    def draw(arm,start):
        rng = stream(cfg["seed"],"balance renewal",c.name,str(c.i),arm)
        return simulate(rng,p,K,start,"across",0,cfg["times"])
    obs,events,last = zip(*(draw(a,z) for a,z in zip(cfg["arms"],states)))
    return np.stack(obs),np.stack(events).astype(np.int32),np.stack(last).astype(np.int32)


def main(workers):
    library()
    cfg,cells = design()
    p = adaptive()["rule"]
    start = monotonic()
    RAW.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(workers) as pool:
        tasks = {pool.submit(sample,(cfg,c,p)):c for c in sorted(cells,key=lambda v:-v.r)}
        for i,f in enumerate(as_completed(tasks),1):
            c = tasks[f]
            obs,events,last = f.result()
            np.savez_compressed(RAW/f"{c.i}.npz",arms=cfg["arms"],fields=FIELDS,events=EVENTS,
                                obs=obs,passage=events,final=last)
            if i%4==0 or i==len(cells):
                print(i,len(cells),c.i,c.r,round(monotonic()-start,2),flush=True)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    main(p.parse_args().workers)
