"""Draw full H4 extinction histories, one named stream per fixed batch."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .saddle import library,simulate,EVENTS,FIRST
from .saddle_plan import design,OUT,RAW


def block(job):
    cfg,c,i = job
    rng = stream(cfg["seed"],"saddle",c.name(),str(i))
    return simulate(rng,c.rule,c.service,c.B,c.K,c.init,c.init,c.cut,cfg["block"],
                    lam=c.lam,bins=cfg["bins"])


def run(workers,*,resume=False):
    cfg,cells = design()
    RAW.mkdir(exist_ok=True,parents=True)
    library()
    start = monotonic()
    groups = {}
    b = cfg["block"]
    tasks = []
    for c in cells:
        p = RAW/(c.name()+".npz")
        if resume and p.exists():
            with np.load(p,allow_pickle=False) as f:
                if (list(f["key"])!=[str(cfg["seed"]),str(b),repr(c),str(cfg["bins"])]
                    or f["events"].shape!=(c.n,len(EVENTS))):
                    raise ValueError("old version of cell")
            continue
        groups[c] = {}
        tasks.extend((cfg,c,i) for i in range(0,c.n,b))
    tasks.sort(key=lambda j:(-j[1].K,-j[1].lam,j[1].start,j[1].case))
    with ProcessPoolExecutor(workers) as pp:
        queue = {pp.submit(block,job):job[1:] for job in tasks}
        total = 0
        for j,p in enumerate(as_completed(queue),1):
            c,i = queue[p]
            group = groups[c]
            group[i] = p.result()
            total += group[i][0][:,1].sum()
            done = len(group)*b==c.n
            if done:
                events,control,first = (np.concatenate(x) for x in zip(*(group[k] for k in sorted(group))))
                path = RAW/(c.name()+".npz")
                dest = path.with_suffix(".part.npz")
                np.savez_compressed(dest,events=events,control=control,first=first,
                                    key=[str(cfg["seed"]),str(b),repr(c),str(cfg["bins"])])
                dest.replace(path)
                groups.pop(c)
            if done or j%64==0:
                print(j,len(tasks),len(groups),c.name(),round(total*1.e-6,2),
                      round(monotonic()-start,2),flush=True)
    if groups:
        raise ArithmeticError("tasks unaccounted for")
    archive = dict(events=EVENTS,first=FIRST)
    for c in cells:
        with np.load(RAW/(c.name()+".npz"),allow_pickle=False) as v:
            for key in ("events","first","control"):
                q = v[key]
                if key!="control" and q.max()<2**31:
                    q = q.astype(np.int32)
                archive[f"{c.name()}_{key}"] = q
    OUT.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(OUT/"paths.npz",**archive)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--resume",action="store_true",help="reuse finished cells from this version")
    args = p.parse_args()
    run(args.workers,resume=args.resume)
