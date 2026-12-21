"""Fresh H4j trajectories with deterministic reinforcement schedules."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
import csv
from functools import cache
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.parts import accumulation
from genesis.randomness import stream
from .parts_residual import library,backwards,scheduled
from .scheduled_plan import OUT,SEED,BLOCK,histories

RAW = Path("runs/scheduled")
NAMES = ("hits","control","first")


@cache
def values(z,gamma):
    return backwards(z,gamma)


def draw(data):
    c,label,i,resume = data
    path = RAW/f"{label}_{i}.npz"
    key = [label,str(i),str(BLOCK),str(SEED),repr(c),"v1"]
    if resume and path.exists():
        with np.load(path,allow_pickle=False) as f:
            if f["signature"].tolist()!=key:
                raise ValueError("incompatible batch")
            return tuple(f[k] for k in NAMES)
    lookup = values(accumulation(c.rule,c.service),c.h/c.m)
    rng = stream(SEED,"scheduled",label,str(i))
    a = scheduled(rng,c,BLOCK,lookup)
    if not np.isfinite(a[1]).all():
        raise ArithmeticError("control failed")
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp,signature=key,**dict(zip(NAMES,a,strict=True)))
    tmp.replace(path)
    return a


def main(workers,resume):
    RAW.mkdir(parents=True,exist_ok=True)
    library()
    with (OUT/"forecast.csv").open() as f:
        planned = {r["id"]:r for r in csv.DictReader(f)}
    jobs,complete = [],{}
    for c,a in histories():
        if c.n%BLOCK:
            raise ValueError("incomplete batch")
        k = c.name()+"_"+a
        if any(int(planned[k][n])!=v for n,v in
               dict(K=c.K,n=c.n,initial=c.init,cut=c.cut).items()):
            raise ValueError("changed design")
        jobs.extend((c,k,i,resume) for i in range(0,c.n,BLOCK))
        complete[k] = {}
    if set(complete)!=set(planned):
        raise ValueError("missing plans")
    jobs.sort(key=lambda x:-float(planned[x[1]]["leading"]))
    start = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        todo = {pool.submit(draw,q):q for q in jobs}
        for step,f in enumerate(as_completed(todo),1):
            _,k,i,_ = todo[f]
            complete[k][i] = f.result()
            if step%64==0:
                print(step,len(jobs),k,round(monotonic()-start,1),flush=True)
    all_data = {}
    for k,d in complete.items():
        rows = [d[i] for i in sorted(d)]
        for key,arrays in zip(NAMES,zip(*rows,strict=True),strict=True):
            all_data[k+"_"+key] = np.concatenate(arrays)
    np.savez_compressed(OUT/"histories.npz",**all_data)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--resume",action="store_true")
    args = parser.parse_args()
    main(args.workers,args.resume)
