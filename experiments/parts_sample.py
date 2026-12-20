"""H4g. Exact-in-law counts. Write completed batches independently."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .parts_kernel import DATES,FIRST,METRICS,simulate,validate,library
from .parts_plan import design,OUT,RAW

FIELDS = ("hits","stats","first")


def block(job):
    seed,n,c,i,resume = job
    path = RAW/f"{c.name()}_{i}.npz"
    signature = [str(seed),str(n),repr(c),str(i)]
    if resume and path.exists():
        with np.load(path,allow_pickle=False) as p:
            if list(p["key"])!=signature:
                raise ValueError("unmatched batch signature")
            d = tuple(p[k] for k in FIELDS)
        validate(c,n,*d)
        return d
    rng = stream(seed,"parts",c.name(),str(i))
    data = simulate(rng,c,n)
    dst = path.with_suffix(".part.npz")
    np.savez_compressed(dst,key=signature,**dict(zip(FIELDS,data)))
    dst.replace(path)
    return data


def run(workers,resume):
    cfg,cells,_ = design()
    RAW.mkdir(parents=True,exist_ok=True)
    library()
    start = monotonic()
    b = cfg["block"]
    tasks = [(cfg["seed"],b,c,i,resume) for c in cells for i in range(0,c.n,b)]
    tasks.sort(key=lambda job:-job[2].m*job[2].h)
    groups = {c:{} for c in cells}
    with ProcessPoolExecutor(workers) as pp:
        queue = {pp.submit(block,j):j[2:4] for j in tasks}
        updates,work = 0,0
        for j,p in enumerate(as_completed(queue),1):
            c,i = queue[p]
            a = p.result()
            groups[c][i] = a
            steps = int(a[0][:,1].sum())
            updates += steps
            work += steps*c.h
            if j%16==0:
                print(j,len(tasks),c.name(),updates,work,round(monotonic()-start,1),flush=True)
    archive = dict(events=DATES,metrics=METRICS,first_fields=FIRST)
    for c in cells:
        g = groups[c]
        values = tuple(np.concatenate(v) for v in zip(*(g[i] for i in sorted(g))))
        validate(c,c.n,*values)
        for name,value in zip(FIELDS,values,strict=True):
            archive[f"{c.name()}_{name}"] = value
        archive[c.name()+"_dates"] = c.dates
    np.savez_compressed(OUT/"paths.npz",**archive)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--resume",action="store_true")
    args = p.parse_args()
    run(args.workers,args.resume)
