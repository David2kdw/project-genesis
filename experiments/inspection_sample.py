"""H4f. Follow actual prism cohorts through finite horizons. No continuation model."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .critical_graphs import EVENTS,FIRST,simulate,library
from .critical_sample import FIELDS
from .inspection_plan import design,OUT

RAW = Path("runs/inspection")


def block(task):
    seed,b,c,tag,i,resume = task
    path = RAW/f"{tag}_{i}.npz"
    signature = [str(seed),str(b),repr(c),tag,str(i)]
    if resume and path.exists():
        with np.load(path,allow_pickle=False) as p:
            if list(p["key"])!=signature:
                raise ValueError("cached trajectory parameters differ")
            return tuple(p[k] for k in FIELDS)
    rng = stream(seed,"inspection",tag,str(i))
    sample = simulate(rng,c,b)
    if any(v.max()>=2**31 for v in sample):
        raise ArithmeticError("archive overflow")
    data = tuple(v.astype(np.int32) for v in sample)
    # Checkpoint only expensive batches. Short ones are cheap to regenerate.
    times = np.where(data[1][:,1]<0,c.times[-1],data[1][:,1])
    if times.sum()>=100000:
        dst = path.with_suffix(".part.npz")
        np.savez_compressed(dst,key=signature,**dict(zip(FIELDS,data,strict=True)))
        dst.replace(path)
    return data


def run(workers,resume):
    cfg,cells,_ = design()
    RAW.mkdir(parents=True,exist_ok=True)
    library()
    b = cfg["block"]
    start = monotonic()
    jobs = [(cfg["seed"],b,c,k,i,resume) for k,c in cells.items() for i in range(0,c.n,b)]
    jobs.sort(key=lambda v:(-v[2].times[-1],v[3]))
    groups = {k:{} for k in cells}
    with ProcessPoolExecutor(workers) as pp:
        queue = {pp.submit(block,j):j[3:5] for j in jobs}
        updates = 0
        for j,p in enumerate(as_completed(queue),1):
            k,i = queue[p]
            group = groups[k]
            group[i] = p.result()
            t = group[i][1][:,1]
            updates += np.where(t<0,cells[k].times[-1],t).sum()
            if j%128==0:
                print(j,len(jobs),k,updates,round(monotonic()-start,1),flush=True)
    out = dict(events=EVENTS,first_fields=FIRST)
    for k,c in cells.items():
        g = groups[k]
        for key,v in zip(FIELDS,zip(*(g[i] for i in sorted(g))),strict=True):
            q = np.concatenate(v)
            if len(q)!=c.n:
                raise ArithmeticError("missing samples")
            out[k+"_"+key] = q
        out[k+"_observed"] = c.times
    np.savez_compressed(OUT/"paths.npz",**out)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--resume",action="store_true")
    args = p.parse_args()
    run(args.workers,args.resume)
