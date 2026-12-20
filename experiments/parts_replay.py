"""Re-measure H4g with controls. Follow-up includes a deterministic cost schedule."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from functools import cache
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.parts import accumulation
from genesis.randomness import stream
from .parts_plan import design,OUT as INPUT
from .parts_kernel import simulate,library
from .parts_residual import backwards,scheduled,library as scheduled_library
from .parts_sample import FIELDS

OUT = Path("results/residual")
RAW = Path("runs/residual")
SEED = 9370551609
BLOCK = 32
COUNT = 4096
KINDS = ("replay","scheduled")


@cache
def potential(z,gamma):
    return backwards(z,gamma)


def block(job):
    key,c,i,seed,n,resume = job
    path = RAW/f"{key}_{c.name()}_{i}.npz"
    signature = [key,str(seed),str(n),repr(c),str(i),"v1"]
    if resume and path.exists():
        with np.load(path,allow_pickle=False) as p:
            if list(p["key"])!=signature:
                raise ValueError("unmatched batch signature")
            return tuple(p[x] for x in (*FIELDS,"control") if x in p)
    score = potential(accumulation(c.rule,c.service),c.h/c.m)
    if key=="replay":
        rng = stream(seed,"parts",c.name(),str(i))
        values = simulate(rng,c,n,control=score)
        names = (*FIELDS,"control")
    else:
        rng = stream(seed,key,c.name(),str(i))
        hits,control,first = scheduled(rng,c,n,score)
        names,values = ("hits","first","control"),(hits,first,control)
    dst = path.with_suffix(".part.npz")
    np.savez_compressed(dst,key=signature,**dict(zip(names,values,strict=True)))
    dst.replace(path)
    return values


def run(workers,resume):
    cfg,cells,_ = design()
    cells = [c for c in cells if c.growing]
    RAW.mkdir(parents=True,exist_ok=True)
    OUT.mkdir(parents=True,exist_ok=True)
    library()
    scheduled_library()
    start = monotonic()
    tasks = []
    for c in cells:
        for key,seed,b,size in (("replay",cfg["seed"],cfg["block"],c.n),
                                ("scheduled",SEED,BLOCK,COUNT)):
            if size%b:
                raise ValueError("incomplete block")
            tasks.extend((key,c,i,seed,b,resume) for i in range(0,size,b))
    tasks.sort(key=lambda t:-t[1].m*(t[1].h if t[0]=="replay" else 4)*t[4])
    groups = {(key,c):{} for key in KINDS for c in cells}
    with np.load(INPUT/"paths.npz",allow_pickle=False) as f:
        original = {c:tuple(f[c.name()+"_"+k] for k in FIELDS) for c in cells}
    with ProcessPoolExecutor(workers) as pp:
        queue = {pp.submit(block,j):j for j in tasks}
        for j,p in enumerate(as_completed(queue),1):
            key,c,i,seed,b,_ = queue[p]
            values = p.result()
            if key=="replay":
                for old,x in zip(original[c],values[:-1],strict=True):
                    if not np.array_equal(old[i:i+b],x):
                        raise ArithmeticError(f"replay discrepancy {c.name()} {i}")
            if not np.isfinite(values[-1]).all():
                raise ArithmeticError("invalid control")
            groups[key,c][i] = values
            if j%32==0:
                print(j,len(tasks),key,c.name(),round(monotonic()-start,1),flush=True)
    archive = {}
    for (key,c),batches in groups.items():
        arr = [np.concatenate(v) for v in zip(*(batches[t] for t in sorted(batches)))]
        names = ("hits","first","control") if key=="scheduled" else ("control",)
        for name,val in zip(names,arr[-len(names):],strict=True):
            archive[key+"_"+c.name()+"_"+name] = val
    np.savez_compressed(OUT/"controls.npz",**archive)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--resume",action="store_true")
    args = p.parse_args()
    run(args.workers,args.resume)
