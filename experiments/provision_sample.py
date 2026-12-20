"""Independent H3a histories, arranged in replayable equal-sized blocks."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .provision import COLUMNS,library,simulate
from .provision_plan import design

RAW = Path("runs/provision")


def sample(job):
    c,begin,n,seed = job
    rng = stream(seed,"provision",c.name(),str(begin))
    d,z = simulate(rng,c.users,c.K,n,c.times,c.initial,c.initial,c.matrix,shuffle=c.scramble)
    return np.stack([d[t] for t in COLUMNS],-1),z.astype(np.int32)


def run(workers):
    cfg,cells = design()
    library()
    RAW.mkdir(exist_ok=True,parents=True)
    b = cfg["block"]
    tasks = [(c,i,b,cfg["seed"]) for c in cells for i in range(0,c.n,b)]
    tasks.sort(key=lambda q:-(q[0].users.k**2*q[0].K**.07))
    groups = {c.name():{} for c in cells}
    start = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        futures = {pool.submit(sample,t):t[:2] for t in tasks}
        for i,f in enumerate(as_completed(futures),1):
            c,begin = futures[f]
            g = groups[c.name()]
            g[begin] = f.result()
            if len(g)*b==c.n:
                a,z = (np.concatenate(p) for p in zip(*(g[j] for j in sorted(g))))
                if len(a)!=c.n or len(z)!=c.n:
                    raise ArithmeticError("incorrect sample length")
                np.savez_compressed(RAW/(c.name()+".npz"),fields=COLUMNS,data=a,labels=z)
                groups.pop(c.name())
                print(i,len(tasks),c.name(),round(monotonic()-start,1),flush=True)
    if groups:
        raise ArithmeticError("missing cells")


def load(c):
    with np.load(RAW/(c.name()+".npz"),allow_pickle=False) as f:
        if tuple(f["fields"])!=COLUMNS:
            raise ArithmeticError("wrong data schema")
        a,z = f["data"],f["labels"]
    if a.shape!=(c.n,len(c.times),len(COLUMNS)) or z.shape!=(c.n,len(c.times),c.users.k):
        raise ArithmeticError("wrong sample size")
    d = {key:a[...,i] for i,key in enumerate(COLUMNS)}
    if (not np.isfinite(a).all() or np.any(d["time"]!=c.times) or np.any(d["active"]!=z.sum(-1))
        or np.any(d["origins"]!=(z>0).sum(-1)) or np.any(d["active"]!=d["complete"])
        or np.any(d["sum_visits"]!=d["sum_viable"])):
        raise ArithmeticError("bad provision result")
    return d,z


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
