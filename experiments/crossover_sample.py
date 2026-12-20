"""New finite holdouts for the joint error and population scaling."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from time import monotonic

import numpy as np

from genesis.offer_time import boundary
from genesis.randomness import stream
from .convention_counts import compile_kernel, critical_lifetime
from .crossover import design, BLOCK, OUT


def draw(job):
    cfg, cell, offset = job
    rng = stream(cfg["seed"],"crossover holdout",cell.name(),str(offset))
    n = min(BLOCK,cell.n-offset)
    K = cell.H**2
    z = np.zeros((n,2,2,3),dtype=np.int64)
    if cell.opening=="fair":
        z[:,:,:,2] = rng.multinomial(K,[.25]*4,size=n).reshape(n,2,2)
    elif cell.opening=="aligned":
        z[:,0,0,2] = K
    elif cell.opening=="mixture":
        z[:] = cell.initial()
    else:
        raise ValueError("unknown opening")
    times = cell.H*np.array([0,*cfg["profiles"]])
    t,x = critical_lifetime(rng,boundary(cell.error),K,z,times)
    counts = x.sum((2,3,4))
    if not np.array_equal(x[:,0],z) or counts.max()>K or np.any(x<0):
        raise ArithmeticError("count or launch mismatch")
    if not np.array_equal(t[:,None]>times,counts>0):
        raise ArithmeticError("extinction or censoring mismatch")
    return t,x.astype(np.int32)


def run(workers):
    compile_kernel()
    cfg,cases = design()
    jobs = [(cfg,c,o) for c in cases for o in range(0,c.n,BLOCK)]
    jobs.sort(key=lambda job:-(job[1].H*(1 if job[1].opening!="mixture" else .4)))
    groups = {c:{} for c in cases}
    OUT.mkdir(exist_ok=True,parents=True)
    start = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        futures = {pool.submit(draw,j):j for j in jobs}
        for i,f in enumerate(as_completed(futures),1):
            _,case,o = futures[f]
            group = groups[case]
            group[o] = f.result()
            if len(group)*BLOCK>=case.n:
                t,x = (np.concatenate(y) for y in zip(*(group[j] for j in sorted(group))))
                if len(t)!=case.n:
                    raise ArithmeticError("short group")
                np.savez_compressed(OUT/(case.name()+".npz"),duration=t,census=x,
                                    checks=[0,*cfg["profiles"]])
                groups.pop(case)
                print(i,len(jobs),case.name(),round(monotonic()-start,1),flush=True)
    if groups:
        raise ArithmeticError("missing results")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
