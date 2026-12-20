"""H4d. Independent tests of the deterministic cut prediction."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .critical_graphs import EVENTS,FIRST,simulate,library
from .critical_sample import FIELDS
from .prism_plan import design,OUT


def block(task):
    cfg,c,tag,i = task
    rng = stream(cfg["seed"],"prism",tag,str(i))
    sample = simulate(rng,c,cfg["block"])
    if any(v.max()>=2**31 for v in sample):
        raise ArithmeticError("archive overflow")
    return tuple(v.astype(np.int32) for v in sample)


def run(workers):
    cfg,cells,_ = design()
    sample(cfg,cells,workers,OUT/"paths.npz")


def sample(cfg,cells,workers,path):
    library()
    b = cfg["block"]
    start = monotonic()
    jobs = [(cfg,c,k,i) for k,c in cells.items() for i in range(0,c.n,b)]
    jobs.sort(key=lambda v:(-v[1].times[-1],v[2]))
    groups = {k:{} for k in cells}
    with ProcessPoolExecutor(workers) as pp:
        queue = {pp.submit(block,j):j[2:] for j in jobs}
        for j,p in enumerate(as_completed(queue),1):
            k,i = queue[p]
            groups[k][i] = p.result()
            if j%64==0:
                print(j,len(jobs),k,round(monotonic()-start,1),flush=True)
    out = dict(events=EVENTS,first_fields=FIRST,units=cfg["times"])
    for k,c in cells.items():
        g = groups[k]
        for key,v in zip(FIELDS,zip(*(g[i] for i in sorted(g))),strict=True):
            q = np.concatenate(v)
            if len(q)!=c.n:
                raise ArithmeticError("missing samples")
            out[k+"_"+key] = q
        out[k+"_observed"] = c.times
    np.savez_compressed(path,**out)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
