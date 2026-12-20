"""H4b. Natural dynamics on matched regular graphs at exact scalar tangency."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .critical_plan import design,RAW,OUT
from .critical_graphs import simulate,library,EVENTS,FIRST

FIELDS = ("layers","dates","snapshots","first")


def block(job):
    cfg,c,i = job
    rng = stream(cfg["seed"],"critical_graph",c.name(),str(i))
    sample = simulate(rng,c,cfg["block"])
    if any(v.max()>=2**31 for v in sample):
        raise ArithmeticError("archive count overflow")
    return tuple(v.astype(np.int32) for v in sample)


def run(workers,resume):
    cfg,cells = design()
    RAW.mkdir(parents=True,exist_ok=True)
    OUT.mkdir(parents=True,exist_ok=True)
    b = cfg["block"]
    library()
    start = monotonic()
    def key(c):
        return [str(cfg["seed"]),str(b),repr(c)]
    groups,tasks = {},[]
    for c in cells:
        path = RAW/(c.name()+".npz")
        if resume and path.exists():
            with np.load(path,allow_pickle=False) as v:
                if list(v["key"])!=key(c):
                    raise ValueError("different cell version")
            continue
        groups[c] = {}
        tasks.extend((cfg,c,i) for i in range(0,c.n,b))
    tasks.sort(key=lambda q:(-q[1].K,-q[1].model.modes,-q[1].model.k))
    with ProcessPoolExecutor(workers) as pp:
        queue = {pp.submit(block,j):j[1:] for j in tasks}
        for j,p in enumerate(as_completed(queue),1):
            c,i = queue[p]
            g = groups[c]
            g[i] = p.result()
            done = len(g)*b==c.n
            if done:
                v = {k:np.concatenate(x) for k,x in zip(FIELDS,zip(*(g[i] for i in sorted(g))),
                                                        strict=True)}
                path = RAW/(c.name()+".npz")
                tmp = path.with_suffix(".part.npz")
                np.savez_compressed(tmp,key=key(c),**v)
                tmp.replace(path)
                groups.pop(c)
            if j%16==0 or done:
                print(j,len(tasks),c.name(),len(groups),round(monotonic()-start,2),flush=True)
    if groups:
        raise ArithmeticError("missing cells")
    archive = dict(events=EVENTS,first_fields=FIRST,units=cfg["units"])
    for c in cells:
        with np.load(RAW/(c.name()+".npz"),allow_pickle=False) as v:
            for k in FIELDS:
                archive[c.name()+"_"+k] = v[k]
        archive[c.name()+"_observed"] = c.times
    np.savez_compressed(OUT/"paths.npz",**archive)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--resume",action="store_true",help="reuse completed cells of this version")
    opts = p.parse_args()
    run(opts.workers,opts.resume)
