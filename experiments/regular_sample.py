"""Fixed graph trials. Named blocks independent of worker scheduling."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .regular import FIELDS,simulate,library
from .regular_plan import design,RAW


def block(job):
    cfg,c,offset = job
    rng = stream(cfg["seed"],"regular",c.name(),str(offset))
    y = simulate(rng,cfg["rule"],c.K,c.kind,c.initial(),cfg["block"],cfg["time"])
    if max(v.max() for v in y)>=2**31:
        raise ArithmeticError("count overflow")
    return tuple(v.astype(np.int32) for v in y)


def run(workers):
    cfg,cells = design()
    library()
    RAW.mkdir(parents=True,exist_ok=True)
    b = cfg["block"]
    tasks = [(cfg,c,i) for c in cells for i in range(0,c.n,b)]
    tasks.sort(key=lambda j:(j[1].kind,-j[1].K,j[1].tilt))
    groups = {c:{} for c in cells}
    start = monotonic()
    with ProcessPoolExecutor(workers) as pp:
        todo = {pp.submit(block,v):v[1:] for v in tasks}
        for i,f in enumerate(as_completed(todo),1):
            c,offset = todo[f]
            g = groups[c]
            g[offset] = f.result()
            if len(g)*b==c.n:
                raw,labels,first = (np.concatenate(v) for v in zip(*(g[j] for j in sorted(g))))
                if len(raw)!=c.n:
                    raise ArithmeticError("missing histories")
                np.savez_compressed(RAW/(c.name()+".npz"),fields=FIELDS,raw=raw,labels=labels,
                                    first=first)
                groups.pop(c)
            if i%32==0 or c not in groups:
                print(i,len(tasks),c.name(),round(monotonic()-start,2),flush=True)
    if groups:
        raise ArithmeticError("incomplete experiment")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
