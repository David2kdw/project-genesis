"""Independent H2 samples. Block identifiers and both arms are fixed by the plan."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .audience import library,simulate
from .audience_plan import cases

RAW = Path("runs/audience")
ARMS = ("null","alt")
FIELDS = ("ticket","people","raw","contrast","mean_lag","winners","minimum","alive")


def draw(job):
    seed,size,cell,arm,offset = job
    rng = stream(seed,"audience",cell.name(),arm,str(offset))
    m = cell.model
    rule = m if arm=="alt" else m.as_neutral()
    x = cell.start()
    d,z = simulate(rng,rule,cell.K,size,cell.checks,current=x,previous=x,observer=m)
    assert (d["winners"]==z.sum(-1)).all()
    return np.stack([d[j] for j in FIELDS],-1)


def run(workers):
    cfg,cells = cases()
    library()
    block = cfg["block"]
    jobs = [(cfg["seed"],block,c,arm,j) for c in cells for arm in ARMS for j in range(0,c.n,block)]
    jobs.sort(key=lambda x:-x[2].checks[-1])
    groups = {(c,arm):{} for c in cells for arm in ARMS}
    RAW.mkdir(exist_ok=True,parents=True)
    start = monotonic()
    updates = 0
    with ProcessPoolExecutor(workers) as pool:
        futures = {pool.submit(draw,j):j for j in jobs}
        for i,f in enumerate(as_completed(futures),1):
            _,_,cell,arm,j = futures[f]
            group = groups[cell,arm]
            group[j] = f.result()
            updates += block*cell.checks[-1]
            if len(group)*block==cell.n:
                dat = np.concatenate([group[b] for b in sorted(group)])
                if dat.shape!=(cell.n,len(cell.checks),len(FIELDS)):
                    raise ArithmeticError("missing values")
                np.savez_compressed(RAW/(cell.name()+"_"+arm+".npz"),
                                    times=cell.checks,**dict(zip(FIELDS,dat.transpose(2,0,1))))
                groups.pop((cell,arm))
            if i%128==0 or (cell.checks[-1]>=5000 and i%8==0) or i==len(jobs):
                print(i,len(jobs),updates,round(monotonic()-start,1),len(groups),flush=True)
    if groups:
        raise ArithmeticError("incomplete sample")


def load(cell,arm):
    with np.load(RAW/(cell.name()+"_"+arm+".npz"),allow_pickle=False) as f:
        if not np.array_equal(f["times"],cell.checks):
            raise ArithmeticError("incorrect observation dates")
        d = {key:f[key] for key in FIELDS}
        for a in d.values():
            if a.shape!=(cell.n,len(cell.checks)) or not np.isfinite(a).all():
                raise ArithmeticError("invalid data")
        return d


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
