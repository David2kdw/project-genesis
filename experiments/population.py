"""B4a design and batch sampling. Saved arrays are a local analysis cache."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass,replace
from pathlib import Path

import numpy as np

from genesis.cohorts import Cohorts
from genesis.policies import Habitat

from .common import read

FIELDS=("n","next_n","cue_gain","record_effect","record_gain","deep_effect","deep_gain",
        "reliance","signed_reliance","sensor","signed_sensor","record_use","expected_output")


def effective(q,contexts):
    r=1-2*q
    return .5*(1-r/(contexts-(contexts-1)*r))


def variants(h):
    r=h.rule
    yield "reference",h
    yield "blind",replace(h,read="off")
    yield "short",replace(h,rule=replace(r,depth=1))
    if h.capacity!=128:
        return
    yield "sample",replace(h,rule=replace(r,readout="sample"))
    yield "uniform",replace(h,rule=replace(r,write="uniform"))
    yield "external",replace(h,rule=replace(r,write="external"))
    yield "positive",replace(h,strategies=tuple(x for x in h.strategies if x>=0.))
    yield "constants",replace(h,bases=(*h.bases,"plus","minus"))
    yield "global_clock",replace(h,clock="steps")
    yield "matched_clock",replace(h,rule=replace(r,switch=effective(r.switch,h.contexts)))
    if r.switch==.12:
        yield "no_change",replace(h,mutation_base=0.,mutation_record=0.)
        yield "fixed_base",replace(h,mutation_base=0.)
        yield "no_cue",replace(h,rule=replace(r,cue=.5))
        yield "free",replace(h,sensor_cost=0.,record_cost=0.)
        yield "expensive",replace(h,sensor_cost=.15,record_cost=.15)


@dataclass(frozen=True)
class Group:
    arm: str
    q: float
    habitat: Habitat
    width: int
    batches: int
    first_seed: int
    steps: int

    @property
    def capacity(self):
        return self.habitat.capacity

    @property
    def fields(self):
        return dict(capacity=self.capacity,q=self.q,arm=self.arm)

    @property
    def primary(self):
        return self.capacity==128 and self.arm in ("reference","blind")

    def sample(self,batch:int):
        if not 0<=batch<self.batches:
            raise ValueError("batch number outside design")
        return Cohorts(self.habitat,self.first_seed+batch,self.width,self.arm)

    def path(self,root:Path,batch:int):
        return root/f"k{self.capacity}_q{self.q}_{self.arm}_{batch}.npz"


def groups(cfg):
    base=Habitat.from_dict(cfg["habitat"])
    for j,k in enumerate(cfg["capacity"]):
        for i,q in enumerate(cfg["switches"]):
            h=replace(base,capacity=k,rule=replace(base.rule,switch=q))
            for label,world in variants(h):
                primary=k==128 and label in ("reference","blind")
                yield Group(label,q,world,cfg["width"],
                            cfg["main_batches" if primary else "secondary_batches"],
                            cfg["seed"]+j*10000+i*1000,cfg["steps"])


def workspace():
    # Distinguish reruns after a config, engine or NumPy change.
    paths=["configs/evolution.json","experiments/population.py",
           "genesis/cohorts.py","genesis/randomness.py","genesis/records.py","genesis/policies.py"]
    version=hashlib.sha256(np.__version__.encode())
    for p in paths:
        version.update(Path(p).read_bytes())
    return Path(".build")/"evolution"/version.hexdigest()[:16]


def simulate(job):
    g,batch,root=job
    path=g.path(root,batch)
    run=g.sample(batch)
    log={name:np.empty((g.steps,g.width),dtype="i4" if name in ("n","next_n") else "f8")
         for name in FIELDS}
    for t in range(g.steps):
        data=run.step().values
        for key,a in log.items():
            a[t]=data[key]
    if not np.array_equal(log["n"][1:],log["next_n"][:-1]):
        raise ArithmeticError("unintended replacement")
    if not all(np.isfinite(a).all() for a in log.values()):
        raise ArithmeticError("a diagnostic is not finite")
    tmp=path.with_suffix(".partial")
    with tmp.open("wb") as output:
        np.savez(output,**log)
    tmp.replace(path)
    return str(path)


def load_batch(g,batch,root,fields=FIELDS):
    with np.load(g.path(root,batch),allow_pickle=False) as data:
        return {key:data[key] for key in fields}


def ensure_samples(cfg,workers=1,recompute=False):
    root=workspace()
    root.mkdir(exist_ok=True,parents=True)
    jobs=[(g,i,root) for g in groups(cfg) for i in range(g.batches)
          if recompute or not g.path(root,i).exists()]
    if not jobs:
        return root
    print(f"Generating {len(jobs)} batches under {root}",flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,name in enumerate(pool.map(simulate,jobs)):
            if (i+1)%32==0 or i+1==len(jobs):
                print(i+1,name,flush=True)
    return root


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--recompute",action="store_true")
    p.add_argument("--replay",nargs=5,metavar=("K","Q","ARM","BATCH","INDEX"))
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    cfg=read("configs/evolution.json")
    if args.replay:
        k,q,arm,batch,index=args.replay
        cases=[g for g in groups(cfg) if g.capacity==int(k) and g.q==float(q) and g.arm==arm]
        if len(cases)!=1:
            p.error("no such group")
        group=cases[0]
        result=group.sample(int(batch)).trace(group.steps,int(index))
        from genesis.cli import save
        save(result,args.out)
    else:
        ensure_samples(cfg,args.workers,args.recompute)


if __name__=="__main__":
    main()
