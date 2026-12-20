"""D2e. Paired finite-sample checks of the two-epoch reading procedures."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np

from genesis.epochs import linear,moments,orient
from .common import table
from .tag_budget import constant,erasure,magnitude

OUT = Path("results/epochs")
FIRST = 52850000
SAMPLES = 16384
BATCH = 256


def sample(rng,n,m,s,b):
    # Always generate physical records before the two report designs.
    old = rng.normal(4.,1.,size=n)
    shift = rng.normal(0.,sqrt(2.),size=n)
    target = old+shift
    age = rng.integers(0,2,(n,m),dtype=np.int8)*2-1
    y = np.where(age>0,old[:,None],target[:,None])+rng.normal(0.,sqrt(s),size=(n,m))
    d = magnitude(b/m)
    conf = (np.where(rng.random((n,m)) < (1-d)/2,-d,d)*age,
            np.where(rng.random((n,m)) < b/m,age,0))
    return target,old,age,y,conf


def calculate(job):
    i,m,b,s = job
    rng = np.random.default_rng(FIRST+i)
    out = []
    for _ in range(SAMPLES//BATCH):
        target,old,age,y,conf = sample(rng,BATCH,m,s,b)
        current = []
        for h in conf:
            oracle = orient(y,h,s,center=.5*(target+old),radius=.5*abs(target-old))
            x = np.stack((linear(y,h,s),moments(y,h,s),oracle),axis=0)
            current.append((x-target[None,:])**2)
        out.append(np.stack(current))
    losses = np.concatenate(out,axis=-1)
    data = []
    theory = (constant(m,s,magnitude(b/m)),erasure(m,s,b/m))
    for a,design in enumerate(("noisy","erased")):
        x,y,z = losses[a]
        row = dict(m=m,total_bits=b,noise=s,seed=FIRST+i,n=SAMPLES,design=design,
                   linear_theory=theory[a])
        for name,loss in (("linear",x),("moments",y),("oracle",z),
                          ("vs_linear",y-x),("vs_oracle",y-z),
                          ("erased_minus_noisy",losses[1,1]-losses[0,1])):
            row[name] = loss.mean()
            row[name+"_se"] = loss.std(ddof=1)/sqrt(SAMPLES)
        row["linear_z"] = (row["linear"]-row["linear_theory"])/row["linear_se"]
        data.append(row)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    jobs = [(i,m,b,s) for i,(m,b,s) in enumerate(product((32,256,2048),(1.,4.,16.),(.01,.125,1.)))]
    with ProcessPoolExecutor(args.workers) as pool:
        rows = []
        for chunk in pool.map(calculate,jobs):
            rows.extend(chunk)
    table(OUT/"paths.csv",rows)
    print("largest standardized linear discrepancy",max(rows,key=lambda x:abs(x["linear_z"])))


if __name__=="__main__":
    main()
