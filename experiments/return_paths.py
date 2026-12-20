"""C3c event simulations. No use of the spectral formulas in these samplers."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import log
from pathlib import Path

import numpy as np

from genesis.audit import audit
from genesis.geometry import Navigation, Sites
from genesis.profiles import Profile
from genesis.space import Dynamics, simulate
from .common import table

EARLY = (.1,.3,log(9)/4,1.,1.25,2.,4.,6.)
LATE = (.1,.3,log(9)/4,1.25)
TILE = 1024
OUT = Path("results/return")


def cases():
    for j,rate in enumerate(EARLY+LATE):
        late = j>=len(EARLY)
        n = 8192 if late else 32768
        yield j,late,rate,n


def run(tile):
    late,rate,first = tile
    sites = Sites([[0,0,0],[1,0,0]])
    nav = Navigation(sites,.5,1.,1)
    p = Profile(10.,((3.,8.),) if late else ((0.,5.),),())
    d = Dynamics(200.,0,rate,.5,1.,1,anchors=((0.,0),))
    counts = np.zeros(21,dtype=np.int64)
    for seed in range(first,first+TILE):
        h = simulate(sites,d,(p,),seed,nav)
        if seed==first:
            audit(h)
        g = h.episodes[-1].depth
        if g+1!=len(h.episodes):
            raise ArithmeticError("more than one lineage")
        counts[min(20,g)] += 1
    return counts


def all_events(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for j,late,rate,n in cases():
            start = 9400000+j*40000
            tiles = [(late,rate,seed) for seed in range(start,start+n,TILE)]
            counts = np.sum(list(pool.map(run,tiles)),axis=0)
            if int(counts.sum())!=n:
                raise ArithmeticError("missing histories")
            print("complete:",j,late,rate,counts.tolist(),flush=True)
            for depth,ct in enumerate(counts):
                yield dict(case=j,late=int(late),rate=rate,seed=start,n=n,
                           capped_depth=depth,count=ct)


def recursive(rate,seed,size):
    # Given the previous transfer time x, arrivals before 10-x fail.
    rng = np.random.default_rng(seed)
    gap = 2+rng.exponential(1/rate,size)
    active = np.flatnonzero(gap<7.)
    depth = np.zeros(size,dtype=int)
    while active.size:
        depth[active] += 1
        gap[active] = np.maximum(2.,10.-gap[active])+rng.exponential(1/rate,active.size)
        active = active[gap[active]<7.]
    return depth


def until_loss():
    for j,beta in enumerate(EARLY):
        seed = 10400000+j
        depth = recursive(beta,seed,1000000)
        yield dict(case=j,rate=beta,n=len(depth),seed=seed,mean=depth.mean(),
                   se=depth.std(ddof=1)/np.sqrt(len(depth)),maximum=depth.max(),
                   depth2=(depth>=2).mean(),depth10=(depth>=10).mean())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    table(OUT/"unbounded.csv",until_loss())
    table(OUT/"events.csv",all_events(args.workers))


if __name__=="__main__":
    main()
