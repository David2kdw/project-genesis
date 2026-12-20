"""C4c. Independent full-calendar checks for the range counterexample."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from genesis.audit import audit
from genesis.dilution import Chain
from genesis.geometry import Navigation,Sites
from genesis.profiles import Profile
from genesis.space import Dynamics,simulate
from .common import stats,table

OUT = Path("results/dilution")


def run(job):
    s,policy,start,count = job
    g = Chain(s)
    n = g.size
    sites = Sites(g.positions())
    m = g.dimensions[-1]
    radius = 1. if policy=="short" else 1.+g.epsilon
    end = (n+1)*(1+radius/.5)
    profile = Profile(1.,((0.,1.),),())
    nav = Navigation(sites,.5,radius,n)
    for seed in range(start,start+count):
        root = int(np.random.default_rng([seed,0,245]).integers(n))
        d = Dynamics(end,0.,m,.5,radius,n,refractory=end,anchors=((0.,root),))
        h = simulate(sites,d,(profile,),seed,nav)
        if seed%128==0:
            audit(h)
        assert len(h.episodes)==len({e.site for e in h.episodes})
        yield dict(scale=s,policy=policy,sites=n,root=root,seed=seed,
                   visited=len(h.episodes),attempts=len(h.attempts)-1,
                   fraction=len(h.episodes)/n)


def batch(job):
    return list(run(job))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    jobs = []
    for s,n in ((2,1024),(3,512)):
        for j,policy in enumerate(("short","long")):
            for start in range(0,n,64):
                jobs.append((s,policy,14100000+10000*s+2000*j+start,64))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [r for group in pool.map(batch,jobs) for r in group]
    table(OUT/"events.csv",rows)
    for s in (2,3):
        for policy in ("short","long"):
            vals = [r["fraction"] for r in rows if r["scale"]==s and r["policy"]==policy]
            print(s,policy,stats(vals))


if __name__=="__main__":
    main()
