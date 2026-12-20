"""C3e. Spatial engine runs through a horizon guaranteed to include first repeat."""
from __future__ import annotations

import argparse
import itertools
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from genesis.audit import audit
from genesis.geometry import Navigation, Sites
from genesis.profiles import Profile
from genesis.space import Dynamics, simulate

from .common import table

OUT = Path("results/network")
SHAPES = ("square","tetra","star","path","ring","cube")
BUSY = (8.,9.,10.)
RATES = (.5,2.,4.,8.,16.,32.,64.,128.)


def physical(name):
    speed = .5
    if name=="square":
        pos = [[0,0,0],[1,0,0],[0,1,0],[1,1,0]]
    elif name=="tetra":
        pos = [[0,0,0],[1,1,0],[1,0,1],[0,1,1]]
        speed = np.sqrt(.5)
    elif name=="star":
        pos = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
    elif name=="path":
        pos = [[i,0,0] for i in range(4)]
    elif name=="ring":
        theta = np.arange(8)*np.pi/4
        pos = np.column_stack((np.cos(theta),np.sin(theta),np.zeros(8)))/(2*np.sin(np.pi/8))
    elif name=="cube":
        pos = list(itertools.product((0,1),repeat=3))
    else:
        raise ValueError("unknown test geometry")
    return Navigation(Sites(pos),speed,2.05*speed,8)


def full_events(job):
    name,busy,rate,start = job
    nav = physical(name)
    n = len(nav.sites)
    d = Dynamics(n*7.,0.,rate,nav.speed,nav.reach,8,anchors=((0.,0),))
    p = Profile(busy,((0.,5.),),())
    nrep = 1024
    hits = 0
    total = 0
    for j in range(nrep):
        h = simulate(nav.sites,d,(p,),start+j,nav)
        if j%128==0:
            audit(h)
        hits += int(any(e.ordinal for e in h.episodes))
        total += len(h.attempts)
    return dict(shape=name,busy=busy,rate=rate,first_seed=start,
                worlds=nrep,repeated=hits,probability=hits/nrep,attempts=total)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    args = p.parse_args()
    grid = itertools.product(SHAPES,BUSY,RATES[:3])
    jobs = [(*x,10600000+1024*i) for i,x in enumerate(grid)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        table(OUT/"events.csv",pool.map(full_events,jobs))


if __name__=="__main__":
    main()
