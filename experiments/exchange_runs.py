"""Independent checks of the large-exchange identity and discretization."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.exchange import Competition, rapid
from genesis.randomness import stream
from .common import read, table
from .exchange import samples, library

OUT = Path("results/exchange")
CONFIG = "configs/exchange.json"
BLOCK = 256
TIMES = np.array([1,2,5,10,15,20,30,40,60])


def design(config):
    for eta in config["eta"]:
        for opening in config["openings"]:
            for level,row in config["levels"].items():
                if level.startswith("start") and eta not in config["subset_eta"]:
                    continue
                d,h,growth,start,n = row
                yield (config["seed"],float(eta),opening,level,min(d,h/eta) if eta else d,
                       growth,start,n)


def measure(job):
    (seed,eta,opening,level,dt,growth,start,n),offset = job
    rng = stream(seed,"rapid",str(eta),opening,level,str(offset))
    model = Competition.limit(eta)
    z,_ = samples(rng,model,opening,min(BLOCK,n-offset),dt,growth=growth,start=start,checks=TIMES)
    t,extra = z[:,2],z[:,3]
    return dict(eta=eta,opening=opening,level=level,offset=offset,n=len(z),
                left=z[:,0].sum(),right=z[:,1].sum(),direct=t.sum(),excess=extra.sum(),
                tt=t@t,ee=extra@extra,te=t@extra,steps=int(z[:,4].sum()))


def average(config, blocks):
    groups = defaultdict(list)
    for row in blocks:
        groups[row["eta"],row["opening"],row["level"]].append(row)
    for _,eta,opening,level,dt,growth,start,n in design(config):
        rows = sorted(groups[eta,opening,level],key=lambda r:r["offset"])
        if sum(r["n"] for r in rows)!=n:
            raise ArithmeticError("short sample")
        def avg(k):
            return sum(q[k] for q in rows)/n
        t,e = avg("direct"),avg("excess")
        st = sqrt((avg("tt")-t*t)/(n-1))
        se = sqrt((avg("ee")-e*e)/(n-1))
        sd = sqrt((avg("tt")+avg("ee")-2*avg("te")-(t-e)**2)/(n-1))
        m = Competition.limit(eta)
        u = m.scalar()
        yield dict(eta=eta,opening=opening,level=level,dt=dt,growth=growth,
                   t0=start/max(1.,eta),n=n,direct=t,se_direct=st,
                   left=avg("left"),right=avg("right"),potential=u+e,se_potential=se,
                   excess=e,weighted=e*eta,se_weighted=eta*se,limit=rapid(opening),
                   diff=t-u-e,se_diff=sd,z_diff=(t-u-e)/sd,steps=avg("steps"))


def run(workers):
    library()
    config = read(CONFIG)
    jobs = [(spec,offset) for spec in design(config) for offset in range(0,spec[-1],BLOCK)]
    jobs.sort(key=lambda j:(j[0][4],j[0][5]))
    start = monotonic()
    blocks = []
    with ProcessPoolExecutor(workers) as pool:
        for i,r in enumerate(pool.map(measure,jobs),start=1):
            blocks.append(r)
            if i%128==0 or i==len(jobs):
                print(i,len(jobs),round(monotonic()-start,1),flush=True)
    table(OUT/"resolution.csv",average(config,blocks))
    table(OUT/"blocks.csv",blocks)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
