"""F5e. Independent residual measurements after the original grid comparison."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
from time import monotonic

from genesis.randomness import stream
from .common import read, table
from .exchange_runs import OUT
from .residual import estimate, second, numerical, lib

CONFIG = "configs/residual.json"
BLOCK = 128
FIELDS = ("naive","analytic","matched")


def design(cfg):
    for e in cfg["eta"]:
        for op in cfg["openings"]:
            for level,(dt,step,growth,cut,n) in cfg["levels"].items():
                if level in ("early","late") and e not in cfg["cutoff_eta"]:
                    continue
                if level=="underresolved" and e not in cfg["stress_eta"]:
                    continue
                yield (cfg["seed"],float(e),op,level,min(dt,step/e),growth,cut,n)


def draw(job):
    (seed,eta,op,level,step,growth,cut,n),offset = job
    rng = stream(seed,"second coefficient",str(eta),op,level,str(offset))
    count = min(n-offset,BLOCK)
    result = estimate(rng,eta,op,count,step,growth,cut)
    row = dict(eta=eta,opening=op,level=level,offset=offset,n=count)
    for name,x in zip(FIELDS,result[:3],strict=True):
        row[name] = x.sum()
        row[name+"2"] = x@x
    row["steps"] = int(result[3].sum())
    return row


def aggregate(cfg, blocks):
    groups = defaultdict(list)
    for r in blocks:
        groups[r["eta"],r["opening"],r["level"]].append(r)
    value = numerical()
    for _,e,op,level,step,growth,cut,n in design(cfg):
        xs = groups[e,op,level]
        if sorted(x["offset"] for x in xs)!=list(range(0,n,BLOCK)) or sum(x["n"] for x in xs)!=n:
            raise ValueError("block structure")
        def avg(k):
            return sum(x[k] for x in xs)/n
        row = dict(eta=e,opening=op,level=level,n=n,dt=step,growth=growth,
                   start=cut/max(1.,e),limit=second(),integral=value)
        for name in FIELDS:
            mu = avg(name)
            sd = sqrt((avg(name+"2")-mu**2)*n/(n-1))
            row[name],row["sd_"+name],row["se_"+name] = mu,sd,sd/sqrt(n)
        yield dict(**row,steps=avg("steps"),reference_shift=row["analytic"]-row["matched"],
                   difference=row["matched"]-row["limit"])


def run(workers):
    lib()
    cfg = read(CONFIG)
    jobs = [(spec,i) for spec in design(cfg) for i in range(0,spec[-1],BLOCK)]
    jobs.sort(key=lambda j:j[0][4])
    start = monotonic()
    blocks = []
    with ProcessPoolExecutor(workers) as pool:
        for i,row in enumerate(pool.map(draw,jobs),1):
            blocks.append(row)
            if i%128==0 or i==len(jobs):
                print(i,len(jobs),round(monotonic()-start,1),flush=True)
    table(OUT/"residual.csv",aggregate(cfg,blocks))
    table(OUT/"residual_blocks.csv",blocks)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
