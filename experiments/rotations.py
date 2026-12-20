"""C4b. Rotate intact groups for the nominal 25 pc sample."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from genesis.grouping import Partition
from . import cns5,sky
from .common import table

OUT = sky.OUT
LINKS = (.1,.03)
DRAWS = 1999


def prepare(path):
    global _partitions
    p = sky.samples(cns5.verify(path.read_bytes()))["all"]
    _partitions = {a:Partition.build(p,a) for a in LINKS}


def run(job):
    link,start,stop = job
    part = _partitions[link]
    rows = []
    for trial in range(start,stop):
        seed = 13900000+LINKS.index(link)*10000+trial
        x,tries,extra = part.rotate(np.random.default_rng(seed))
        radius_error,length_error = part.check(x)
        m,_,_ = sky.measure("all","rotation",seed,trial,x)
        rows.append(dict(link=link,groups=part.count,tries=tries,extra=extra,
                         radius_error=radius_error,length_error=length_error,**m))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    prepare(args.path)
    observed,_,_ = sky.measure("all","observed",None,0,_partitions[.1].points)
    checks = []
    for link,p in _partitions.items():
        b = p.bounds()
        w = np.bincount(p.labels)
        for j,stat in enumerate(("r50","r90")):
            row = dict(link=link,groups=p.count,multiple=sum(w>1),largest=max(w),
                       edges=len(p.pairs),max_radius=b["max_radius"],stat=stat,
                       lower=b["lower"][j],observed=observed[stat],
                       centroid=b["centroid"][j],upper=b["upper"][j])
            print(row,flush=True)
            assert row["lower"]-1e-12<=row["observed"]<=row["upper"]+1e-12
            checks.append(row)
    table(OUT/"bounds.csv",checks)

    jobs = [(a,i,min(i+8,DRAWS+1)) for a in LINKS for i in range(1,DRAWS+1,8)]
    simulations = []
    with ProcessPoolExecutor(max_workers=args.workers,initializer=prepare,initargs=(args.path,)) as pool:
        for i,rows in enumerate(pool.map(run,jobs)):
            simulations.extend(rows)
            if i%100==0:
                print(i,len(jobs),flush=True)
    table(OUT/"rotations.csv",simulations)
    output = []
    for link in LINKS:
        draws = [r for r in simulations if r["link"]==link]
        for metric in sky.METRICS:
            a = observed[metric]
            vals = np.array([r[metric] for r in draws])
            rank = (1+sum(vals>=a))/(1+len(vals)) if metric=="r50" else ""
            form = dict(link=link,draws=len(draws),proposals=sum(r["tries"] for r in draws),
                        new_edges=sum(r["extra"] for r in draws),
                        radius_error=max(r["radius_error"] for r in draws),
                        length_error=max(r["length_error"] for r in draws),
                        metric=metric,rank_tail=rank,**sky.summarise([a],vals))
            if metric=="r50":
                print(form,flush=True)
            output.append(form)
    table(OUT/"conditional.csv",output)


if __name__=="__main__":
    main()
