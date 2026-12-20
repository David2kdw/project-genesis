"""D1a. Recompute shared-clock trajectory summaries, logging all exclusions."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from .common import table
from .paths import Unusable,Track,aligned,arclength,length,scores,separation
from .pigeons import PATH,filenames,manifest,verify

OUT = Path("results/flights")
TRIMS = {
    (250,200): [("main",5),("dense",1),("coarse",10)],
    (800,200): [("late",5)],
    (100,100): [("broad",5)],
}
CUT = {"mean250":("mean_m",250),"all":("max_m",float("inf")),
       "max250":("max_m",250),"max150":("max_m",150)}


def process(job):
    path,items = job
    rows = []
    routes = {}
    with ZipFile(path) as z:
        for r,members in items:
            tracks = []
            failure = ""
            if not members:
                failure = "unlisted"
            elif None in members:
                failure = "file"
            else:
                try:
                    tracks = [Track.parse(z.read(v)) for v in members]
                except Unusable as e:
                    failure = str(e)
            for trim,scales in TRIMS.items():
                reason = failure
                mean,maximum = "",""
                if not failure:
                    try:
                        data = [x.trim(*trim) for x in tracks]
                        mean,maximum = separation(data)
                        reason = "ok"
                    except Unusable as e:
                        reason = str(e)
                for spec,stride in scales:
                    values = dict(individual="",center="",delta2="",cancellation="")
                    if reason=="ok":
                        paths = aligned(data,stride)
                        values = scores(paths)
                        if spec=="main" and r.trial==12:
                            center = paths.mean(axis=0)
                            routes[r.arm,r.block,r.unit] = (
                                arclength(center),length(center),r.subjects)
                    rows.append(dict(arm=r.arm,unit=r.unit,block=r.block,trial=r.trial,
                                     subjects=len(members),files=sum(x is not None for x in members),
                                     spec=spec,status=reason,mean_m=mean,max_m=maximum,**values))
    return rows,routes


def compute(path,workers):
    verify(path)
    with ZipFile(path) as z:
        plan = manifest(z)
        ids = filenames(z,plan)
    groups = [(r,[ids.get(k) for k in r.keys()]) for r in plan]
    jobs = [(path,groups[i:i+20]) for i in range(0,len(groups),20)]
    all_rows,routes = [],{}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i,(rows,seg) in enumerate(pool.map(process,jobs),1):
            all_rows.extend(rows)
            routes.update(seg)
            if i%15==0:
                print(i,len(jobs),"flight batches",flush=True)
    return all_rows,routes


def eligible(r,rule):
    key,limit = CUT[rule]
    return r["status"]=="ok" and float(r[key])<=limit


def write_measures(rows):
    """Record per-release aggregate properties, no individual position data."""
    table(OUT/"measures.csv",rows)
    counts = []
    for arm in ("chain","pair","solo"):
        for block in range(1,6):
            for spec,_ in sum(TRIMS.values(),[]):
                part = [r for r in rows if r["arm"]==arm and r["block"]==block and r["spec"]==spec]
                from collections import Counter
                tally = Counter(r["status"] for r in part)
                statuses = ["unlisted","file","malformed","clock","order","arrival","departure",
                            "gap","range","speed","overlap","ok"]
                assert set(tally)<=set(statuses) and len(part)==120
                counts.append(dict(arm=arm,block=block,spec=spec,**{s:tally[s] for s in statuses},
                                   **{s:sum(eligible(r,s) for r in part) for s in CUT}))
    table(OUT/"audit.csv",counts)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--path",type=Path,default=PATH)
    p.add_argument("--workers",type=int,default=1)
    args = p.parse_args()
    rows,routes = compute(args.path,args.workers)
    write_measures(rows)
    from .flight_shape import report
    from .flight_summary import summarize
    report(rows,routes,OUT,eligible,CUT)
    import csv
    with (OUT/"measures.csv").open(encoding="utf8") as f:
        summarize(list(csv.DictReader(f)))
