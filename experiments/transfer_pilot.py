"""H3b formation-only pilot. Never run the intervention kernel here."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import replace
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.randomness import stream
from genesis.assembly import Scheme
from genesis.traffic import Blind,rates
from .checkpoint import collect,library
from .common import read,table

OUT = Path("results/transfer")


def mechanism(cfg,name):
    p = dict(cfg["base"],**cfg["settings"][name])
    if "favored" in p:
        z = p.pop("favored")
        p["reader_law"] = [z]+[(1-z)/(p["d"]-1)]*(p["d"]-1)
    return Scheme(**p)


def cutoff(m):
    p = replace(m.operation(True),local=0.)
    return Blind().roots(*rates(p))[0]


def summary(a,K):
    """Check the complete, common-offset hypothesis on both actual layers."""
    w,r,route,age,old,now = a.T
    j = (w>=0)&(r>=0)
    active = now.sum()
    matched = j&(r==w)
    complete = now[j].sum()
    has = j&(now>0)
    aligned = now[matched].sum()
    origins = has.sum()
    full = bool(len(a)>0 and active and j.all() and matched.all() and len(set(w))==1)
    now_one = bool(complete and aligned==complete and len(set(w[has]))==1)
    return dict(active=active,old=old.sum(),complete=complete,
                old_complete=old[j].sum(),aligned=aligned,origins=origins,
                old_origins=j.sum(),settings=len(set(w[matched&(now>0)])),
                routes=len(set(route[has])),partial=active-complete,
                dominant=now[has].max(initial=0),both_dominant=max(
                    old[j].max(initial=0),now[j].max(initial=0)),
                any_complete=int(complete>0),many=int(origins>=2),
                one_setting=int(now_one),full=int(full),
                density=active/K,complete_density=complete/K)


def formation(task):
    cfg,name,K,offset = task
    m = mechanism(cfg,name)
    t = [0,cfg["F"],cfg["T"]-1]
    rng = stream(cfg["seed"],"transfer pilot",name,str(K),str(offset))
    records,path = collect(rng,m,K,cfg["F"],cfg["T"],cfg["block"],t)
    low = cutoff(m)
    rows = []
    for j,rec in enumerate(records):
        d = summary(rec,K)
        w = {f"witness_{f}":int(d["full"] and
             d["both_dominant"]<low*K*f<min(d["active"],d["old"]))
             for f in cfg["multipliers"]}
        rows.append(dict(case=name,K=K,history=offset+j,
                         at_freeze=int(path["origins"][j,1]),
                         n_freeze=int(path["active"][j,1]),**d,**w))
    return rows


def main(workers):
    cfg = read("configs/transfer_pilot.json")
    library()
    jobs = [(cfg,name,K,j) for name in cfg["settings"] for K in cfg["K"]
            for j in range(0,cfg["n"],cfg["block"])]
    names = ["burst","fixed","high_favored","many","favored"]
    order = sorted(jobs,key=lambda j:-(j[1] in names))
    start = monotonic()
    results = {}
    with ProcessPoolExecutor(workers) as pp:
        lookup = {pp.submit(formation,t):t[1:] for t in order}
        for i,f in enumerate(as_completed(lookup),1):
            key = lookup[f]
            results[key] = f.result()
            if i%8==0:
                print(i,len(jobs),key,round(monotonic()-start,2),flush=True)
    records = [r for t in jobs for r in results[t[1:]]]
    table(OUT/"pilot.csv",records)
    summaries = []
    for name in cfg["settings"]:
        for K in cfg["K"]:
            q = [r for r in records if r["case"]==name and r["K"]==K]
            if len(q)!=cfg["n"]:
                raise ArithmeticError("incomplete pilot")
            m = {j:np.mean([r[j] for r in q]) for j in q[0] if j not in ("case","K","history")}
            summaries.append(dict(case=name,K=K,n=len(q),**m))
    table(OUT/"pilot_mean.csv",summaries)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    main(p.parse_args().workers)
