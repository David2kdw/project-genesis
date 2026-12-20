"""Independent H4e transform histories and small-chain checks."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import replace
from math import exp,log
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.randomness import stream
from genesis.saddle import coefficients
from .common import read,table
from .saddle import EVENTS,FIRST,library,simulate
from .saddle_exact import times
from .saddle_plan import scenarios,design as original
from .saddle_score import se

OUT = Path("results/discount")
RATES = (.1,.5)


def design():
    cfg = read("configs/discount.json")
    base,candidates = original()
    extras = set(map(tuple,cfg["extras"]))
    cells = [replace(c,n=cfg["n"]) for c in candidates
             if c.lam==0 or (c.case,c.K,c.lam,c.start) in extras]
    if (cfg["n"]%cfg["block"] or tuple(base["laplace"])!=RATES
        or sum(c.lam!=0 for c in cells)!=len(extras)):
        raise ValueError("inconsistent new design")
    return dict(**cfg,bins=base["bins"]),cells


def tiny(tag,p,g,K=5,n=65536):
    rng = stream(7436281358,"discount-check",tag)
    h = .91
    B = p.reset*p.success*(p.same-p.base)*h
    x,c,_ = simulate(rng,p,g,B,K,4,3,1,n,h=h,discount=True)
    z = coefficients(p,g)
    for j,s in enumerate(RATES):
        q = s/(z.D*K**(1./3.))
        for k in (0,1):
            v = times(p,g,K,h,4,3,1-k,discount=q)[2]
            y = np.exp(-q*x[:,k])
            u = c[:,j+1]*exp(-k*q*z.end_log*log(K))
            a = y-u
            yield dict(case=tag,K=K,n=n,scaled=s,q=q,cut=1-k,target=v,
                       raw=y.mean(),raw_se=se(y),raw_z=(y.mean()-v)/se(y),
                       cv=u.mean(),cv_se=se(u),cv_z=u.mean()/se(u),
                       adjusted=a.mean(),adj_se=se(a),adj_z=(a.mean()-v)/se(a))


def block(job):
    cfg,c,i = job
    rng = stream(cfg["seed"],"discount",c.name(),str(i))
    return simulate(rng,c.rule,c.service,c.B,c.K,c.init,c.init,c.cut,cfg["block"],
                    lam=c.lam,bins=cfg["bins"],discount=True)


def run(workers):
    cfg,cells = design()
    library()
    b = cfg["block"]
    start = monotonic()
    tasks = [(cfg,c,i) for c in cells for i in range(0,c.n,b)]
    tasks.sort(key=lambda j:(-j[1].K,j[1].case,j[1].start))
    groups = {c:{} for c in cells}
    with ProcessPoolExecutor(workers) as pp:
        queue = {pp.submit(block,j):j[1:] for j in tasks}
        total = 0
        for j,p in enumerate(as_completed(queue),1):
            c,i = queue[p]
            groups[c][i] = p.result()
            total += groups[c][i][0][:,1].sum()
            if j%64==0:
                print(j,len(tasks),c.name(),total,round(monotonic()-start,1),flush=True)
    out = dict(events=EVENTS,first=FIRST,scaled=RATES)
    for c in cells:
        g = groups[c]
        for key,v in zip(("events","control","first"),zip(*(g[i] for i in sorted(g))),strict=True):
            q = np.concatenate(v)
            if len(q)!=c.n:
                raise ArithmeticError("missing samples")
            if key!="control" and q.max()<2**31:
                q = q.astype(np.int32)
            out[c.name()+"_"+key] = q
    OUT.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(OUT/"paths.npz",**out)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--tiny",action="store_true")
    args = p.parse_args()
    if args.tiny:
        table(OUT/"tiny.csv",[r for a in scenarios(original()[0]) for r in tiny(*a)])
    else:
        run(args.workers)
