"""H3b sampling, with replay by history number and shared effective policies."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic

import numpy as np

from genesis.randomness import stream
from . import checkpoint,assembly,provision
from .transfer import design,gates,mechanism,RAW,OUT,TRACK


def form(cfg,c,i):
    rng = stream(cfg["seed"],"transfer formation",c.name(),str(i))
    m = mechanism(cfg["laws"],c.scenario)
    z,path = checkpoint.collect(rng,m,c.K,cfg["F"],cfg["T"],1,cfg["dates"],maxrows=2048)
    t = np.stack([path[k][0] for k in TRACK],-1)
    if t.max()>=2**31 or t.min()<0 or (t%1!=0).any():
        raise ArithmeticError("checkpoint count overflow")
    return z[0],t.astype(np.int32)


def branches(cfg,c,i,row):
    m = mechanism(cfg["laws"],c.scenario)
    u,x,w,V,representatives = gates(m,row,cfg["arms"])
    a = np.empty((len(cfg["multipliers"]),len(V),len(cfg["checks"]),len(provision.COLUMNS)))
    for j,f in enumerate(cfg["multipliers"]):
        for h,idx in enumerate(representatives):
            if h!=idx:
                a[j,h] = a[j,idx]
                continue
            arm = cfg["arms"][h]
            rng = stream(cfg["seed"],"transfer continuation",c.name(),str(i),str(f),arm)
            access,shuffle = V[h]
            d,_ = provision.simulate(rng,u,c.K*f,1,cfg["checks"],x,w,access,shuffle=shuffle)
            a[j,h] = np.stack([d[k][0] for k in provision.COLUMNS],-1)
    return a,representatives


def sample(job):
    cfg,c,begin = job
    rows,paths,out,owner = [],[],[],[]
    for i in range(begin,begin+cfg["block"]):
        row,path = form(cfg,c,i)
        a,r = branches(cfg,c,i,row)
        rows.append(row.astype(np.int32))
        paths.append(path)
        out.append(a)
        owner.append(r)
    return rows,np.stack(paths),np.stack(out),np.array(owner,dtype=np.int8)


def store(cfg,c,g):
    rows,paths,out,owners = zip(*(g[i] for i in sorted(g)))
    rows = [r for z in rows for r in z]
    t,a,r = (np.concatenate(z) for z in (paths,out,owners))
    if not all(len(z)==cfg["n"] for z in (rows,t,a,r)):
        raise ArithmeticError("missing formation history")
    offsets = np.cumsum([0]+[len(p) for p in rows],dtype=np.int64)
    np.savez_compressed(OUT/"checkpoints"/(c.name()+".npz"),fields=TRACK,dates=cfg["dates"],
                        rows=np.concatenate(rows),offsets=offsets,track=t,representative=r)
    np.savez_compressed(RAW/(c.name()+".npz"),data=a,fields=provision.COLUMNS)


def load(cfg,c):
    with np.load(RAW/(c.name()+".npz"),allow_pickle=False) as f:
        a = f["data"]
        if tuple(f["fields"])!=provision.COLUMNS:
            raise ArithmeticError("wrong output fields")
    if (a.shape!=(cfg["n"],len(cfg["multipliers"]),len(cfg["arms"]),
                  len(cfg["checks"]),len(provision.COLUMNS)) or not np.isfinite(a).all()):
        raise ArithmeticError("wrong sample structure")
    d = {key:a[...,i] for i,key in enumerate(provision.COLUMNS)}
    if (np.any(d["time"]!=cfg["checks"]) or np.any(d["active"]<d["complete"]) or
        np.any(d["origins"]>d["complete"]) or np.any(d["first"]+d["extra"]!=d["active"])):
        raise ArithmeticError("inconsistent continuations")
    return d


def run(workers):
    cfg,cells = design()
    assembly.library()
    checkpoint.library()
    provision.library()
    RAW.mkdir(exist_ok=True,parents=True)
    (OUT/"checkpoints").mkdir(exist_ok=True,parents=True)
    b = cfg["block"]
    jobs = [(cfg,c,i) for c in cells for i in range(0,cfg["n"],b)]
    groups = {c:{} for c in cells}
    order = ["high_favored","strong_local","favored","high","many","weak_local","separate","few"]
    jobs.sort(key=lambda q:(order.index(q[1].scenario),-q[1].K))
    start = monotonic()
    with ProcessPoolExecutor(workers) as pool:
        futures = {pool.submit(sample,t):t[1:] for t in jobs}
        for i,f in enumerate(as_completed(futures),1):
            c,begin = futures[f]
            g = groups[c]
            g[begin] = f.result()
            if len(g)*b==cfg["n"]:
                store(cfg,c,g)
                groups.pop(c)
            if i%16==0 or c not in groups:
                print(i,len(jobs),c.name(),round(monotonic()-start,2),flush=True)
    if groups:
        raise ArithmeticError("incomplete transfer data")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
