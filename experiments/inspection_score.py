"""H4f. Finite inventory estimates from the same underlying lifetimes."""
from __future__ import annotations

from dataclasses import asdict
from math import exp

import numpy as np

from genesis.inventory import Inventory
from .common import table
from .critical_graphs import EVENTS,FIRST
from .critical_sample import FIELDS
from .critical_score import events,load
from .establish import wilson
from .inspection_plan import design,OUT


def analyze(cfg,tag,c,q,t):
    unit = c.units
    end = t[:,1]
    sample = Inventory(end,c.times[-1])
    old = cfg["old"]*unit
    long = sample.alive(old)
    profiles = {"activity":{},"fading":{"decay":unit},"record":{"trace":cfg["trace"]*unit}}
    base = dict(id=tag,K=c.K,n=c.n,t=unit,age=old,target=q["target"])
    low,high = wilson(long.sum(),sample.n)
    p = []
    times = []
    cumulative = c.n
    final = None
    for H in c.times:
        alive = sample.alive(H)
        hit = alive.sum()
        lo,hi = wilson(hit,c.n)
        times.append(dict(**base,units=H//unit,H=H,count=hit,rate=alive.mean(),lo=lo,hi=hi,
                          new_losses=cumulative-hit,
                          clear=((t[:,0]<0)|(t[:,0]>H)).sum(),
                          entry=((t[:,5]>=0)&(t[:,5]<=H)).sum(),
                          post_entry=((t[:,5]>=0)&(end>t[:,5])&(end<=H)).sum()))
        cumulative = hit
        for observer,args in profiles.items():
            a = sample.census(H,old,**args)
            if observer=="activity":
                final = a
            point = dict(**base,observer=observer,units=H//unit,H=H,final=int(H==c.times[-1]),
                        **asdict(a),detection=a.exposure/H,lower=sample.old_lower(H,old)
                         if observer=="activity" else None)
            for b in cfg["births"]:
                point["poisson_"+str(b)] = a.chance(b,H)
            p.append(point)
    r = dict(**base,H=c.times[-1],cost=q["cost"],exponential=exp(-float(q["cost"])),
             formula=q["prediction"],linear=q["linear"],count=long.sum(),incidence=long.mean(),
             lo=low,hi=high,median=np.median(np.where(end<0,c.times[-1]+1,end))
             if (end>0).sum()>c.n/2 else None,censored=(end<0).sum(),
             updates=np.where(end<0,c.times[-1],end).sum(),
             observed=final.fraction_old,mcse=final.old_se,
             old_lower=sample.old_lower(c.times[-1],old),
             exposure=final.exposure,exposure_se=final.exposure_se)
    for observer,args in profiles.items():
        h = sample.half(old,**args)
        r["half_"+observer] = h
        r["units_"+observer] = h/unit if h is not None else None
    return r,times,p


def main():
    cfg,cells,index = design()
    summary,incidence,census,history = [],[],[],[]
    with np.load(OUT/"paths.npz",allow_pickle=False) as path:
        if tuple(path["events"])!=EVENTS or tuple(path["first_fields"])!=FIRST:
            raise ValueError("unexpected observation fields")
        for tag,c in cells.items():
            data = {c.name()+"_"+key:path[tag+"_"+key] for key in (*FIELDS,"observed")}
            x,t,s = load(c,data)
            for j,row in enumerate(events(c,t,s)):
                if j==4:
                    row["event"] = "half"
                history.append(dict(id=tag,**row))
            a,b,d = analyze(cfg,tag,c,index[tag],t)
            summary.append(a)
            incidence.extend(b)
            census.extend(d)
    table(OUT/"summary.csv",summary)
    table(OUT/"incidence.csv",incidence)
    table(OUT/"census.csv",census)
    table(OUT/"events.csv",history)


if __name__=="__main__":
    main()
