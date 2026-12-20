"""H4i. Controls for the time-varying read-cost experiment and error decomposition."""
from __future__ import annotations

from collections import defaultdict
import csv
from math import hypot,log

import numpy as np

from genesis.saddle import coefficients
from .common import table
from .parts_plan import design
from .parts_replay import COUNT,INPUT,OUT,KINDS
from .saddle_score import se


def effects(hits,control):
    n = len(hits)
    x,y = hits.T
    if (hits.shape!=(n,2) or control.shape!=(n,) or np.any(y<x) or np.any(x<=0)
            or not np.isfinite(control).all()):
        raise ValueError("invalid clock records")
    w = x-control
    return dict(n=n,raw=x.mean(),raw_se=se(x),control=control.mean(),control_se=se(control),
                control_z=control.mean()/se(control),adjusted=w.mean(),mcse=se(w),
                gain=(se(x)/se(w))**2,extinction=y.mean(),tail=(y-x).mean(),tail_se=se(y-x))


def cell(c,old,new,means):
    f = means[c.family,c.variant]
    co = coefficients(c.rule,c.service)
    lead = float(f["mean"])*c.units
    refinement = float(f["change"])*c.units
    d = dict(id=c.name(),family=c.family,variant=c.variant,m=c.m,K=c.K,unit=c.units)
    r,s = (effects(old[c.name()+"_hits"],new["replay_"+c.name()+"_control"]),
           effects(new["scheduled_"+c.name()+"_hits"],new["scheduled_"+c.name()+"_control"]))
    if r["n"]!=c.n or s["n"]!=COUNT:
        raise ArithmeticError("history counts")
    controls = [dict(**d,kind=kind,**value) for kind,value in zip(KINDS,(r,s),strict=True)]
    delta = {"full":(r["adjusted"]-lead,r["mcse"]),
             "scheduled":(s["adjusted"]-lead,s["mcse"]),
             "difference":(r["adjusted"]-s["adjusted"],hypot(r["mcse"],s["mcse"]))}
    rows = []
    for key,(x,e) in delta.items():
        alpha = co.start_log if key!="difference" else 0.
        rows.append(dict(**d,component=key,leading=lead,refinement=refinement if alpha else 0.,
                         gap=x,mcse=e,scaled=x/c.units,scaled_se=e/c.units,z=x/e,
                         coefficient=alpha,residual=x-alpha*log(c.K)))
    return controls,rows


def slopes(groups):
    for (f,v,component),rows in groups.items():
        rows = sorted(rows,key=lambda r:r["m"])
        if [r["m"] for r in rows]!=[20,40,80,160,320]:
            raise ValueError("unexpected sizes")
        for i,j in [(1,5),(0,2),(1,3),(2,4),(3,5)]:
            a = rows[i:j]
            target = a[0]["coefficient"]
            t,x,e,r = np.array([[log(z["K"]),z["gap"],z["mcse"],z["refinement"]] for z in a]).T
            w = (t-t.mean())/np.sum((t-t.mean())**2)
            estimate = w@x
            uncertainty = np.linalg.norm(w*e)
            yield dict(family=f,variant=v,component=component,start=a[0]["m"],end=a[-1]["m"],
                       count=len(a),slope=estimate,mcse=uncertainty,prediction=target,
                       offset=estimate-target,z=(estimate-target)/uncertainty,
                       change_if_previous_grid=w@r,intercept=x.mean()-estimate*t.mean())


def main():
    _,cells,_ = design()
    with (OUT/"means.csv").open() as f:
        means = {(r["family"],r["variant"]):r for r in csv.DictReader(f) if int(r["m"])==6144}
    groups = defaultdict(list)
    terms,comparisons = [],[]
    with (np.load(INPUT/"paths.npz",allow_pickle=False) as old,
          np.load(OUT/"controls.npz",allow_pickle=False) as new):
        for c in cells:
            if c.growing:
                controls,rows = cell(c,old,new,means)
                terms.extend(controls)
                comparisons.extend(rows)
                for x in rows:
                    groups[c.family,c.variant,x["component"]].append(x)
    table(OUT/"precision.csv",terms)
    table(OUT/"gaps.csv",comparisons)
    table(OUT/"slopes.csv",slopes(groups))


if __name__=="__main__":
    main()
