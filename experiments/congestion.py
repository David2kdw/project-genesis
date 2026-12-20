"""G4a. Combined routing and continuing losses. Clock and amplitude ablations."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import partial
from math import ceil,expm1,floor,log
from pathlib import Path
from time import monotonic

import numpy as np

from genesis.assembly import Scheme
from genesis.crowding import services
from genesis.crowdclock import clocks
from genesis.passage import Window
from genesis.recovery import Retention
from .assembly_panel import Cell,WEIGHT
from .assembly_sample import sample
from .common import table,read
from .crowd_panel import CONFIG as BASE, design as old
from .crowd_vertical import library,verticals


OUT = Path("results/congestion")
HISTORY = "fragile"
CONFIG = Path("configs/congestion.json")
METHODS = ("ignore","shift","amplitude","both")


def design():
    cfg = read(CONFIG)
    baseline = read(BASE)["baseline"]
    cells = [c for c in old()[1] if c.case==HISTORY]
    for case,(delta,change) in cfg["cases"].items():
        p = Scheme(**(baseline|change))
        root = Retention(p,1.-delta).perron()[0]
        for power in cfg["power"]:
            if power%2:
                raise ValueError("need square capacities")
            H = 2**(power//2)
            date = floor(log(H)/log(root))
            cap = ceil(log(4*H)/log(root))+max(600,ceil(20/log(root)))
            cells.append(Cell(case,replace(p,loss=H*delta),"collision",power,cfg["sample"],
                              date,cap,case+"_"+str(power),True))
    return cfg,cells


def fields(c,method):
    return c.fields()|dict(method=method,scope="retrospective" if c.case==HISTORY else "new")


def forecast(args):
    cfg,cells,use_loss = args
    p = replace(cells[0].rule,loss=0.)
    keep = 1-cells[0].rule.loss/cells[0].H
    if any(abs(keep-1+c.rule.loss/c.H)>1.e-15 or replace(c.rule,loss=0.)!=p for c in cells):
        raise ValueError("grouping distinct retention laws")
    rho = p.perron()[0]
    sigma = Retention(p,keep).perron()[0]
    methods = dict(amplitude=rho,both=sigma) if use_loss else dict(ignore=rho,shift=sigma)
    retain = keep if use_loss else 1.
    start = monotonic()
    f = services(p,cfg["depth"],retain=retain)["collision"]
    mean,var = f.amplitudes().sum(1)
    rate = f.rates().sum(1)
    chance = -expm1(-rate.mean())
    shape = f.shares(.09,38.,92.)
    other = f.shares(.18,29.,64.)
    refine = max(abs(x-other[k]) for k,x in shape.items())
    if (max(refine,abs(shape["partition_total"]-chance),abs(shape["route_total"]-chance))>1.e-7
            or rate[1]-rate[0]>1.e-10):
        raise ArithmeticError("inspect integrals and depth")
    timing = clocks(p,[c.H for c in cells],depth=cfg["depth"],window=Window(**cfg["fourier"]),
                    methods=("collision",),joint=partial(verticals,collision_only=True),
                    retain=retain,time_roots=methods,lowest=cfg["lowest"],highest=cfg["highest"])
    rows,curves = [],[]
    for method,root in methods.items():
        log_scale = np.array([c.date*log(root)-log(c.H) for c in cells])
        tilt = np.exp(-f.transforms(log(WEIGHT)+log_scale)[:,0].sum(axis=0))
        for i,c in enumerate(cells):
            rows.append(dict(**fields(c,method),retention=retain,actual=keep,rho=rho,sigma=sigma,
                        clock=root,rate=rate.mean(),establish=chance,max_establish=-expm1(-rate[1]),
                        amplitude=mean,variance=var,distinct=shape["distinct"],tilt=tilt[i],
                        correction=refine,schedule=f.budget()))
            x = timing["collision",(c.H,method)]
            for j,lo in enumerate(x["lower"]):
                if j>c.cap:
                    break
                curves.append(dict(cell=c.name,method=method,time=j,lower=lo,upper=x["upper"][j],
                                   inverted=int(x["covered"][j]),taylor=x["initial"][j],
                                   schedule=x["schedule"][j]))
    print(cells[0].name,use_loss,len(curves),round(monotonic()-start,2),flush=True)
    return rows,curves


def run(workers):
    cfg,cells = design()
    groups = defaultdict(list)
    for c in cells:
        groups[c.case,c.rule.loss/c.H].append(c)
    library()
    with ProcessPoolExecutor(workers) as pool:
        parts = list(pool.map(forecast,[(cfg,g,x) for g in groups.values() for x in (True,False)]))
    for j,key in enumerate(("predictions","calendar")):
        table(OUT/(key+".csv"),(row for p in parts for row in p[j]))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action",choices=("forecast","sample"))
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    if args.action=="forecast":
        run(args.workers)
    else:
        cfg,cells = design()
        sample(args.workers,cfg,[c for c in cells if c.case!=HISTORY],OUT,"G4a combined")
