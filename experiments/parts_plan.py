"""H4g. Multiclass scenarios and cost curves before microscopic experiments."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict,dataclass
from math import inf
from pathlib import Path

import numpy as np

from genesis.conventions import Convention
from genesis.parts import accumulation,balanced,Cost
from genesis.passage_law import integral
from genesis.traffic import Blind
from .common import table,read
from .parts_clock import grid,library

OUT = Path("results/parts")
RAW = Path("runs/parts")
GRIDS = ((160,120),(512,320),(1536,640))
METHODS = ("theory","fixed","proxy","stationary","linear","lag")


@dataclass(frozen=True)
class Trial:
    family: str
    variant: str
    m: int
    h: int
    n: int
    rule: Convention
    service: Blind
    units: float
    dates: tuple[int,...]
    init: int
    cut: int

    @property
    def K(self):
        return self.m**3

    def name(self):
        return f"{self.family}_{self.variant}_{self.m}"

    @property
    def growing(self):
        return self.variant in ("fifth","equal","four")


def design():
    cfg = read("configs/parts.json")
    if cfg["n"]%cfg["block"]:
        raise ValueError("incomplete last block")
    q = Convention(**cfg["rule"],same=.95,local=0.,change=0.)
    trials = []
    constants = {}
    for family,case in cfg["families"].items():
        g = Blind(case["retry"])
        z = accumulation(q,g)
        constants[family] = z
        for m in cfg["m"]:
            K = m**3
            scale = z.D*m
            sizes = dict(fixed2=2,fixed12=12,fifth=m//5,equal=m,four=4*m)
            if m%5 or K>1<<27:
                raise ValueError("unsupported cube root")
            for variant in case["series"]:
                h = sizes[variant]
                p = balanced(q,g,h)
                dates = tuple(round(t*scale) for t in cfg["times"])
                trials.append(Trial(family,variant,m,h,cfg["n"],p,g,scale,dates,
                                   round(K*z.theta),int(K*z.theta/2)))
    return cfg,trials,constants


def keys(trials,constants):
    assignments,costs = {},{}
    for c in trials:
        z = constants[c.family]
        a = c.h/c.m
        options = (z.expense(a if c.growing else 0.),Cost(0.),z.expense(a),
                   z.expense(a,stationary=True),z.expense(inf),z.lag_cost(c.h,c.m))
        for method,q in zip(METHODS,options):
            if c.growing and method=="lag":
                continue
            if q not in costs:
                costs[q] = len(costs)
            assignments[c.name(),method] = costs[q]
    return assignments,list(costs)


def one_job(job):
    key,c = job
    data = []
    cols = ("mean","variance","lap1","lap2")
    reference = integral(-c.offset,0.) if c.slope==0. and c.offset<=4. else None
    for m,freq in GRIDS:
        t,s,y = grid(c,m,freq)
        if y["terminal"]>1.e-8 or y["most_negative"]< -1.e-7 or y["increase"]>1.e-8:
            raise ArithmeticError(f"grid check for {key} {c} at {m} {y}")
        prob = np.interp([.25,.5,1.,2.,4.,8.],t,s)
        y.update({k:v for k,v in zip(("quarter","half","one","two","four","eight"),prob)})
        data.append(dict(clock=key,**asdict(c),**y,reference=reference,
                         abs_error=abs(y["mean"]-reference) if reference else None))
    # Retain samples of the finest CDF on its own time grid for forecasts.
    return data,t,s,dict(clock=key,**{k:y[k] for k in cols})


def parameters(c,z):
    return dict(id=c.name(),family=c.family,variant=c.variant,m=c.m,K=c.K,h=c.h,n=c.n,
                gamma=c.h/c.m,init=c.init,cut=c.cut,units=c.units,same=c.rule.same,
                **asdict(z),main=int(c.variant in ("equal","four") and c.m>=160))


def run(workers):
    cfg,cells,z = design()
    lookup,costs = keys(cells,z)
    table(OUT/"inputs.csv",[parameters(c,z[c.family]) for c in cells])
    print(len(cells),"scenarios,",len(costs),"distinct clocks",flush=True)
    library()
    with ProcessPoolExecutor(workers) as pp:
        curves = []
        for i,v in enumerate(pp.map(one_job,enumerate(costs))):
            curves.append(v)
            print(i+1,len(costs),round(v[3]["mean"],6),flush=True)
    table(OUT/"numerics.csv",[r for y in curves for r in y[0]])
    checkpoints,predictions = [],[]
    for c in cells:
        factors = z[c.family]
        for method in METHODS:
            if (c.name(),method) not in lookup:
                continue
            j = lookup[c.name(),method]
            _,t,s,y = curves[j]
            predictions.append(dict(id=c.name(),method=method,**y))
            for u,date in zip(cfg["times"],c.dates):
                scaled = date/c.units
                checkpoints.append(dict(id=c.name(),method=method,clock=j,units=u,date=date,
                                        scaled=scaled,survival=np.interp(scaled,t,s),
                                        departure=costs[j].at(scaled)/factors.C))
    table(OUT/"forecast.csv",predictions)
    table(OUT/"checkpoints.csv",checkpoints)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
