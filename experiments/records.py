"""Experiment B1–2. Exact register distributions with numerical extrema."""
from __future__ import annotations

import itertools
import math
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from genesis.randomness import stream
from genesis.records import Register, Rule, first_principles, single_accuracy, single_equilibrium

from .common import read, stats, table


def designs(ref: Rule, grid: dict):
    for values in itertools.product(*grid.values()):
        yield replace(ref, **dict(zip(grid.keys(), values)))


def analytical_single(r: Rule, x: float):
    v = single_accuracy(r,x)
    pos = r.low+r.spread*(r.cue+(1-r.cue)*x)
    neg = r.low+r.spread*r.cue*(1.-x)
    return v*math.log(pos)+(1-v)*math.log(neg)


def check_formula(cfg, base, out):
    single = []
    for r in designs(base, cfg["single"]):
        k = Register(r)
        xe = single_equilibrium(r)
        # Always check endpoints. The theorem controls any positive interior optimum.
        optimum = minimize_scalar(lambda x:-analytical_single(r,x), bounds=(0.,1.),
                                  method="bounded",options={"xatol":1e-12})
        if not optimum.success:
            raise ArithmeticError("failed scalar search")
        xb = max([0.,float(optimum.x),1.], key=lambda z: analytical_single(r,z))
        pe, pb = k.profile(xe), k.profile(xb)
        deviations = [abs(p.accuracy-single_accuracy(r,p.reliance))
                      for p in (pe,pb,k.profile(.2),k.profile(.8))]
        if max(deviations)>1e-9 or pe.selection > 1e-9 or (xe>0 and abs(pe.selection)>1e-9):
            raise ArithmeticError("failed one-bit check")
        if (xe == 0 and xb>1e-6) or (xe>0 and not 0 < xb < xe):
            raise ArithmeticError(f"theorem or optimization error for {r}")
        single.append(dict(**asdict(r), best=xb, equilibrium=xe,
                           excess=xe-xb, growth_best=pb.growth, growth_resident=pe.growth,
                           growth_gap=pb.growth-pe.growth, private=analytical_single(r,0.),
                           max_accuracy_error=max(deviations), gradient_at_resident=pe.selection))
    table(out/"single.csv", single)


def explore(cfg, base, out):
    rows, curves = [], []
    for r in designs(base, cfg["register"]):
        model = Register(r)
        best, fixed, grid = model.optima(cfg["grid_points"])
        for i,p in enumerate(fixed):
            rows.append(dict(**asdict(r), resident_index=i, solutions=len(fixed),
                             equilibrium=p.reliance, best=best.reliance,
                             excess=p.reliance-best.reliance,
                             private=grid[0].growth, copy_only=grid[-1].growth,
                             growth_best=best.growth, growth_resident=p.growth,
                             growth_gap=best.growth-p.growth,
                             archive_accuracy=p.accuracy, max_residual=max(z.residual for z in grid)))
        if r.cue == base.cue and r.switch in (.01,base.switch,.35):
            for p in grid:
                curves.append(dict(**asdict(r), **asdict(p)))
    table(out/"register.csv",rows)
    table(out/"curves.csv",curves)


def check_mc(cfg, base, out):
    rows=[]
    for depth, readout, write, x in itertools.product(
            [1,5,9], ["majority","sample"], ["output","uniform","external"], [.35,.85]):
        r=replace(base,depth=depth,readout=readout,write=write)
        pars=cfg["validation"]
        target=Register(r).profile(x)
        rng=stream(cfg["seed"], "records", str(depth),readout,write,str(x))
        growth,accuracy=first_principles(r,x,rng,**pars)
        for metric, values in [("growth",growth),("accuracy",accuracy)]:
            s=stats(values)
            exact=getattr(target, metric)
            rows.append(dict(**asdict(r), **pars, reliance=x, metric=metric, exact=exact,
                             **s,z=(s["mean"]-exact)/s["mcse"]))
    table(out/"validation.csv",rows)


def main():
    out=Path("results/records")
    cfg=read("configs/records.json")
    base=Rule(**cfg["reference"])
    check_formula(cfg,base,out)
    explore(cfg,base,out)
    check_mc(cfg,base,out)


if __name__=="__main__":
    main()
