"""H4j. Freeze a mean and two distinct logarithmic coefficients."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
import csv

import numpy as np

from genesis.scheduled import expansion,integral
from genesis.saddle import coefficients
from .parts_plan import design
from .parts_residual import backwards
from .parts_replay import OUT as OLD
from .common import table

OUT = Path("results/scheduled")
LEVELS = (40,80,160,320,480,640,960)
TRIALS = (("again","four"),("again","fifth"),("once","four"),("again","zero"))
GRIDS = (64,128,256,512,1024,2048,4096)
DEGREE = 320
SEED = 785017214
BLOCK = 32
N = 8192
CONTROL_N = 2048


def histories():
    _,candidates,_ = design()
    for family,variant in TRIALS:
        zero = variant=="zero"
        ref = "equal" if zero else variant
        old = next(c for c in candidates if c.family==family and c.variant==ref)
        z = coefficients(old.rule,old.service)
        for m in (80,320,960) if zero else LEVELS:
            for a in ("high","center"):
                c = replace(old,m=m,h=0 if zero else m*old.h//old.m,variant=variant,
                            init=round((.8 if a=="high" else z.theta)*m**3),
                            cut=int(z.theta*m**3/2),units=m*z.D,dates=(),
                            n=CONTROL_N if zero else N)
                yield c,a


def job(param):
    name,variant,gamma,timing,z,old = param
    cost = timing.expense(gamma)
    rec = dict(family=name,variant=variant,gamma=gamma)
    series,temporal = [],[]
    v = cost.slope/cost.rate if cost.rate else 0.
    truth = np.array([integral(v,0.),integral(v)])
    for m in GRIDS:
        u = expansion(cost,bins=m,degree=DEGREE)
        a,b = u.evaluate()
        x,y = u.evaluate(derivative=1)
        series.append(dict(**rec,bins=m,amplitude=v,rate=cost.rate,terms=DEGREE+1,
                           tail=u.tail(),tangent_tail=u.tail(1),max_coeff=u.maxnorms.max(),
                           last=u.maxnorms[-1],negative=int((u.terms<0).sum()),
                           ref_center=u.terms[0,0]-truth[0],ref_high=u.terms[0,1]-truth[1],
                           center=a,center_ds=x,high=b,high_ds=y,center_slope=z.start_log,
                           high_slope=-z.start_log*y,earlier=old,
                           change=a-old if old else None))
    for m,f in ((768,96),(1536,192)):
        back = backwards(timing,gamma,bins=m,freq=f,stop=20)
        temporal.append(dict(**rec,bins=m,freq=f,center=back.initial,high=back.entrance,
                             center_ds=back.center_ds,high_ds=back.entrance_ds,
                             error_center=back.initial-a,error_high=back.entrance-b,
                             error_center_ds=back.center_ds-x,error_high_ds=back.entrance_ds-y))
    return series,temporal,u


def main(workers):
    _,xs,z = design()
    with (OLD/"means.csv").open() as f:
        known = {(q["family"],q["variant"]):float(q["mean"])
                 for q in csv.DictReader(f) if int(q["m"])==6144}
    work = []
    for c in xs:
        if c.m==320 and c.growing:
            w = coefficients(c.rule,c.service)
            work.append((c.family,c.variant,c.h/c.m,z[c.family],w,known[c.family,c.variant]))
        if c.name()=="again_equal_40":
            work.append((c.family,"zero",0.,z[c.family],coefficients(c.rule,c.service),None))
    theory,check,params,tables = [],[],{},{}
    with ProcessPoolExecutor(workers) as pool:
        for x,y,u in pool.map(job,work):
            c = x[-1]
            key = c["family"],c["variant"]
            theory.extend(x)
            check.extend(y)
            print(*key,c["center"],c["high"],c["high_slope"],flush=True)
            params[key] = c
            tables["_".join(key)] = u.terms
    cells = []
    for c,a in histories():
        v = params[c.family,c.variant]
        cells.append(dict(id=c.name()+"_"+a, family=c.family,variant=c.variant,start=a,
                          m=c.m,K=c.K,n=c.n,initial=c.init,cut=c.cut,unit=c.units,
                          mean=v[a],slope=v[a+"_slope"],leading=v[a]*c.units,
                          log_shift=v[a+"_slope"]*np.log(c.K)))
    table(OUT/"resolvents.csv",theory)
    table(OUT/"timecheck.csv",check)
    table(OUT/"forecast.csv",cells)
    np.savez_compressed(OUT/"series.npz",**tables)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    main(p.parse_args().workers)
