"""Freeze three lifetime estimates and two full time profiles before F5d draws."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
from time import monotonic

import numpy as np

from genesis.randomness import stream
from .common import table
from .crossover import design, OUT, profile
from .exchange import library, samples

BLOCK = 256


def draw(job):
    cfg, spec, offset = job
    name,law,start,_ = spec
    rng = stream(cfg["seed"],"crossover forecast",name,str(offset))
    n = min(BLOCK,cfg["forecast_trials"]-offset)
    return samples(rng,law,start,n,cfg["dt"],start=cfg["cut"],growth=cfg["growth"],
                   checks=cfg["profiles"])


def record(cfg, spec, samples):
    name,law,start,ratio = spec
    data,x = (np.concatenate(a) for a in zip(*samples))
    n = cfg["forecast_trials"]
    if len(x)!=n:
        raise ArithmeticError("short sample")
    entrance = isinstance(start,str)
    total = np.inf if entrance else sum(start)
    base = law.scalar(total)
    t,estimate = data[:,2],data[:,3]+base
    paired = t-estimate
    stats = dict(key=name,n=n,eta=law.eta,v=law.v,c=law.c,b=law.b,writer_scale=ratio,
                 first=start if entrance else start[0],second="" if entrance else start[1],
                 baseline=base,direct=t.mean(),se_t=t.std(ddof=1)/sqrt(n),
                 mean=estimate.mean(),se=estimate.std(ddof=1)/sqrt(n),
                 paired=paired.mean(),se_pair=paired.std(ddof=1)/sqrt(n))
    rows = [dict(key=name,**r) for r in
            profile(cfg["profiles"],x.sum(axis=2),ratio*(x[:,:,0]-x[:,:,1]))]
    return stats,rows


def run(workers):
    library()
    cfg, cases = design()
    specs = {}
    forecasts = []
    for cell in cases:
        scalar, items = cell.forecasts()
        forecasts.append(dict(**cell.descriptors(),scalar=scalar,
                              joint=items[0][0],adjusted=items[1][0]))
        for spec in items:
            if specs.setdefault(spec[0],spec)!=spec:
                raise ArithmeticError("mismatched shared forecast")
    start = monotonic()
    jobs = [(cfg,spec,offset) for spec in specs.values()
            for offset in range(0,cfg["forecast_trials"],BLOCK)]
    group = []
    estimates,profiles = [],[]
    with ProcessPoolExecutor(workers) as pool:
        for i,(job,data) in enumerate(zip(jobs,pool.map(draw,jobs),strict=True)):
            group.append(data)
            if job[-1]+BLOCK>=cfg["forecast_trials"]:
                row, traces = record(cfg,job[1],group)
                estimates.append(row)
                profiles.extend(traces)
                group.clear()
                print(i+1,len(jobs),job[1][0],round(monotonic()-start,1),flush=True)
    if group or len(estimates)!=len(specs):
        raise ArithmeticError("unexpected forecast count")
    table(OUT/"forecast.csv",forecasts)
    table(OUT/"sde.csv",estimates)
    table(OUT/"profiles.csv",profiles)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
