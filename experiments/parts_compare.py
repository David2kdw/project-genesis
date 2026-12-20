"""H4g. Independent oscillators for the nonstationary forecasts."""
from __future__ import annotations

import csv
from math import isclose

import numpy as np

from genesis.randomness import stream
from .common import table
from .parts_plan import design,keys,GRIDS,OUT
from .parts_clock import oscillator,grid
from .saddle_score import se


def data(v,s,time,stop):
    x = np.where(v<0,stop,v)
    d = x[:,0]-x[:,1]
    yield dict(measure="mean_capped",target=np.trapezoid(s,time),measured=x[:,0].mean(),
               mcse=se(x[:,0]),fine_minus_coarse=d.mean(),paired_se=se(d))
    for t in (.25,.5,1.,2.,4.,8.):
        p = (x>t).astype(float)
        diff = p[:,0]-p[:,1]
        yield dict(measure=f"after_{t:g}",target=np.interp(t,time,s),measured=p[:,0].mean(),
                   mcse=se(p[:,0]),fine_minus_coarse=diff.mean(),paired_se=se(diff))


def run():
    cfg,trials,scales = design()
    lookup,costs = keys(trials,scales)
    ids = sorted({lookup[c.name(),k] for c in trials for k in ("theory","linear")})
    params = cfg["clock"]
    n,freq,stop = params["n"],round(1./params["step"]),params["stop"]
    rows,archive = [],dict(columns=["fine","coarse"])
    with (OUT/"numerics.csv").open() as f:
        targets = {int(q["clock"]):q for q in csv.DictReader(f) if int(q["m"])==GRIDS[-1][0]}
    for j in ids:
        cost = costs[j]
        t,s,res = grid(cost,*GRIDS[-1],stop=stop)
        if not isclose(float(targets[j]["one"]),s[GRIDS[-1][1]],abs_tol=1.e-9):
            raise ArithmeticError("numerical clock mismatch")
        v = oscillator(stream(params["seed"],"parts-clock",str(j)),cost,n,freq,stop)
        archive[f"clock_{j}"] = v
        for q in data(v,s,t,stop):
            diff = q["measured"]-q["target"]
            rows.append(dict(clock=j,n=n,freq=freq,cap=stop,
                             censored=(v[:,0]<0).sum(),coarse_censored=(v[:,1]<0).sum(),
                             **q,diff=diff,z=diff/q["mcse"] if q["mcse"] else None))
        print(j,"oscillator pairs",n,flush=True)
    table(OUT/"oscillator.csv",rows)
    np.savez_compressed(OUT/"oscillator.npz",**archive)


if __name__=="__main__":
    run()
