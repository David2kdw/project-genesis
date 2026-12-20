"""H2e tests at new settings. Save each prediction before draws."""
from __future__ import annotations

import argparse
from math import log

from genesis.audience import Audience
from genesis.traffic import Blind
from genesis.conventions import Convention
from .audience_plan import Cell
from .common import read,table
from .induction import OUT,forecasts


def cases():
    cfg = read("configs/induction.json")
    cells = []
    for p in cfg["systems"]:
        op = Convention(**{k:p[k] for k in ("d","same","setting","reset","success")},
                        local=0.,change=0.)
        for side in ("positive","negative"):
            m = Audience(op,p["k"],p["visibility"],p[side],Blind(p["retry"]))
            c = m.constants()
            width = 1/log(c["r"]) if m.delta>0. else 1/abs(c["C"])
            times = tuple(round(t*width) for t in cfg["lengths"])
            if len(times)!=len(set(times)) or min(times)<2:
                raise ArithmeticError("repeated or invalid forecast time")
            for K in cfg["capacities"]:
                cells.append(Cell(m,K,cfg["n"],times,times))
    if cfg["n"]%cfg["block"]:
        raise ArithmeticError("short final block")
    return cfg,cells


def plan(workers):
    order = [(cell,t,obs) for cell in cases()[1] for t in cell.checks for obs in ("ticket","people")]
    jobs = [(c.model,t,c.K,obs) for c,t,obs in order]
    for (c,t,obs),v in zip(order,forecasts(workers,jobs)):
        yield dict(case=c.name(),k=c.model.k,K=c.K,replicates=c.n,T=t,obs=obs,
                   direction=c.direction,**v)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    table(OUT/"predictions.csv",plan(p.parse_args().workers))
