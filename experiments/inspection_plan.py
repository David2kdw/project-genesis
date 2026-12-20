"""H4f. Fixed subcritical prisms, rare nominal targets, finite censuses."""
from __future__ import annotations

import csv
from dataclasses import replace
from math import ceil
from pathlib import Path

from genesis.prism import scales
from genesis.traffic import rates
from .common import read,table
from .prism_plan import spec,name,Cell

OUT = Path("results/inspection")


def settings():
    cfg = read("configs/inspection.json")
    x = cfg["setting"]
    for arm in cfg["arms"]:
        yield cfg,arm,name(x,arm["K"],arm["group"])


def design():
    with (OUT/"predictions.csv").open() as f:
        rows = {r["id"]:r for r in csv.DictReader(f)}
    trials = {}
    for cfg,arm,k in settings():
        x,K,n = cfg["setting"],arm["K"],arm["n"]
        q = rows[k]
        t = int(q["base_time"])
        a = scales(x)
        g = replace(a.critical,rule=replace(a.critical.rule,same=float(q["same"])))
        b = rates(g.rule)[1]
        dates = tuple(u*t for u in cfg["units"] if u<=arm["stop"])
        if (n%cfg["block"] or int(q["n"])!=n or int(q["K"])!=K or float(q["setting"])!=x
            or abs(float(q["B"])-.5*b)>1.e-10 or float(q["target"])!=arm["target"]
            or int(q["max_time"])!=dates[-1] or cfg["old"]*t not in dates):
            raise ArithmeticError("design mismatch")
        trials[k] = Cell(g,K,n,t,dates,round(K*g.scalar.theta/6),int(.35*K*g.scalar.theta),
                         (.1,.25,.5),.5*(g.scalar.B/b+2./3.),ceil(K*g.scalar.theta))
    if set(trials)!=set(rows):
        raise ArithmeticError("unexpected rows")
    return cfg,trials,rows


def main():
    data,proof = [],[]
    for cfg,arm,k in settings():
        x,K,group = cfg["setting"],arm["K"],arm["group"]
        v = dict(profiles={group:arm["target"]},digits=cfg["digits"],n=arm["n"],reference=.8)
        q,bounds = spec((v,x,K,group))
        if k!=q["id"] or abs(arm["target"]-q["prediction"])>1.e-8:
            raise ArithmeticError("calibration")
        data.append(dict(**q,cost=K*q["cut"]**2/(2*q["sd"]**2),
                         max_time=arm["stop"]*q["base_time"]))
        proof.append(bounds)
    table(OUT/"predictions.csv",data)
    table(OUT/"brackets.csv",proof)
    design()


if __name__=="__main__":
    main()
