"""Compare H4j discrete means and level/slope corrections to frozen values."""
from __future__ import annotations

from collections import defaultdict
import csv
from math import hypot,log

import numpy as np

from .common import table
from .parts_offsets import effects,OUT as RESIDUAL
from .scheduled_plan import OUT


def load(folder,name):
    with (folder/f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def estimate(r,h,u):
    y = effects(h,u)
    if y["n"]!=int(r["n"]):
        raise ArithmeticError("wrong number of histories")
    gap = y["adjusted"]-float(r["leading"])
    return dict(**r,**{k:v for k,v in y.items() if k!="n"},gap=gap,
                residual=gap-float(r["log_shift"]),scaled=gap/float(r["unit"]))


def line(vals,old):
    t,g,e = np.array([[log(int(r["K"])),r["gap"],r["mcse"]] for r in vals]).T
    weights = (t-t.mean())/np.sum((t-t.mean())**2)
    b = float(vals[0]["slope"])
    y,err = weights@g,np.linalg.norm(weights*e)
    return dict(family=vals[0]["family"],variant=vals[0]["variant"],start=vals[0]["start"],
                count=len(vals),lower=vals[0]["m"],upper=vals[-1]["m"],
                expected=b,slope=y,mcse=err,intercept=g.mean()-y*t.mean(),
                offset=y-b,z=(y-b)/err,z_constant=y/err,
                previous=old[0] if old else None,previous_mcse=old[1] if old else None,
                delta=(y-old[0]) if old else None,delta_z=(y-old[0])/hypot(err,old[1]) if old else None)


def regressions(key,rows,prior):
    rows = sorted(rows,key=lambda r:int(r["m"]))
    if len(rows)>4:
        yield line(rows[:4],prior.get(key))
        yield line(rows[-4:],None)
    yield line(rows,None)
    for k in range(len(rows)-1):
        yield line(rows[k:k+2],None)


def main():
    frozen = load(OUT,"forecast")
    previous = {(r["family"],r["variant"],"center"):(float(r["slope"]),float(r["mcse"]))
                for r in load(RESIDUAL,"slopes") if r["component"]=="scheduled"
                and int(r["count"])==4}
    groups = defaultdict(list)
    results = []
    with np.load(OUT/"histories.npz",allow_pickle=False) as f:
        if len(f.files)!=3*len(frozen):
            raise ValueError("missing or extra array")
        for r in frozen:
            name = r["id"]
            v = estimate(r,f[name+"_hits"],f[name+"_control"])
            groups[r["family"],r["variant"],r["start"]].append(v)
            results.append(v)
    table(OUT/"effects.csv",results)
    table(OUT/"slopes.csv",(q for k,rows in groups.items() for q in regressions(k,rows,previous)))


if __name__=="__main__":
    main()
