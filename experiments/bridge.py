"""C3b. Matched libraries and spatial alternatives for the B4a contrast."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from genesis.branching import potential
from genesis.cohorts import Cohorts
from genesis.geometry import Sites,Navigation
from genesis.policies import Habitat
from genesis.profiles import bridge
from genesis.space import Dynamics,simulate
from .common import read,table

LIBRARIES = 64
PER_LIBRARY = 64
TARGET = 10
OUT = Path("results/bridge")
SIZE = 17
CENTER = SIZE**2//2


def grid():
    return Sites([(x,y,0.) for x in range(SIZE) for y in range(SIZE)])


def libraries(b):
    cfg = read("configs/evolution.json")
    h = Habitat.from_dict(cfg["habitat"])
    h = replace(h,rule=replace(h.rule,switch=.01))
    for arm,local in [("reference",h),("blind",replace(h,read="off"))]:
        sim = Cohorts(local,875000+b,256,arm)
        data = {k:np.empty((360,256)) for k in (
            "n","next_n","cue_gain","record_effect","record_gain","deep_effect")}
        for j in range(360):
            row = sim.step().values
            for k,x in data.items():
                x[j] = row[k]
        for mode,nominal in (("calendar",1/207),("load",1/104)):
            profiles = bridge(data,1.,cfg["window"],cfg["thresholds"],
                              "all" if mode=="calendar" else mode,"all",h.capacity)
            avg = np.mean([p.mass for p in profiles])
            for norm,rate in (("fixed",nominal),("matched",float(1.1/avg))):
                yield arm,mode,norm,profiles,rate


def run_library(b):
    sites = grid()
    out = []
    navs = {k:Navigation(sites,.1,3.05,k) for k in (4,24)}
    for arm,mode,norm,profiles,rate in libraries(b):
        reference = potential(profiles,rate,TARGET)
        for k,nav in navs.items():
            d = Dynamics(4800.,0.,rate,.1,3.05,k,anchors=((0.,CENTER),))
            counts = defaultdict(list)
            for index in range(PER_LIBRARY):
                seed = 885000+PER_LIBRARY*b+index
                h = simulate(sites,d,profiles,seed,nav)
                s = h.totals()
                counts["reach"].append(s["max_depth"]>=TARGET)
                counts["active"].append(s["active"]>0)
                for key in ["max_depth","episodes","distinct_sites","relays","forced_end"]:
                    counts[key].append(s[key])
                counts["busy"].append(s["outcomes"].get("busy",0))
                counts["flights"].append(s["outcomes"].get("flight",0))
                counts["depth10"].append(sum(e.depth==TARGET for e in h.episodes))
                if s["outcomes"].get("unreachable",0):
                    raise ArithmeticError("all lattice sites should have a neighbor")
            out.append(dict(library=b,worlds=PER_LIBRARY,arm=arm,mode=mode,
                            normalization=norm,k=k,rate=rate,**reference,
                            **{key:np.mean(x) for key,x in counts.items()}))
    return out


def summarize(rows):
    groups = defaultdict(dict)
    for r in rows:
        key = (r["mode"],r["normalization"],r["k"])
        groups[key][(r["library"],r["arm"])] = r
    for (mode,norm,k),records in groups.items():
        for name in list(rows[0])[6:]:
            x,y = (np.array([records[i,arm][name] for i in range(LIBRARIES)])
                   for arm in ("reference","blind"))
            diff = x-y
            error = diff.std(ddof=1)/np.sqrt(LIBRARIES)
            margin = student.ppf(1-.025/8,LIBRARIES-1)*error
            primary = name=="reach"
            yield dict(mode=mode,normalization=norm,k=k,metric=name,
                       reference=x.mean(),blind=y.mean(),difference=diff.mean(),
                       mcse=error,lower=diff.mean()-margin if primary else "",
                       upper=diff.mean()+margin if primary else "")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,batch in enumerate(pool.map(run_library,range(LIBRARIES))):
            rows.extend(batch)
            if (i+1)%8==0:
                print(f"{i+1} of {LIBRARIES} libraries",flush=True)
    table(OUT/"libraries.csv",rows)
    table(OUT/"contrasts.csv",summarize(rows))


if __name__=="__main__":
    main()
