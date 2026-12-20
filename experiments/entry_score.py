"""F3 forecast scores, confidence bands and interior peaks. Uses saved summaries."""
from __future__ import annotations

import csv
from itertools import combinations

import numpy as np

from .formation import OUT
from .common import table


def lines(name):
    with open(OUT/(name+".csv"), newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))


def differences():
    truth = {(r["local"],r["capacity"]):float(r["fraction"]) for r in lines("entry")}
    for row in lines("forecast"):
        p = truth[row["local"],row["capacity"]]
        for key in ("initial","no_pairing","total"):
            estimate = float(row[key])
            yield dict(local=float(row["local"]), capacity=int(row["capacity"]),
                       t=int(row["t"]), model=key, predicted=estimate,
                       measured=p, error=estimate-p, absolute=abs(estimate-p))


def scores(errors):
    for name, sub in (("full",errors),("central",[r for r in errors if .56<=r["local"]<=.585]),
                      ("posthoc_K1024",[r for r in errors if r["capacity"]>=1024])):
        for t in sorted(set(r["t"] for r in sub)):
            for model in ("initial","no_pairing","total"):
                rows = [r for r in sub if r["t"]==t and r["model"]==model]
                worst = max(rows, key=lambda r:r["absolute"])
                yield dict(grid=name,t=t,model=model,n=len(rows),
                           mean_abs=np.mean([r["absolute"] for r in rows]),
                           mean_error=np.mean([r["error"] for r in rows]),
                           worst=worst["absolute"],worst_k=worst["capacity"],worst_l=worst["local"])


def peaks():
    first = lines("entry")
    end = [r for r in lines("deadlines") if r["type"]=="extend" and r["t"]=="12000"]
    for name, rows, p, low, high in (("entry", first, "fraction", "sim_lo","sim_hi"),
                                     ("longer",end,"lower","low_band","high_band")):
        for loc in sorted(set(r["local"] for r in rows)):
            group = sorted((r for r in rows if r["local"]==loc),key=lambda r:int(r["capacity"]))
            if name == "longer" and any(int(r["undecided"]) for r in group):
                raise ArithmeticError("upper limits needed for unresolved paths")
            def score(triple, left, right):
                a,b,c = triple
                return float(b[left])-max(float(a[right]),float(c[right]))
            triplets = list(combinations(group,3))
            a,b,c = max(triplets,key=lambda tr:score(tr,p,p))
            height = score((a,b,c),p,p)
            best = max(score(tr,low,high) for tr in triplets)
            yield dict(grid=name, local=loc, k1=a["capacity"], k2=b["capacity"], k3=c["capacity"],
                       p1=a[p],p2=b[p],p3=c[p], min_change=height, min_guarantee=best,
                       peak=int(height>=.1), supported=int(best>=.1))


if __name__ == "__main__":
    errors = list(differences())
    table(OUT/"errors.csv", [r for r in errors if r["t"]==60])
    table(OUT/"scores.csv", scores(errors))
    table(OUT/"peaks.csv", peaks())
