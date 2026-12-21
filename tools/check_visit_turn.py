"""Verify I4n comparisons from integer first-hit decisions and exact extrema.

From the project root use python -S -m tools.check_visit_turn.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q

from tools.check_visit_crossover import OUT,check,fmt,upper,lower
from genesis.reciprocal import optimum


def profiles(group):
    models,goals = defaultdict(list),defaultdict(list)
    with (OUT/f"{group}_decisions.csv").open() as f:
        for row in csv.DictReader(f):
            x = models[int(row["budget"])]
            check(int(row["date"])==len(x)+1)
            x.append(int(row["reach"]))
    with (OUT/f"{group}_witnesses.csv").open() as f:
        for row in csv.DictReader(f):
            goals[int(row["budget"])].append(row)
    expected = ({2**i for i in range(7,33)} if group=="wide" else
                {2**21+j*2**17 for j in range(17)})
    check(set(models)==set(goals)==expected)
    for b in sorted(models):
        n = models[b]
        check(n and n[-1]>=1 and sum(n)<=b and all(x>=y for x,y in zip(n,n[1:])))
        i,l = 1,[]
        for r in goals[b]:
            j = int(r["hi"])
            check(i==int(r["lo"]))
            l.append(lower(b,i,j,Q(r["pi"])))
            i = j+1
        check(i==b+1)
        u = upper(n)
        check(0<min(l)<=u)
        yield b,min(l),u


def verify():
    for group in ("wide","turn"):
        for b,l,h in profiles(group):
            (u,i),(s,j) = optimum(b)
            check(0<u<=s)
            def better(v):
                return "first" if h<v else "second" if v<l else "unresolved"
            yield dict(group=group,budget=b,first_lo=fmt(l,False),first_hi=fmt(h,True),
                       uniform_cap=i,uniform_lo=fmt(u,False),uniform_hi=fmt(u,True),
                       stationary_cap=j,stationary_lo=fmt(s,False),stationary_hi=fmt(s,True),
                       uniform_best=better(u),stationary_best=better(s))


def main(write):
    vals = []
    for r in verify():
        vals.append(r)
        print(*r.values(),flush=True)
    path = OUT/"turn.csv"
    if write:
        with path.open("w",newline="") as f:
            w = csv.DictWriter(f,fieldnames=list(vals[0]),lineterminator="\n")
            w.writeheader()
            w.writerows(vals)
    else:
        with path.open() as f:
            check(list(csv.DictReader(f))==[{k:str(x) for k,x in r.items()} for r in vals])


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write",action="store_true")
    main(p.parse_args().write)
