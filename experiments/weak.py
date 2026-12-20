"""C4e. Small-budget expansion checked on finite graphs and local geometries."""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import DisjointSet
from scipy.spatial import cKDTree

from genesis.gates import change_at_zero,merger,path_leaf
from . import cns5,sky
from .common import table


OUT = Path("results/micro")


def weak_counts(points):
    edges = cKDTree(points).query_pairs(4.,output_type="ndarray")
    d = np.linalg.norm(points[edges[:,0]]-points[edges[:,1]],axis=1)
    order = np.argsort(d,kind="stable")
    tie = np.diff(d[order])==0
    tied = (np.r_[False,tie]|np.r_[tie,False]) if len(d) else np.empty(0,bool)
    n = len(points)
    groups = DisjointSet(range(n))
    links = [set() for _ in range(n)]
    inverse = [None]+[Fraction(1,d) for d in range(1,n+1)]
    counts = Counter()
    min_coefficient = Fraction(1)
    for (u,v),skip in zip(edges[order].tolist(),tied.tolist()):
        merge = groups.merge(u,v)
        du,dv = len(links[u]),len(links[v])
        a = [len(links[i]) for i in links[u]]
        b = [len(links[i]) for i in links[v]]
        au,av = sum(inverse[i] for i in a),sum(inverse[i] for i in b)
        first,second = change_at_zero(du,dv,au,av)
        test = int(all(max(du,d)<=4*min(du,d) for d in a) and
                   all(max(dv,d)<=4*min(dv,d) for d in b))
        if (test or first) and not (first>0 or second>0):
            raise ArithmeticError("inconsistent with the proposed positive criterion")
        if not first:
            min_coefficient = min(min_coefficient,second)
        sign = ("tie" if skip else "first" if first else "positive" if second>0
                else "negative" if second<0 else "zero")
        counts[int(merge),test,sign] += 1
        links[u].add(v)
        links[v].add(u)
    assert sum(counts.values())==len(edges)
    floor = (min_coefficient/(48+6*min_coefficient)
             if (not tied.any() and min_coefficient>0) else None)
    return counts,min_coefficient,floor


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    args = parser.parse_args()
    rows = []
    for k in (16,24,25,32,48):
        for l in (2,3):
            _,c = change_at_zero(l,l,Fraction(l,k),Fraction(l,k))
            for m in (Fraction(1,100),Fraction(1,10),Fraction(1,2),1,2,3,6,12):
                lo,hi = merger(k,l,m)
                sign = "negative" if hi<0 else "positive" if lo>0 else "indeterminate"
                rows.append(dict(k=k,l=l,m=float(m),coefficient=str(c),sign=sign,
                                 pair_change=float((lo+hi)/2),width=float(hi-lo),
                                 fraction_change=float((lo+hi)/(8*(k+1)**2))))
    table(OUT/"gateways.csv",rows)
    table(OUT/"path_leaf.csv",
          (dict(h=h,vertices=2*h+2,sign="negative" if change<0 else "positive",
                pair_change=float(change),fraction_change=float(change/(2*h+2)**2))
           for h in list(range(1,129))+[256,512,1024]
           if (change:=path_leaf(h))!=0))
    samples = sky.samples(cns5.verify(args.path.read_bytes()))
    summary,guarantees = [],[]
    for name in ("all","primary"):
        n = len(samples[name])
        c,minimum,floor = weak_counts(samples[name])
        guarantees.append(dict(sample=name,vertices=n,steps=sum(c.values()),minimum_coefficient=str(minimum),
                               initial_bound=float(minimum/(5*n)) if floor else "",
                               sufficient_exact=str(floor),sufficient=float(floor) if floor else ""))

        print(name,c,flush=True)
        for (merge,test,sign),count in sorted(c.items()):
            summary.append(dict(sample=name,merger=merge,local_degree_ratio_le4=test,
                                leading=sign,count=count))
    table(OUT/"weak.csv",summary)
    table(OUT/"guarantee.csv",guarantees)


if __name__=="__main__":
    main()
