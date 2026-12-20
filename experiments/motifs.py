"""C4d. Every undirected single edge addition on two, three or four vertices."""
from __future__ import annotations

from collections import Counter
from itertools import combinations
from pathlib import Path

import sympy as sy

from genesis.dilution import directed_reach
from genesis.smallreach import canonical,contrast,graph_from_edges,interval,members,pair_polynomial
from .common import table

OUT = Path("results/micro")
BUDGETS = (1,3,6,12)
PATH = canonical(graph_from_edges(4,[(0,1),(1,2),(2,3)]))
PAW = canonical(graph_from_edges(4,[(0,1),(1,2),(2,3),(1,3)]))


def code(graph):
    """Canonical adjacency bit masks, one nonnegative hex byte per vertex."""
    return "".join(f"{i:02x}" for i in graph)


def transitions(n):
    edges = list(combinations(range(n),2))
    found = Counter()
    for mask in range(1<<len(edges)):
        present = [edges[i] for i in members(mask)]
        before = canonical(graph_from_edges(n,present))
        for j in members(((1<<len(edges))-1)^mask):
            after = canonical(graph_from_edges(n,[*present,edges[j]]))
            found[before,after] += 1
    return found


def enumerate_edges(graph,base):
    """Independent oracle summing ordered-pair counts over all directed states."""
    arcs = [(i,j) for i,a in enumerate(graph) for j in members(a)]
    weight = [base//graph[i].bit_count() for i,_ in arcs]
    answer = Counter()
    for mask in range(1<<len(arcs)):
        pairs = directed_reach(len(graph),(arcs[i] for i in members(mask)))
        shift = sum(w for j,w in enumerate(weight) if not (1<<j)&mask)
        value = {shift:pairs}
        for i in members(mask):
            for power,c in list(value.items()):
                key = power + weight[i]
                value[key] = value.get(key,0)-c
        answer.update(value)
    return {k:c for k,c in answer.items() if c}


def describe(n,a,b,count):
    z = sy.Symbol("z")
    base,poly = contrast(a,b)
    expr = sum(c*z**i for i,c in poly.items())
    brackets = []
    signs = []
    if expr:
        roots = sy.intervals(expr,eps=sy.Rational(1,10**26),inf=0,sup=1)
        endpoint = sy.S.One
        for (left,right),mult in reversed(roots):
            if left==right and left in (0,1):
                continue
            assert 0<left<=right<1 and right<endpoint
            signs.append(int(sy.sign(expr.subs(z,(right+endpoint)/2))))
            brackets.append((left,right,mult))
            endpoint = left
        signs.append(int(sy.sign(expr.subs(z,endpoint/2))))
    else:
        signs = [0]
    thresholds = [float(-base*sy.log((u+v)/2)) for u,v,mult in brackets]
    delta = {f"m{m}":float(sum(interval(base,poly,m))/2) for m in BUDGETS}
    return dict(n=n,before=code(a),after=code(b),labeled=count,base=base,
                polynomial=str(sy.factor(expr)),roots_z=str(brackets),
                cross_budget=" ".join(f"{v:.15g}" for v in thresholds),
                signs=" ".join(map(str,signs)),**delta)


def main():
    results = []
    for n in (2,3,4):
        pairs = transitions(n)
        for g in sorted({g for pair in pairs for g in pair}):
            base,poly = pair_polynomial(g)
            assert enumerate_edges(g,base)==poly
        for (a,b),count in sorted(pairs.items()):
            results.append(describe(n,a,b,count))
    table(OUT/"motifs.csv",results)
    for r in results:
        if "-1" in r["signs"]:
            print(r)


if __name__=="__main__":
    main()
