"""Exact polynomials for expected ordered reachable pairs in small networks.

One Poisson budget per source, targets drawn uniformly with replacement.
A graph is a tuple of bit masks, one mask of destination indices per vertex.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from itertools import permutations,product
from math import lcm

from .dilution import S,_negative_exp
from .finite import integer


def validate(graph,limit=8):
    n = integer(len(graph),"number of vertices",1,limit)
    for i,b in enumerate(graph):
        if type(b)!=int or b<0 or b>=1<<n or b&(1<<i):
            raise ValueError("invalid adjacency mask")
    return n


def graph_from_edges(n,edges):
    n = integer(n,"vertices",1,8)
    a = [0]*n
    for i,j in edges:
        if i==j:
            raise ValueError("no self-links")
        i,j = integer(i,"source",0,n-1),integer(j,"target",0,n-1)
        a[i] |= 1<<j
        a[j] |= 1<<i
    return tuple(a)


def members(x):
    while x:
        k = x&-x
        yield k.bit_length()-1
        x ^= k


@lru_cache(maxsize=8192)
def canonical(graph):
    """Isomorphism representative for undirected graphs of at most seven nodes."""
    n = validate(graph,7)
    d = [i.bit_count() for i in graph]
    cells = {}
    for i,a in enumerate(graph):
        if any(not graph[j]&(1<<i) for j in members(a)):
            raise ValueError("undirected graph required")
        signature = (d[i],tuple(sorted(d[j] for j in members(a))))
        cells.setdefault(signature,[]).append(i)
    best = None
    for blocks in product(*(permutations(cells[k]) for k in sorted(cells))):
        order = sum(blocks,())
        remap = [0]*n
        for j,i in enumerate(order):
            remap[i] = 1<<j
        alt = tuple(sum(remap[j] for j in members(graph[i])) for i in order)
        if best is None or alt<best:
            best = alt
    return best


def _add(out,poly,shift=0,sign=1):
    for i,c in poly.items():
        a = out.get(i+shift,0)+sign*c
        if a:
            out[i+shift] = a
        else:
            out.pop(i+shift,None)


@lru_cache(maxsize=8192)
def _coefficients(graph):
    n = validate(graph)
    base = lcm(*range(1,n))
    unit = [base//b.bit_count() if b else 0 for b in graph]
    full = (1<<n)-1
    # flow[t][j] is the sum of scaled rates sent to j by vertices of t.
    flow = [[0]*n]
    masses = [{}]
    pairs = {}
    for a in range(1,full+1):
        k = a&-a
        i = k.bit_length()-1
        incoming = flow[a^k].copy()
        for j in members(graph[i]):
            incoming[j] += unit[i]
        flow.append(incoming)
        total = {0:a.bit_count()}
        t = (a-1)&a
        while t:
            power = sum(flow[t][v] for v in members(a^t))
            _add(total,masses[t],power,-1)
            t = (t-1)&a
        masses.append(total)
        power = sum(incoming[v] for v in members(full^a))
        _add(pairs,total,power,a.bit_count())
    return base,tuple(sorted(pairs.items()))


def pair_polynomial(graph):
    """Return L and integer coefficients in z=exp(-m/L), ascending sparse powers."""
    base,poly = _coefficients(tuple(graph))
    return base,dict(poly)


def contrast(before,after):
    a,x = pair_polynomial(before)
    b,y = pair_polynomial(after)
    if len(before)!=len(after) or a!=b:
        raise ValueError("compare on the same vertex set")
    _add(y,x,sign=-1)
    return a,y


def interval(base,poly,m):
    """Outward rational bounds on a polynomial at a nonnegative rational budget."""
    if not isinstance(m,(Fraction,int)) or m<0:
        raise ValueError("use an integer or Fraction for certified evaluation")
    left = right = 0
    for j,weight in poly.items():
        lo,hi = _negative_exp(Fraction(j*m,base))
        if weight<0:
            lo,hi = hi,lo
        left += weight*lo
        right += weight*hi
    return Fraction(left,S),Fraction(right,S)
