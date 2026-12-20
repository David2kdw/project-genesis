"""Independent rational audit of hidden pair and triple contributions, H2d.

Enumerate at most three distinct parents and their old categories. Evaluate the
same low-order joint moments at large K without evaluating tiny likelihood ratios.
"""
from __future__ import annotations

from collections import defaultdict,Counter
from dataclasses import replace
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import lcm,prod

from genesis.panels import coefficients
from .common import table
from .panels import OUT,systems


def frac(x):
    return Q(str(x)).limit_denominator(10**8)


def law(m):
    p = m.rule
    q,s,g,r,x = Q(1,p.d),*map(frac,(p.same,p.success,p.reset,p.setting))
    a = g*(1+r*(q-x))
    b = g*r*(s-q)
    data = {}
    for j,v in enumerate((frac(m.home),frac(m.other),Q(0))):
        data[j,1] = a+b*v
        data[j,2] = 2*g*g*r*(q+(s-q)*v)*(1-x)
    f = lcm(*(p.denominator for p in data.values()))
    return a,b,f,{k:int(f*v) for k,v in data.items()}


def falling(n,q):
    return prod(range(n-q+1,n+1))


@lru_cache
def terms(m):
    """Collapse the ordered tuples by their equality pattern for future K."""
    k = m.k
    _,_,f,moment = law(m)
    out = defaultdict(lambda:[0,0,0])
    # Equality patterns of the *parents* of two or three distinct tickets.
    for pat in ((0,0),(0,1),(0,0,1),(0,1,0),(0,1,1),(0,1,2)):
        t = len(pat)
        u = max(pat)+1
        count = [pat.count(i) for i in range(u)]
        for current in product(range(k),repeat=u):
            occ = tuple(sorted(Counter(current).values()))
            types = [current[i] for i in pat]
            pair = k*int(types[0]==types[1])-1
            triple = (sum(prod(k*int(i==j)-1 for j in types) for i in range(k)) if t==3 else 0)
            for previous in product(range(-1,k),repeat=u):
                freq = Counter(previous)
                blank = freq.pop(-1,0)
                seq = tuple(sorted(freq.values()))
                weight = prod(moment[2 if j<0 else int(i!=j),c]
                              for i,j,c in zip(current,previous,count))
                a = out[occ,seq,blank]
                a[t-2] += weight*pair
                a[2] += weight*triple
    return tuple((a,b,c,*d) for (a,b,c),d in out.items())


def factorials(m,K):
    """E U2, E U2*(Z-E Z), E U3. Rational inputs and exact arithmetic."""
    a,b,f,_ = law(m)
    k = m.k
    A = int(m.initial(K).sum())
    per = A//k
    q,p,v = Q(0),Q(0),Q(0)
    for current,previous,blank,pair,mixed,triple in terms(m):
        u = sum(current)
        cnt = prod(falling(per,t) for t in current+previous)*falling(K-A,blank)
        weight = Q(cnt,falling(K,u)*f**u)
        q += weight*pair/k
        p += weight*mixed/k
        v += weight*triple/k**4
    mean = A*(a+b*frac(m.visibility)*Q(A,K))
    return q,p+(2-mean)*q,v


def projected(m,K):
    """Rescale the moments to their leading likelihood numerators.

    Use the limiting c^l in the seating multiplier after multiplying the
    conditional factorial scores by (Z)_l/(S)_l. This isolates the coefficient
    in the expansion and does not approximate a complete finite likelihood.
    """
    c = frac(m.constants()["c"])
    b = law(m)[1]
    k = m.k
    A = int(m.initial(K).sum())
    d = frac(m.delta)
    p,t,h = factorials(m,K)
    q,u,l = factorials(replace(m,delta=-m.delta),K)
    f2 = -(c*b*d)**2*A/(k*falling(K,2))
    f3 = 2*(c*b*d)**3*A/falling(K,3)
    return dict(B1=float(f2*p),H12=float(K*f2*(t-u)),H1=float(K*f3*(h+l)),
                U2=float(p),U2_odd=float(t-u),U3_even=float((h+l)/2))


def rows():
    for m in systems():
        c = coefficients(m)
        for K in (24,96,384,1536,65536,1<<24):
            d = projected(m,K)
            yield dict(k=m.k,K=K,**d,
                       **{f"{l}_theory":c[l] for l in ("B1","H12","H1")},
                       **{f"{l}_ratio":d[l]/c[l] if c[l] else None for l in ("B1","H12","H1")})


if __name__=="__main__":
    table(OUT/"moments.csv",rows())
