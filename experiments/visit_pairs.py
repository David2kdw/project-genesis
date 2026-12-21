"""Reconstruct positive probability mixtures and their observable count laws.

Only a numerical audit. Use the rational lower bounds in limits.csv and
certified.csv for enclosures, not rounded output from this file.
"""
from __future__ import annotations

import csv
from fractions import Fraction as Q

import mpmath as mp

from genesis.equal_visits import ambiguity,pair_tv
from .common import table
from .visit_equal import OUT


def cases():
    for e in (Q(1,100),Q(1,10000)):
        for m in (4,16,64,256):
            yield "full",m,10**6,e,m,Q(1)
    with (OUT/"limits.csv").open() as f:
        for a in csv.DictReader(f):
            e = Q(a["floor"])
            if e==Q(1,10000) and a["reason"]=="pair":
                yield "short",int(a["visits"]),int(a["fields"]),e,int(a["degree"]),Q(a["endpoint"])


def laws(m,k,e,b,precision):
    ctx = mp.mp.clone()
    ctx.dps = precision
    frac = lambda q:ctx.mpf(q.numerator)/q.denominator
    x,y = frac(e),frac(b)
    nodes = [x]+[x+(y-x)*ctx.sinpi(ctx.mpf(j)/(2*k))**2 for j in range(1,k)]+[y]
    raw = [(ctx.mpf(".5") if i in (0,k) else 1)/u for i,u in enumerate(nodes)]
    c = ctx.fsum(raw[::2])
    # Evaluate the nonzero atom analytically, without subtracting nearly equal sums.
    gap = 1/ctx.cosh(k*ctx.atanh(ctx.sqrt(x/y)))**2
    ws = [(ctx.zero,gap,ctx.zero)]+[(u,w/c if i%2 else ctx.zero,w/c if not i%2 else ctx.zero)
                                   for i,(w,u) in enumerate(zip(raw,nodes,strict=True))]
    p,q = [ctx.zero]*(m+1),[ctx.zero]*(m+1)
    res = [ctx.zero]*(k+1)
    for u,a,d in ws:
        need = a or d
        col = p if a else q
        h = a-d
        t = u/y
        for j in range(k+1):
            res[j] += h
            h *= t
        if not u or u==1:
            col[m if u else 0] += need
        else:
            f = need*(1-u)**m
            odds = u/(1-u)
            col[0] += f
            for j in range(1,m+1):
                f = f*(m+1-j)*odds/j
                col[j] += f
    tv = ctx.fsum(abs(a-d) for a,d in zip(p,q,strict=True))/2
    h2 = ctx.fsum((ctx.sqrt(a)-ctx.sqrt(d))**2 for a,d in zip(p,q,strict=True))/2
    scalars = dict(gap=gap,moment=max(map(abs,res)),gap_error=abs(gap-frac(ambiguity(k,e,b))),
                   count_mass=max(abs(ctx.fsum(p)-1),abs(ctx.fsum(q)-1)),
                   tv=tv,h2=h2)
    return ctx,scalars,ws,p,q


def run():
    summary,weights,observations = [],[],[]
    for tag,m,n,e,k,b in cases():
        name = f"{tag}_{e.denominator}_{m}_{n}"
        _,low,_,x,y = laws(m,k,e,b,90)
        ctx,a,w,p,q = laws(m,k,e,b,150)
        def short(z):
            return ctx.nstr(z,22)
        tv = pair_tv(m,k,b)
        bound = ctx.mpf(tv.numerator)/tv.denominator
        change = max(abs(l-h) for l,h in zip(x+y,p+q,strict=True))
        affinity_loss = -ctx.expm1(n*ctx.log1p(-a["h2"]))
        if not (a["moment"]<ctx.mpf("1e-140") and change<ctx.mpf("1e-80")
                and a["count_mass"]<ctx.mpf("1e-140") and
                a["tv"]<=bound+ctx.mpf("1e-140")):
            raise ArithmeticError(name)
        summary.append(dict(id=name,kind=tag,visits=m,fields=n,floor=str(e),k=k,b=str(b),
                            **{key:short(v) for key,v in a.items()},tv_bound=short(bound),
                            n_tv=short(n*a["tv"]),joint_h2=short(affinity_loss),
                            risk_indicator=short(a["gap"]**2*(1-affinity_loss)**2/4),
                            tv90=short(low["tv"]),moment90=short(low["moment"]),
                            max_change=short(change)))
        weights.extend(dict(id=name,u=short(u),left=short(t),right=short(z)) for u,t,z in w)
        observations.extend(dict(id=name,count=j,left=short(l),right=short(r),
                                difference=short(l-r)) for j,(l,r) in enumerate(zip(p,q,strict=True)))
        print(name,short(a["gap"]),short(a["tv"]),flush=True)
    table(OUT/"pairs.csv",summary)
    table(OUT/"nodes.csv",weights)
    table(OUT/"mixture.csv",observations)


if __name__=="__main__":
    run()
