"""D2a. Enumerate tagged, untagged and synchronous archives with matching marginal ages."""
from __future__ import annotations

from itertools import combinations
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import erf

from genesis.relations import Relations, variance
from .common import table

OUT = Path("results/ages")
WIDTHS = (.1, .5, 1., 2.)
NOISE = .125
TOL = 1.e-9


def select(n, mask):
    return [(i,j) for bit, (i,j) in enumerate(combinations(range(n), 2))
            if (mask >> bit) & 1]


def connected(n, edges):
    group = {0}
    while True:
        old = len(group)
        for i,j in edges:
            if i in group or j in group:
                group.update((i,j))
        if len(group) == n:
            return True
        if len(group) == old:
            return False


@lru_cache(None)
def all_times(m):
    return ((np.arange(1 << m)[:,None] >> np.arange(m)) & 1).astype(float)


def dual(g, cov):
    """Cross-check via the dual grounded-site system instead of a cycle basis."""
    a = g.b[:,1:]
    h = np.linalg.solve(cov, a)
    u = np.linalg.solve(a.T @ h, g.z[1:,None])
    return (h @ u)[...,0], (g.z[1:] @ u)[...,0]


def compute(g):
    t = all_times(len(g.b))
    cov = g.covariance(t)
    f,u = g.untagged(.5,.25)
    q,v = g.untagged(.5,0.)
    base, known = g.tagged(t)
    h, risk = dual(g, cov)
    independent = variance(f, cov)
    shared = variance(q, cov[[0,-1]])
    error = max(np.max(abs(base-h)), np.max(abs(known-risk)),
                np.max(abs(g.b.T @ base.T - g.z[:,None])),
                abs(independent.mean()-u), abs(shared.mean()-v),
                np.max(abs(base[[0,-1]]-q)),
                np.max(abs(cov.mean(axis=0)-g.average(.5,.25))),
                np.max(known-independent))
    if error > 1.e-10:
        raise ArithmeticError(f"discrepancy {error}")
    return dict(shared=shared, untagged=independent, tagged=known), error


def metrics(values):
    out = {}
    for name,x in values.items():
        out[name] = x.mean()
        for w in WIDTHS:
            out[f"p{w:g}_{name}"] = erf(w / np.sqrt(2*x)).mean()
    return out


def exhaustive():
    for n in range(2,6):
        masks = range(1,1 << (n*(n-1)//2))
        for mask in sorted(masks, key=lambda m:(m.bit_count(),m)):
            edges = select(n,mask)
            if not connected(n,edges):
                continue
            g = Relations(n, edges, noise=NOISE)
            val,err = compute(g)
            r = g.resistance
            a,b,c = (val[k].mean() for k in ("shared", "untagged", "tagged"))
            err = max(err, abs(b-a-.5*(r-1)), abs(a-1-r*NOISE))
            if err >= 1.e-10:
                raise ArithmeticError("untagged prediction failed")
            yield dict(vertices=n, mask=mask, edges=len(edges), assignments=len(val["tagged"]),
                       resistance=r, reversal=int(b>a+TOL and c<a-TOL),
                       discrepancy=err, **metrics(val))


def rank(values):
    return np.where(values>TOL, 1, np.where(values < -TOL, -1, 0))


def summary(rows):
    for n in (2,3,4,5,"all"):
        grp = [r for r in rows if n=="all" or r["vertices"]==n]
        for variant in ("untagged","tagged"):
            loss = np.array([r[variant]-r["shared"] for r in grp])
            direct = rank(loss)
            for w in WIDTHS:
                change = np.array([r[f"p{w:g}_{variant}"]-r[f"p{w:g}_shared"] for r in grp])
                s = rank(change)
                for a in (-1,0,1):
                    yield dict(vertices=n, rule=variant, tolerance=w, mse_change=a,
                               n=sum(direct==a), less_success=sum((direct==a)&(s<0)),
                               same_success=sum((direct==a)&(s==0)), more_success=sum((direct==a)&(s>0)))


PATH = [(0,2),(2,3),(3,4),(4,1)]


def spatial():
    x = np.array([0,4,1,2,3],dtype=float)
    d = x[:,None]-x[None,:]
    names = {f"gaussian_{ell:g}":np.exp(-.5*(d/ell)**2) for ell in (.1,1.,2.,4.,8.)}
    names.update(white=np.eye(5), common=np.ones((5,5)), tilt=np.outer(x,x))
    for label,k in names.items():
        g = Relations(5, PATH, drift=k, noise=NOISE)
        val,err = compute(g)
        local = np.diag(g.edge_cov).sum()
        expected = .25*(local-g.endpoint)
        err = max(err, abs(val["untagged"].mean()-val["shared"].mean()-expected))
        if err > 1.e-10:
            raise ArithmeticError("correlated risk formula failed")
        yield dict(drift=label, local=local, endpoints=g.endpoint,
                   difference=expected, discrepancy=err, **metrics(val))


if __name__=="__main__":
    cases = list(exhaustive())
    table(OUT/"graphs.csv",cases)
    table(OUT/"counts.csv",summary(cases))
    table(OUT/"smooth.csv",spatial())
    print(len(cases),"graphs",sum(r["assignments"] for r in cases),"masks")
    print("largest discrepancy",max(r["discrepancy"] for r in cases))
    rev = [r for r in cases if r["reversal"]]
    print("reversals",len(rev))
    if rev:
        print(rev[0])
        print(select(rev[0]["vertices"],rev[0]["mask"]))
