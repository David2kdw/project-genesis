"""C3g. Derivative of the critical reuse probability at matched degree."""
from __future__ import annotations

from math import exp, log, sqrt

import numpy as np

from genesis.fronts import Front,Lane
from .common import table
from .jitter import random_thresholds
from .network_paths import OUT

GRID = (-4.,-2.,-1.,0.,1.,2.,4.,8.)
NF,NL = 131072,524288
BATCH = 4096


def regular(prism):
    if prism:
        links = [(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)]
    else:
        links = [(i,j) for i in range(3) for j in range(3,6)]
    edges = [Lane(i,j,2.,5.,1./3) for a,b in links for i,j in ((a,b),(b,a))]
    return Front(6,edges)


def conditional_draw(front,rng):
    # Direct first-passage noise on the graph of nominally optimal routes.
    t = np.full((BATCH,front.n),np.inf)
    t[:,front.root] = 0.
    for j in np.argsort(front.nominal):
        for e in front.edges:
            if e.target==j and front.nominal[e.source]+e.delay==front.nominal[j]:
                t[:,j] = np.minimum(t[:,j],t[:,e.source]+rng.exponential(1/e.weight,BATCH))
    reverse = front.slack(9.)==0.
    return t[:,front.sender[reverse]]-t[:,front.target[reverse]],front.weight[reverse]


def summarize(values):
    return values.mean(),values.std(ddof=1)/sqrt(len(values))


def one(prism):
    front = regular(prism)
    s1 = 12600100+int(prism)
    s2 = 12600200+int(prism)
    rdf,rdl = np.random.default_rng(s1),np.random.default_rng(s2)
    grid = np.array(GRID)
    finite = np.empty((NF,len(grid)),bool)
    limit = np.empty((NL,len(grid)))
    slopes = np.empty((NL,3))
    for k in range(0,NF,BATCH):
        x,y = rdf.exponential(size=(2,BATCH,len(front.edges)))/front.weight
        critical = random_thresholds(front,x,y,128.).max(axis=1)
        finite[k:k+BATCH] = (critical[:,None]-9.)*128>=grid
    for k in range(0,NL,BATCH):
        gap,p = conditional_draw(front,rdl)

        def hazard(v):
            return np.maximum(gap-v,0)@p

        def prob(v):
            return -np.expm1(-hazard(v))

        for j,v in enumerate(grid):
            limit[k:k+BATCH,j] = prob(v)
        slopes[k:k+BATCH,0] = -np.exp(-hazard(0.))*((gap>0)@p)
        for j,h in enumerate((.05,.001),1):
            slopes[k:k+BATCH,j] = (prob(h)-prob(-h))/(2*h)
    fields = dict(shape="prism" if prism else "K33",full_seed=s1,conditional_seed=s2,
                  n_finite=NF,n_limit=NL)
    curve,rows = [],[]
    for j,v in enumerate(grid):
        pf,sef = summarize(finite[:,j])
        pl,sel = summarize(limit[:,j])
        scale = sqrt(pl*(1-pl)/NF + sel*sel)
        normal = NF*min(pl,1-pl)>=10
        curve.append(dict(**fields,v=v,count=finite[:,j].sum(),finite=pf,descriptive_se=sef,
                          limit=pl,limit_se=sel,expected_misses=NF*(1-pl),
                          all_hit_at_limit=exp(NF*log(pl)),check_scale=scale,
                          z=(pf-pl)/scale if normal else ""))
    exact = -1/16 if prism else -61/864
    for j,h in enumerate((0.,.05,.001)):
        p,se = summarize(slopes[:,j])
        rows.append(dict(**fields,difference_step=h,value=p,se=se,exact=exact,
                         residual=(p-exact)/se))
    return curve,rows


def main():
    data = [one(p) for p in (False,True)]
    table(OUT/"regular.csv",[r for a,b in data for r in a])
    table(OUT/"derivatives.csv",[r for a,b in data for r in b])


if __name__=="__main__":
    main()
