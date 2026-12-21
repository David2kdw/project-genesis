"""I1c. Explore the short-span bound on the previously generated tables."""
from __future__ import annotations

import numpy as np

from genesis.brief import calibrated,pair_point,pair_confidence,intersection
from genesis.calendars import select,spells
from genesis.triples import confidence
from .common import table
from .intervals import GRID,OUT
from .intervals_trial import sources,plans

BETA = .01
ALPHA = .04


def calibration():
    for a,i,r in sources():
        dates = a.dates[GRID[i]]
        c = select(a.coverage,GRID[[i]])[0]
        w = spells(c)
        z = calibrated(a.arrivals,dates,np.min(a.end),len(a.end),BETA/6)
        yield dict(id=a.id,rule=r,index=i,span=dates[-1]-dates[0],minimum=a.end.min(),
                   short_mass=z.short_mass,bound=z.fraction,maximizer=z.duration,
                   fraction=w[1,1]/c[1,1])


def limits(b,q,s):
    bad = b.reject
    width = np.where(bad,0.,b.qhi-b.qlo)
    return dict(reject=bad.sum(),covered=b.covers(q,s).sum(),width=width.mean(),
                width_se=width.std(ddof=1)/len(width)**.5,
                full=(width==1.).sum(),survival_width=np.where(bad,0.,b.shi-b.slo).mean())


def points(x):
    y = x[np.isfinite(x)]
    return dict(valid=len(y),median=np.median(y) if len(y) else None,
                sd=np.std(y,ddof=1) if len(y)>1 else None)


def main():
    z = list(calibration())
    table(OUT/"short.csv",z)
    d = {(a["id"],a["rule"]):a for a in z}
    rows,ci = [],[]
    with np.load(OUT/"samples.npz") as f:
        for i,(key,info,p,v) in enumerate(plans(),1):
            k = info["id"],info["rule"]
            x = f[key]
            a = d[k]
            q,s = info["q"],info["s"]
            delta,eta = a["bound"],a["fraction"]
            estimate,survival = pair_point(x)
            rows.append(dict(**info,bound=delta,fraction=eta,target=q*(1.-eta),
                             survival=s/(1.-eta),**points(estimate),
                             **{"s_"+k:v for k,v in points(survival).items()}))
            # Treat a bound of zero on every schedule as an intentional stress.
            tests = {"zero":pair_confidence(x,0.,ALPHA),
                     "pair":pair_confidence(x,delta,ALPHA),
                     "combined":intersection(pair_confidence(x,delta,ALPHA/3),
                                     confidence(x,ALPHA/3,method="hits"),
                                     confidence(x,ALPHA/3,method="void"))}
            for tag,b in tests.items():
                ci.append(dict(**info,method=tag,bound=delta,fraction=eta,
                               **limits(b,q,s)))
            if i%24==0:
                print(i,key,flush=True)
    table(OUT/"pair.csv",rows)
    table(OUT/"combined.csv",ci)


if __name__=="__main__":
    main()
