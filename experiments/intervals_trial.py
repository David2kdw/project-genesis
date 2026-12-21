"""I1b. Direct trajectory simulation followed by repeated eight-word tables."""
from __future__ import annotations

import argparse
import csv
from math import sqrt

import numpy as np

from genesis.calendars import select,spells,metrics
from genesis.intervals import forward
from genesis.randomness import stream
from genesis.triples import fit,confidence,variances
from .common import table
from .intervals import OUT,MODES,GRID,populations

SEED = 6237155
TRIAL = 175298202
REPS = 1024
DIRECT_N = 1<<18
SIZES = tuple(1<<k for k in range(8,34,5))
FIELDS = ("log_missing","endpoint","ratio","negative")


def sources():
    with (OUT/"calendars.csv").open() as f:
        p = {a.id:a for a in populations()}
        rows = [r for r in csv.DictReader(f) if r["mode"]=="base"]
    for row in rows:
        a = p[row["id"]]
        z = int(row["index"])
        dates = a.dates[GRID[z]]
        if not np.array_equal(dates,[int(row[k]) for k in ("start","mid","last")]):
            raise ValueError("calendar changed")
        yield a,z,row["rule"]


def source_bits(a,dates,q,l,rng,n):
    """Draw hidden spells individually from starts, delays and raw histories."""
    number = rng.poisson(l,n)
    total = int(number.sum())
    cell = np.repeat(np.arange(n),number)
    arrival = (rng.choice(len(a.starts),total,p=a.starts)
               +rng.choice(a.delays,total))
    end = arrival+rng.choice(a.end,total)
    words = np.zeros(n,dtype=np.uint8)
    for i,d in enumerate(dates):
        see = (arrival<=d)&(d<end)&(rng.random(total)<q)
        # Repeated assignments at one date are idempotent. Use the ufunc
        # explicitly for the OR of multiple arrivals in a cell.
        np.bitwise_or.at(words,cell[see],1<<i)
    return np.bincount(words,minlength=8)


def goal(a,index,mode):
    q,l = MODES[mode]
    sp = select(a.coverage,GRID[[index]])*l
    w = spells(sp)[0]
    p = forward(w,q)
    v = variances(p)
    s = sp[0,0,2]/sp[0,0,0]
    return q,l,s,p,v


def direct():
    rows = []
    for a,i,rule in sources():
        q,l,s,t,_ = goal(a,i,"base")
        g = stream(SEED,a.id,rule)
        d = a.dates[GRID[i]]
        counts = sum(source_bits(a,d,q,l,g,1<<15) for _ in range(DIRECT_N>>15))
        for k,p in enumerate(t):
            y = counts[k]
            se = sqrt(p*(1-p)/DIRECT_N)
            rows.append(dict(id=a.id,rule=rule,index=i,mask=k,n=DIRECT_N,p=p,
                             count=y,empirical=y/DIRECT_N,se=se,z=(y/DIRECT_N-p)/se))
    table(OUT/"direct.csv",rows)


def key(pid,rule,mode,n):
    return f"{pid}_{rule}_{mode}_{n}"


def plans():
    for a,i,rule in sources():
        if "_8000000_" not in a.id or rule=="middle":
            continue
        for mode in MODES:
            q,l,s,p,v = goal(a,i,mode)
            for n in SIZES:
                info = dict(id=a.id,rule=rule,index=i,mode=mode,n=n,q=q,intensity=l,s=s,
                            n_empty=n*p[0],n_triple=n*p[-1],reps=REPS)
                yield key(a.id,rule,mode,n),info,p,v


def draw():
    archive = {}
    for label,info,p,_ in plans():
        x = stream(TRIAL,label).multinomial(info["n"],p,size=REPS)
        if (x<0).any() or np.any(x.sum(axis=-1)!=info["n"]):
            raise ValueError("multinomial counts inconsistent")
        archive[label] = x
    np.savez_compressed(OUT/"samples.npz",**archive)


def point(info,x,v):
    z = fit(x)
    flags = [z.no_silence,z.no_pair,z.bad_ratio,z.negative]
    fail = {k:m.sum() for k,m in zip(FIELDS,flags)}
    fail["compatible"] = len(x)-sum(fail.values())
    row = dict(**info,**fail)
    for k,y,a in (("q",z.q,v[0]),("s",z.s,v[1])):
        use = np.isfinite(y)
        terms = y[use]
        q = np.quantile(terms,[.025,.5,.975]) if len(terms) else [None]*3
        se = sqrt(a/info["n"])
        row.update({k+"_valid":len(terms),k+"_outside":np.sum((terms<0)|(terms>1)),
                    k+"_low":q[0],k+"_median":q[1],k+"_high":q[2],k+"_pred":se,
                    k+"_sd":np.std(terms,ddof=1) if len(terms)>1 else None,
                    k+"_within":np.sum(abs(terms-info[k])<=1.96*se)})
    return row


def interval(info,x,method):
    b = confidence(x,method=method)
    covered = b.covers(info["q"],info["s"])
    d = dict(**info,method=method,covered=covered.sum(),joint=covered.mean(),
             reject=b.reject.sum())
    for k in ("q","s"):
        lo,hi = getattr(b,k+"lo"),getattr(b,k+"hi")
        w = np.where(b.reject,0.,hi-lo)
        if np.min(w)<0. or np.max(w)>1. or not np.isfinite(w).all():
            raise ArithmeticError("invalid bound")
        d.update({k+"_width":w.mean(),k+"_width_se":w.std(ddof=1)/sqrt(len(w)),
                  k+"_median":np.median(w),k+"_full":np.sum((w==1.))})
    return d


def score():
    a,b = [],[]
    with np.load(OUT/"samples.npz") as f:
        for i,(label,info,p,v) in enumerate(plans(),1):
            x = f[label]
            if x.shape!=(REPS,8) or not np.all(x.sum(-1)==info["n"]):
                raise ValueError("invalid archived trials")
            a.append(point(info,x,v))
            b.extend(interval(info,x,j) for j in ("hits","void"))
            if i%24==0:
                print(i,label,flush=True)
        if len(a)!=len(f.files):
            raise ValueError("unexpected sample count")
    table(OUT/"estimates.csv",a)
    table(OUT/"confidence.csv",b)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage",choices=("direct","draw","score","all"),nargs="?",default="all")
    args = p.parse_args()
    for f in (direct,draw,score):
        if args.stage in ("all",f.__name__):
            f()
