"""C4f. Invert an illustrative zero under competing map assumptions."""
from __future__ import annotations

import csv
import math

import numpy as np

from genesis.routes import Moments, conditional_band, upper
from .common import table
from .observer import ALPHA,GAMMA,OUT


def load():
    with (OUT/"runs.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    with np.load(OUT/"sizes.npz") as raw:
        if [int(r["seed"]) for r in rows] != list(raw["seed"]):
            raise ValueError("incompatible files")
        hist = raw["hist"]
    stochastic = sum(int(r["samples"])>1 for r in rows)
    for row,c in zip(rows,hist,strict=True):
        v,samples,atom = int(row["cap"]),int(row["samples"]),float(row["exact_isolation"])
        if (c.sum()!=samples or c[0]!=int(row["zero_counts"]) or c[v+1:].sum() or
                (samples==1 and not (atom==0 and c[v]==1))):
            raise ValueError("bad histogram")
        e = conditional_band(c[:v+1],atom,GAMMA/stochastic,deterministic=samples==1)
        yield row,e


def calculate(row,band):
    a,v = float(row["exact_isolation"]),int(row["cap"])
    n = int(row["samples"])-int(row["zero_counts"])
    s,obs,l = band.small,band.empirical,band.large
    if obs is None:
        raise ValueError("no positive draws. Use full envelopes only")
    lo,mid,hi = (Moments(v,x.mean,a) for x in (s,obs,l))
    base = {k:row[k] for k in ("seed","range_pc","model","design","parameter","degree","cap")}
    def invert(h):
        return upper(h,ALPHA)
    k = np.arange(1,v+1)
    se = math.sqrt((1-a)*(obs.probabilities[1:] @ (k-mid.mean/(1-a))**2)/max(n-1,1))
    up = invert(obs.null)
    privlo = invert(lambda f: hi.private(f)[0])
    privhi = invert(lambda f: lo.private(f)[1])
    shlo,shhi = invert(l.null),invert(s.null)
    umlo = invert(lambda f:hi.shared(f)[0])
    umhi = invert(lambda f:lo.shared(f)[1])
    # Independent and shared bounds use different sets of relaxed laws.
    # Check that some positively associated law remains feasible.
    if (privlo>privhi+1e-10 or privlo>shhi+1e-10
            or not (umlo-1e-10<=shlo<=up+1e-10 and up-1e-10<=shhi<=umhi+1e-10)):
        raise ArithmeticError("inconsistent bounds")
    summary = dict(**base,atom=a,conditional_n=n,dkw=band.epsilon,
                   mu=mid.mean,mcse=se,mu_lo=lo.mean,mu_hi=hi.mean,
                   one_mean=min(1.,1/mid.mean),poisson=min(1.,-math.log(ALPHA)/mid.mean),
                   U=up,U_lo=shlo,U_hi=shhi,UP_lo=privlo,UP_hi=privhi,
                   moment_lo=umlo,moment_hi=umhi,factor_lo=max(1.,shlo/privhi))
    curves = []
    for label,f in [("one_mean",summary["one_mean"]),("poisson",summary["poisson"]),
                    *((str(f),f) for f in (.0001,.001,.005,.01,.05,.10,.25,.5,.75,1.))]:
        p0 = obs.null(f)
        ps0,ps1 = l.null(f),s.null(f)
        pp0,pp1 = hi.private(f)[0],lo.private(f)[1]
        curves.append(dict(**base,kind=label,f=f,expected=mid.mean*f,
                           shared=p0,shared_lo=ps0,shared_hi=ps1,
                           private_lo=pp0,private_hi=pp1,
                           moment_lo=hi.shared(f)[0],moment_hi=lo.shared(f)[1],
                           poisson=math.exp(-f*mid.mean)))
    return summary,curves


def main():
    summaries,curves = [],[]
    for row,band in load():
        summary,c = calculate(row,band)
        summaries.append(summary)
        curves.extend(c)
    table(OUT/"limits.csv",summaries)
    table(OUT/"curves.csv",curves)


if __name__=="__main__":
    main()
