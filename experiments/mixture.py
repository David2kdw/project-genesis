"""D1e. Equal variance need not mean equal memory of the founder."""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.stats import wasserstein_distance,ks_2samp

from .common import table
from .flights import OUT as FLIGHTS,eligible
from .paths import DIST,HOME,START,Track,arclength,length,synchronized
from .pigeons import PATH,filenames,manifest,verify

OUT = Path("results/retention")
RULES = ("half","reflected","equal")
SEED = 16421000
REPS = 65536


def update(rule,t):
    """Fraction of previous state retained from t inputs to t+1."""
    if t<1:
        raise ValueError("start with one input")
    if rule=="equal":
        return F(t,t+1)
    if rule=="half":
        return F(1,2)
    if rule=="reflected":
        return F(4**t-1,4**t+2)
    raise ValueError(rule)


def weights(rule,n):
    if n<1:
        raise ValueError("need an input")
    w = [F(1)]
    for t in range(1,n):
        a = update(rule,t)
        w = [a*v for v in w]+[1-a]
    return w


def theory(n=20):
    out = []
    for r in RULES:
        previous = F(1)
        for i in range(1,n+1):
            w = weights(r,i)
            v = sum(a*a for a in w)
            power4 = sum(a**4 for a in w)
            if sum(w)!=1 or min(w)<0:
                raise ArithmeticError("invalid weights")
            expected = F(1,i) if r=="equal" else (1+2*F(1,4**(i-1)))/3
            if v!=expected:
                raise ArithmeticError("variance identity")
            if i>1:
                u = update(r,i-1)
                if u*u*previous+(1-u)**2!=v:
                    raise ArithmeticError("variance recursion")
                if sum(a*b for a,b in zip(w[:-1],weights(r,i-1)))!=u*previous:
                    raise ArithmeticError("lag covariance")
            previous = v
            for t in range(1,i+1):
                c = F(1)
                for j in range(t,i):
                    c *= update(r,j)
                old = weights(r,t)
                if sum(a*b for a,b in zip(w[:t],old))!=c*sum(a*a for a in old):
                    raise ArithmeticError("longer lag")
            lo = w[0]*(1-F(1,4**(i-1))) if r=="reflected" else F(0)
            out.append(dict(rule=r,step=i,weight=float(w[0]),v=float(v),effective=float(1/v),
                            fourth_binary=float(3*v**2-2*power4),
                            numerator=w[0].numerator,denominator=w[0].denominator,
                            limit_lower_num=lo.numerator,limit_lower_den=lo.denominator,
                            limit_upper_num=w[0].numerator if r=="reflected" else 0,
                            limit_upper_den=w[0].denominator if r=="reflected" else 1))
    return out


def stimulus(path):
    verify(path)
    with (FLIGHTS/"measures.csv").open(encoding="utf8") as f:
        use = {(r["arm"],int(r["block"]),int(r["unit"])) for r in csv.DictReader(f)
               if r["spec"]=="main" and int(r["trial"])==12 and eligible(r,"mean250")}
    banks = {"length":{},"time":{}}
    with ZipFile(path) as z:
        plan = manifest(z)
        files = filenames(z,plan)
        for r in plan:
            key = r.arm,r.block,r.unit
            if r.trial!=12 or key not in use:
                continue
            tracks = [Track.parse(z.read(files[k])).trim() for k in r.keys()]
            grid,group = synchronized(tracks)
            route = group.mean(axis=0)
            banks["length"][key] = arclength(route)
            banks["time"][key] = Track(grid,route).sample(np.linspace(grid[0],grid[-1],101))
    return banks


def design(d,n):
    """Lexicographic sequences with replacement. One row per sequence."""
    return np.indices((d,)*n,dtype=int).reshape(n,-1).T


def sq(x):
    return np.mean((x**2).sum(axis=-1),axis=-1)


def moments(x):
    mu = x.mean(axis=0)
    sig = sq(x-mu).mean()
    bias = sq(mu-np.linspace(START,HOME,101))
    return mu,sig,bias


def aggregate(y,first,other,mu):
    return np.column_stack((sq(y-mu),sq(y-np.linspace(START,HOME,101)),
                ((y-mu)*(first-mu)).sum(axis=-1).mean(axis=-1),
                sq(y-other),DIST/length(y)))


def coefficients(r,n,seq,d):
    out = np.zeros((len(seq),d))
    w = np.asarray(weights(r,n),float)
    for i,a in enumerate(w):
        out[np.arange(len(seq)),seq[:,i]] += a
    return out


def finite(x,axis):
    d = len(x)
    mu,sig,bias = moments(x)
    if d!=9 or sig<=0:
        raise ArithmeticError("unexpected bank")
    flat = x.reshape(d,-1)
    lines,distances = [],[]
    for n in range(1,6):
        seq = design(d,n)
        distributions = {}
        for rule in RULES:
            w = np.array(weights(rule,n),float)
            v = w@w
            results = []
            for s in range(0,len(seq),2048):
                ids = seq[s:s+2048]
                paths = (coefficients(rule,n,ids,d)@flat).reshape(-1,101,2)
                z = x[ids[:,0]]
                results.append(aggregate(paths,z,paths,mu))
            values = np.concatenate(results)
            var,error,cov,_,_ = values.mean(axis=0)
            # Exactly integrate independent founder replacement conditional on
            # all later sources, using the finite pairwise distance matrix.
            impact = sq(w[0]*(x[:,None]-x[None])).mean()
            np.testing.assert_allclose((var,error,cov,impact),
                                       (sig*v,bias+sig*v,sig*w[0],2*sig*w[0]**2),rtol=1.e-9)
            score = values[:,4]
            distributions[rule] = score
            lines.append(dict(axis=axis,n=n,rule=rule,samples=len(seq),bank_variance=sig,
                              squared_bias=bias,variance=var,error=error,relative=var/sig,
                              slope=cov/sig,replacement=impact,
                              efficiency=score.mean(),spread=score.std()))
        for r,s in combinations(RULES,2):
            a,b = distributions[r],distributions[s]
            distances.append(dict(axis=axis,n=n,first=r,second=s,mean_difference=(a-b).mean(),
                                  integrated=wasserstein_distance(a,b),
                                  maximum=ks_2samp(a,b,method="asymp").statistic))
    return lines,distances

def gaussian(x,axis):
    """Matched Gaussian law supported on the affine span of the empirical bank."""
    d = len(x)
    mu,sig,_ = moments(x)
    flat = (x-mu).reshape(d,-1)/np.sqrt(d)
    rng = np.random.default_rng(SEED+int(axis=="time"))
    store = {(rule,n):[] for rule in RULES for n in range(1,6)}
    for _ in range(REPS//1024):
        normals = rng.standard_normal((6,1024,d))
        def path(coef):
            return mu+(coef@flat).reshape(-1,101,2)
        z,new = path(normals[0]),path(normals[-1])
        for rule in RULES:
            y = z
            alt = new
            for n in range(1,6):
                if n>1:
                    keep = float(update(rule,n-1))
                    addition = (1-keep)*path(normals[n-1])
                    y = keep*y+addition
                    alt = keep*alt+addition
                store[rule,n].append(aggregate(y,z,alt,mu))
    means,paired = [],[]
    def summarize(values):
        return (float(np.mean(values)),float(np.std(values,ddof=1)/np.sqrt(len(values))))
    for n in range(1,6):
        dist = {}
        for rule in RULES:
            values = np.concatenate(store[rule,n])
            if len(values)!=REPS:
                raise ArithmeticError("incomplete run")
            w = np.array(weights(rule,n),float)
            dist[rule] = values[:,4]
            for measure,data,truth in (("variance",values[:,0]/sig,w@w),
                                       ("slope",values[:,2]/sig,w[0]),
                                       ("replacement",values[:,3]/(2*sig),w[0]**2),
                                       ("efficiency",dist[rule],None)):
                m,err = summarize(data)
                means.append(dict(axis=axis,n=n,rule=rule,measure=measure,samples=REPS,
                                  theory=truth if truth is not None else "",observed=m,se=err,
                                  z=(m-truth)/err if truth is not None else ""))
        for r,s in combinations(RULES,2):
            m,err = summarize(dist[r]-dist[s])
            paired.append(dict(axis=axis,n=n,first=r,second=s,samples=REPS,mean_difference=m,
                               se=err,z_zero=m/err if err else ""))
    return means,paired


def slope(x,y):
    """Ordinary least squares with one scalar slope and a vector intercept."""
    a,b = x-x.mean(axis=0),y-y.mean(axis=0)
    return np.sum(a*b)/np.sum(a*a)


def observed(bank,axis):
    out = []
    for s,t in combinations(range(1,6),2):
        common = [i for i in range(1,11) if ("chain",s,i) in bank and ("chain",t,i) in bank]
        x,y = (np.stack([bank["chain",n,i] for i in common]) for n in (s,t))
        omit = [slope(np.delete(x,i,axis=0),np.delete(y,i,axis=0)) for i in range(len(x))]
        theoretical = {r:float(weights(r,t)[0]/weights(r,s)[0]) for r in RULES}
        out.append(dict(axis=axis,first=s,second=t,n=len(x),observed=slope(x,y),
                        omit_low=min(omit),omit_high=max(omit),**theoretical))
    return out


def main(path):
    table(OUT/"exact.csv",theory())
    data = {k:[] for k in ("bank","distribution","gaussian","differences","observed")}
    for axis,m in stimulus(path).items():
        x = np.stack([m[k] for k in sorted(m) if k[0]=="solo" and k[1]==1])
        a,b = finite(x,axis)
        c,d = gaussian(x,axis)
        for key,part in zip(data,(a,b,c,d,observed(m,axis)),strict=True):
            data[key].extend(part)
        print(axis,"complete",flush=True)
    for key,part in data.items():
        table(OUT/f"{key}.csv",part)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=PATH)
    args = parser.parse_args()
    main(args.path)
