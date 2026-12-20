"""D1f. Binary observations of reflected and constant-weight histories."""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from itertools import combinations
from math import atan2,ceil,exp,log,log1p,pi,sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import binom

from .common import table
from .mixture import PATH,coefficients,design,stimulus,weights
from .paths import DIST,length

PAIRS = list(combinations(range(1,6),2))
OUT = Path("results/linkage")


def mismatch(s,t,rule):
    """Compute the small angle from sums of squares without cancellation."""
    if not 1<=s<t:
        raise ValueError("expected ordered times")
    w = weights(rule,t)
    a,b = (sqrt(float(sum(x*x for x in v))) for v in (w[:s],w[s:]))
    return atan2(b,a)/pi


def integrate(s,t,rule):
    v,w = (np.array(weights(rule,k),float) for k in (s,t))
    rho = (v@w[:s])/np.linalg.norm(v)/np.linalg.norm(w)
    return quad(lambda z: sqrt(2/pi)*exp(-z*z/2)*ndtr(-rho*z/sqrt(1-rho**2)),
                0.,np.inf,epsabs=1.e-12,epsrel=1.e-12)[0]


def risk(n,a,b):
    """Equal prior Bayes error for n iid observations from Bernoulli a vs b."""
    a,b = sorted((a,b))
    if not (0<=a<=b<=1 and isinstance(n,int) and n>=0):
        raise ValueError("invalid error model")
    if n==0 or a==b:
        return .5
    if a==0:
        return .5*(1-b)**n
    if b==1:
        return .5*a**n
    dif = log1p(-a)-log1p(-b)
    k = int(n*dif/(dif+log(b)-log(a)))
    return .5*float(binom.sf(k,n,a)+binom.cdf(k,n,b))


def first(nominal,a,b):
    if not 0<nominal<.5:
        raise ValueError("threshold must be strictly between zero and chance")
    if a==b:
        return ""
    lo,hi = 0,1
    while risk(hi,a,b)>nominal:
        lo,hi = hi,hi*2
    while hi-lo>1:
        mid = (hi+lo)//2
        if risk(mid,a,b)>nominal:
            lo = mid
        else:
            hi = mid
    return hi


def calibrated():
    out = []
    for s,t in PAIRS+[(1,20),(19,20),(1,100),(99,100)]:
        probs = []
        for rule in ("half","reflected"):
            p = mismatch(s,t,rule)
            if t<=5 and abs(p-integrate(s,t,rule))>1.e-10:
                raise ArithmeticError("angular formula check failed")
            probs.append(p)
        for lam in (1.,.5,.1):
            a,b = [lam*p+.5*(1-lam) for p in probs]
            k = first(.1,a,b)
            out.append(dict(s=s,t=t,reliability=lam,half=a,reflected=b,
                            tv=abs(a-b),one=risk(1,a,b),target_n=k,
                            previous=risk(k-1,a,b) if k else "",achieved=risk(k,a,b) if k else ""))
    return out

def closest(a,b,low=.1):
    """Closest points between two reliability segments in the plane."""
    a,b = np.asarray(a,float),np.asarray(b,float)
    if not (0<low<=1 and a.shape==(2,) and b.shape==(2,) and a@a>0 and b@b>0):
        raise ValueError("nonzero directions and 0 < low <= 1 required")
    pairs = []
    # A closest pair includes an endpoint unless the lines cross in
    # both interiors. Non-collinear lines here meet only at zero.
    for f in (low,1.):
        pairs.append((f,np.clip(f*(a@b)/(b@b),low,1.)))
        pairs.append((np.clip(f*(a@b)/(a@a),low,1.),f))
    i,j = min(pairs,key=lambda p: np.linalg.norm(b*p[1]-a*p[0]))
    x,y = a*i,b*j
    gap = np.linalg.norm(y-x)
    if gap<1.e-14:
        return None
    u = (y-x)/gap
    threshold = u@(x+y)/2
    for f in (low,1.):
        if (threshold-f*(u@a)<gap/2-1.e-12 or f*(u@b)-threshold<gap/2-1.e-12):
            raise ArithmeticError("bad separating line")
    return u,threshold,gap,i,j


def robust(low=.1):
    out = []
    for p,q in combinations(PAIRS,2):
        a,b = (np.array([1-2*mismatch(*k,r) for k in (p,q)]) for r in ("half","reflected"))
        sol = closest(a,b,low)
        if sol is None:
            extra = dict(gap=0.,half_scale="",reflected_scale="",normal1="",normal2="",
                         threshold="",per_design="")
        else:
            u,h,gap,x,y = sol
            extra = dict(gap=gap,half_scale=x,reflected_scale=y,normal1=u[0],normal2=u[1],
                         threshold=h,per_design=ceil(8*log(10)/gap**2))
        out.append(dict(s1=p[0],t1=p[1],s2=q[0],t2=q[1],low=low,
                        a1=a[0],a2=a[1],b1=b[0],b2=b[1],
                        determinant=a[0]*b[1]-a[1]*b[0],**extra))
    return out


def finite(x,axis):
    n = 5
    d = len(x)
    seq = design(d,n)
    flat = x.reshape(d,-1)
    centered = flat-flat.mean(axis=0)
    _,values,v = np.linalg.svd(centered,full_matrices=False)
    if values[0]<=values[1]*(1+1.e-8):
        raise ValueError("unstable principal direction")
    # Fix sign deterministically. Zero maps to the positive side.
    q = v[0]*np.sign(v[0,np.argmax(abs(v[0]))])
    scores = centered@q
    outcomes = {}
    tables = {}
    widths = (1,2,5,10,20,50,100,200,500,1000,10000)
    for r in ("half","reflected"):
        w = coefficients(r,n,seq,d)
        result = []
        for start in range(0,len(seq),2048):
            y = (w[start:start+2048]@flat).reshape(-1,101,2)
            result.append(DIST/length(y))
        outcome = np.concatenate(result)
        for b in widths:
            outcomes[r,b] = np.histogram(outcome,range=(0.,1.),bins=b)[0]
            if outcomes[r,b].sum()!=len(seq):
                raise ValueError("out of range")
        bits = []
        for t in range(1,n+1):
            z = coefficients(r,t,seq[:,:t],d)@scores
            if np.min(np.abs(z))<1.e-10:
                raise ValueError("check near-zero projection")
            bits.append((z>=0).astype(int))
        for s,t in PAIRS:
            tables[r,s,t] = np.bincount(2*bits[s-1]+bits[t-1],minlength=4)
    def tv(a,b):
        return np.abs(a-b).sum()/(2*len(seq))
    hist,pairs = [],[]
    for b in widths:
        a,c = outcomes["half",b],outcomes["reflected",b]
        delta = tv(a,c)
        hist.append(dict(axis=axis,bins=b,samples=len(seq),occupied_half=np.count_nonzero(a),
                         occupied_reflected=np.count_nonzero(c),tv=delta,risk=(1-delta)/2))
    for s,t in PAIRS:
        a,c = tables["half",s,t],tables["reflected",s,t]
        delta = tv(a,c)
        pairs.append(dict(axis=axis,s=s,t=t,samples=len(seq),tv=delta,risk=(1-delta)/2,
                          **{f"{key}_{j:02b}":k for key,row in (("half",a),("reflected",c))
                             for j,k in enumerate(row)}))
    return hist,pairs


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--path",type=Path,default=PATH)
    p.add_argument("--gaussian-only",action="store_true",help="skip the trajectory bank")
    args = p.parse_args()
    table(OUT/"calibrated.csv",calibrated())
    table(OUT/"robust.csv",robust())
    if not args.gaussian_only:
        hist,pairs = [],[]
        for axis,m in stimulus(args.path).items():
            x = np.stack([m[k] for k in sorted(m) if k[0]=="solo" and k[1]==1])
            a,b = finite(x,axis)
            hist.extend(a)
            pairs.extend(b)
        table(OUT/"resolution.csv",hist)
        table(OUT/"bits.csv",pairs)
