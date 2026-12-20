"""Certified deterministic prism comparisons at K=4**p, up to p=32768.

Store activity on an integer grid. Until the possible signs cease to be tiny,
keep mantissa bounds for each response divided by the unknown initial sign,
with a common binary exponent. No massive count simulation is involved.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import log,sqrt
from time import monotonic

from genesis.prism import scales
from .common import read,table
from .moving_proof import OUT,quantities,alternating
from .prism_certificate import D,ceil,constants,down,endpoint,exp_cover
from .provision_proof import SCALE,num


@lru_cache
def context(setting):
    values = quantities(3,1,setting)
    log2 = sum(alternating(num(Fraction(1,k))) for k in (4,5,6,7))
    return values,log2


@dataclass(frozen=True)
class Cover:
    """Bound 1-exp(-x) using an expansion about a fixed nearby larger grid point."""
    center: int
    near_lo: int
    near_hi: int

    @classmethod
    def at(cls,c):
        return cls(c,D-exp_cover(c,True),D-exp_cover(c,False))

    def get(self,x,upper):
        v = self.center-x
        if not 0<=2*v<=D or x<0:
            raise ArithmeticError("outside local exponential range")
        # Sum exp(v/D) in units D, each positive term rounded down.
        t = out = D
        i = 0
        while t:
            i += 1
            t = t*v//(D*i)
            out += t
        # Each error < 2 units by contraction. True remaining sum past
        # the first rounded zero is < 2 more units.
        if upper:
            return D-self.near_lo*out//D
        return D-ceil(self.near_hi*(out+2*i+2),D)


@lru_cache
def covers(setting):
    q,_ = context(setting)
    c = ceil(q["load"].hi*D,SCALE)+10**10
    return Cover.at(c),Cover.at(2*c-exp_cover(c,False)+10**10)


@dataclass(frozen=True)
class Interval:
    p: int
    setting: str
    a: int
    tlo: int
    thi: int
    Bstar_hi: int
    Bmin: int
    Bmax: int
    low: int
    gap: float
    limit: int
    eps: int
    precision: int


def inputs(cfg,setting,p):
    v,log2 = context(setting)
    a,tlo,thi,blo,bhi,low = constants(setting)
    L = 2*p*log2
    gap = v["border"]/(L*L)
    B = v["B"]-gap
    left,right = B.lo*D//SCALE,ceil(B.hi*D,SCALE)
    if not 3*bhi<4*left<=4*right<4*blo or not 1<=cfg["max_scaled"]<=2**p:
        raise ValueError("out of range")
    if not 2<=cfg["epsilon_digits"]<40 or not 5<=cfg["target_digits"]<=10:
        raise ValueError("unsupported arithmetic choices")
    return Interval(p,setting,a,tlo,thi,bhi,left,right,low,(gap.hi+gap.lo)/(2*SCALE),
                    cfg["max_scaled"],D//10**cfg["epsilon_digits"],10**cfg["target_digits"])


def advance(z,state,a0,a1,up):
    """Update density and gain bounds on the common small-sign prefix.

    Also encloses the reference densities and linear response at zero bias.
    The denominator perturbation is needed only in the lower gain bound.
    """
    n,m,g,f = state
    eps = z.eps
    b = (z.Bmax if up else z.Bmin)*m
    base = 3*(z.a*D+b)
    if up:
        gain = g+ceil(b*f,base)
        x = ceil(n*(base*D*D+b*eps*eps),3*D**4)
    else:
        gain = (g+b*f//base)*(3*D**2)//(3*D**2+eps*eps)
        x = n*base//(3*D**2)
    new = a1.get(2*x-a0.get(x,not up),up)
    return new,n,gain,g


@dataclass(frozen=True)
class Prefix:
    step: int
    exponent: int
    lower: tuple
    upper: tuple


def paths(z):
    a0,a1 = covers(z.setting)
    i=e=0
    lo,hi = (z.tlo,z.tlo,D,0),(z.thi,z.thi,D,0)
    launch = None
    while True:
        if launch is None and z.p-e<=150 and z.limit*max(hi[2:])>z.eps<<(z.p-e):
            # The preceding steps had signs at most eps/D. Now switch to
            # explicit sign intervals. Continue the zero-bias envelope alone.
            launch = Prefix(i,e,lo,hi)
        if 5*lo[0]<=4*z.thi:
            if 5*hi[0]>4*z.tlo or launch is None:
                raise ArithmeticError("unresolved reference crossing or missing switch")
            return launch,Prefix(i,e,lo,hi)
        lo = advance(z,lo,a0,a1,False)
        hi = advance(z,hi,a0,a1,True)
        if hi[2]>=2*D:
            lo = (*lo[:2],lo[2]//2,lo[3]//2)
            hi = (*hi[:2],ceil(hi[2],2),ceil(hi[3],2))
            e += 1
        i += 1
        if i>200*z.p+1000 or lo[2]<D//2 or any(x>y for x,y in zip(lo,hi)):
            raise ArithmeticError("envelope lost")


def start(z,job,y,upper):
    divide = ceil if upper else down
    n,m,g,f = job.upper if upper else job.lower
    scale = z.precision<<(z.p-job.exponent)
    return n,m,divide(y*g,scale),divide(y*f,scale)


def check(z,job,y,high,cap=20000):
    """Prove a fate with a one-sided comparison after the prefix."""
    if not 0<y<z.limit*z.precision:
        raise ValueError("outside initial envelope")
    n,m,s,w = start(z,job,y,not high)
    B = z.Bmin if high else z.Bmax
    for i in range(1,cap+1):
        n,m,s,w = endpoint(z.a,B,n,m,s,w,not high)
        if min(n,m)>z.thi:
            margin = B*(3*D*D+s*w)//(3*D*D)-z.Bstar_hi
            if margin>0:
                if not high:
                    raise ArithmeticError("lower trial too large")
                return job.step+i,min(n,m)-z.thi,margin
        if max(n,m)<z.low:
            if high:
                raise ArithmeticError("upper trial too small")
            return job.step+i,z.low-max(n,m),None
    raise TimeoutError("witness search")


def approximate(z,job):
    """Choose trial biases only. The certificates do not use floating dynamics."""
    s = scales(float(z.setting))
    S = s.critical.service.cover
    a,B = z.a/D,z.Bmin/D
    n0,m0,g,f = job.lower
    alpha = 2.**(job.exponent-z.p)
    lower,upper = 0.,float(z.limit)
    for _ in range(36):
        y = .5*(lower+upper)
        n,m,u,v = n0/D,m0/D,y*(g/D)*alpha,y*(f/D)*alpha
        for _ in range(20000):
            x = B*m
            q = x/(3*(a+x))
            n,m,u,v = S(n*(a+x+x*u*v/3.)),n,(u+q*v)/(1.+q*u*v),u
            if min(n,m)>s.z.theta and B*(1.+u*v/3.)>s.z.B:
                upper = y
                break
            if max(n,m)<z.low/D:
                lower = y
                break
        else:
            raise TimeoutError("nominal cut")
    return round(.5*(lower+upper)*z.precision)


def evaluate(job):
    cfg,setting,p = job
    z = inputs(cfg,setting,p)
    launch,ref = paths(z)
    mid = approximate(z,launch)
    lo,hi = mid-2,mid+2
    dl,lmargin,_ = check(z,launch,lo,False)
    dh,hmargin,emargin = check(z,launch,hi,True)
    key = dict(setting=setting,p=p)
    certificate = dict(**key,Bmin=z.Bmin,Bmax=z.Bmax,prefix=launch.step,shift=launch.exponent,
                       **{a+b:q for a,v in (("lo_",launch.lower),("hi_",launch.upper))
                          for b,q in zip(("n","m","g","f"),v)},
                       lower=lo,upper=hi,denominator=z.precision,collapse=dl,high=dh,
                       low_margin=lmargin,high_margin=hmargin,effective_margin=emargin,
                       N=ref.step,exponent=ref.exponent,gmin=ref.lower[2],gmax=ref.upper[2],
                       previous_lo=ref.lower[1],now_hi=ref.upper[0])
    a = scales(float(setting))
    L = 2*p*log(2.)
    value = (ref.exponent-p)*log(2.)+log((ref.lower[2]+ref.upper[2])/(2*D))
    x = log(1./sqrt(a.z.alpha*z.gap/a.z.kappa))
    y = mid/z.precision
    from scipy.special import ndtr
    return dict(**key,logK=L,delta=z.gap,J=a.J,net=a.net,scale=x,N=ref.step,
                N_residual=ref.step-L/(2*a.J)-a.A*x,
                log_gain=value+L/2,offset=value,correction=a.net*x,
                gap=value-a.net*x,scaled_cut=y,log_product=log(y)+value,
                sigma=a.sigma,probability=2*ndtr(-y/a.sigma),
                prob_min=2*ndtr(-hi/z.precision/a.sigma),
                prob_max=2*ndtr(-lo/z.precision/a.sigma)),certificate


def run(workers):
    start_time=monotonic()
    cfg = read("configs/deep.json")
    jobs = [(cfg,s,p) for s in cfg["settings"] for p in cfg["powers"]]
    groups = {}
    with ProcessPoolExecutor(workers) as pp:
        pool = {pp.submit(evaluate,v):i for i,v in enumerate(jobs)}
        for j,fut in enumerate(as_completed(pool),1):
            i = pool[fut]
            groups[i] = fut.result()
            print(j,len(jobs),*jobs[i][1:],round(monotonic()-start_time,1),flush=True)
    lines = [groups[i] for i in range(len(jobs))]
    data,cert = zip(*lines)
    for i,r in enumerate(data):
        q = data[i-1]
        ok = r["setting"]==q["setting"] and r["p"]>q["p"]
        r["slope"] = -log(r["scaled_cut"]/q["scaled_cut"])/(r["scale"]-q["scale"]) if ok else None
    table(OUT/"comparisons.csv",cert)
    table(OUT/"deep.csv",data)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    run(p.parse_args().workers)
