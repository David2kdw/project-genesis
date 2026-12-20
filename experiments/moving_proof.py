"""Signed second-order clocks. Outward fixed-point enclosures for H4c."""
from __future__ import annotations

from fractions import Fraction
from math import isqrt
from pathlib import Path

from .common import table
from .provision_proof import Box,SCALE,ceil,cover,num

OUT = Path("results/moving")


def sqrt(x):
    return Box(isqrt(x.lo*SCALE),isqrt(x.hi*SCALE)+1)


def alternating(x,arctan=False):
    """Positive x <= 1/4. The partial sum in 120 terms and its successor."""
    if x.lo<0 or 4*x.hi>SCALE:
        raise ValueError("series argument")
    terms,p,y = x*x if arctan else x,x,num(0)
    for i in range(120):
        y += (-1)**i*p/(2*i+1 if arctan else i+1)
        p *= terms
    return Box(y.lo,(y+p/(241 if arctan else 121)).hi)


def derivatives(load,retry):
    q = cover(load)
    n = cover(load+retry*(load-q))
    v = retry*(1-q)
    u = 1+retry*q
    first = (1-n)*u
    second = (1-n)*(v-u*u)
    third = (1-n)*(u*u*u-3*u*v-v)
    return n,first,second,third


def tangent(a,retry):
    def change(v):
        load = Box(v,v)
        n,s,*_ = derivatives(load,retry)
        E = 1-(2*load/n-a)*s
        if E.hi<0:
            return -1
        if E.lo>0:
            return 1
        raise ArithmeticError("ambiguous tangency test")
    lo,hi = SCALE//100,SCALE
    if not change(lo)<0<change(hi):
        raise ValueError("no tangency in range")
    for i in range(120):
        mid = (lo+hi)//2
        if change(mid)<0:
            lo = mid
        else:
            hi = mid
    return Box(lo,hi)


def quantities(degree,retry,setting):
    """Both graphs use leading contrast eigenvalue +1."""
    R,g,q = num(".97"),num(".99"),num(".125")
    a = g*(1+R*(q-num(setting)))
    w = tangent(a,retry)
    n,s,second,third = derivatives(w,retry)
    B = (w/n-a)/n
    b = B*(36 if degree==33 else 6)/degree
    p = q+b/(g*R)
    if p.hi>=SCALE or B.lo<=0:
        raise ArithmeticError("infeasible signal")
    beta = s*B*n
    alpha = s*n*n/(1+beta)
    l = a+2*B*n
    kappa = -(second*l*l+2*s*B)/(2*(1+beta))
    j = (beta*(a+B*n)-B*n)/(1+beta)
    k = B*(beta-1)/(1+beta)
    c = (s*k+second*l*j)/(1+beta)
    t = (second*l*B+third*l*l*l/6)/(1+beta)
    gamma = t-kappa*c
    A = 1-gamma/(kappa*kappa)
    C = B*n/(degree*(a+B*n))
    r = (1+sqrt(1+4*C))/2
    J = alternating(r-1)
    nu = B*a/(degree*(a+B*n)*(a+B*n)*r*(2*r-1))
    pi = 16*alternating(num(Fraction(1,5)),True)-4*alternating(num(Fraction(1,239)),True)
    boundary = pi*pi*J*J/(alpha*kappa)
    return dict(load=w,theta=n,B=B,same=p,kappa=kappa,alpha=alpha,gamma=gamma,
                A=A,r=r,J=J,nu=nu,border=boundary,duration=A*J,
                slowdown=nu/kappa,net=A*J-nu/kappa)


def rows():
    denominator = 10**20
    for case,d,eta in (("squares",33,0),("prism",3,1)):
        for x in (".13",".14",".15"):
            outcome = quantities(d,eta,x)
            if outcome["net"].lo<=0<=outcome["net"].hi:
                raise ArithmeticError("unknown sign")
            for key,y in outcome.items():
                yield dict(graph=case,setting=x,retry=eta,degree=d,measure=key,
                           lower=y.lo*denominator//SCALE,upper=ceil(y.hi*denominator,SCALE),
                           denominator=denominator,value=(y.lo+y.hi)/(2*SCALE))


if __name__=="__main__":
    table(OUT/"certificate.csv",rows())
