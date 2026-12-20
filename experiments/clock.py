"""E3d. Verify the open-loop continuum solution against finite transfer schedules."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import exp,expm1,log,sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from genesis.clock import exponent,isolated,optimize,short
from genesis.contacts import transfer
from genesis.reserve import ideal,renyi

from .common import table
from .thermal import OUT,Z

CASES=((2,.9),(3,.75),(4,.97))
FEES=(.05,.3,.8,1.05)
GRID=(1,4,16,64,256,1024)


def group(d,x):
    return np.stack([x]+[(1-x)/(d-1)]*(d-1),axis=-1)


def quadrature(s):
    """Integrate the work flux and time directly, avoiding the closed antiderivatives."""
    if s.duration==0:
        return 0.,0.
    c,z,q=s.parameter,s.z,s.q
    def fn(x,work):
        v=sqrt(x*(1-x))
        h=log(x/(1-x))-log(q/(1-q))
        y=x+c*v
        yprime=1+c*(1-2*x)/(2*v)
        speed=(yprime+z*y*(1-y)/(v*v))/(c*v)
        flux=c*v*(expm1(z*h)/z if z else h)/(1+y*expm1(z*h))
        return speed*flux if work else speed
    return tuple(quad(fn,s.final,s.initial,args=(which,),epsabs=1.e-12,
                      epsrel=1.e-12)[0] for which in (False,True))


def profile(arg):
    i,((d,p),z,mult)=arg
    q=1/d
    slope,_=short(p,q,z)
    rate=slope*mult
    sol=optimize(p,q,rate,z)
    single,_,duration=isolated(p,q,rate,z)
    qt,qw=quadrature(sol)
    rng=np.random.default_rng(9926400+i)
    source=group(d,p)
    greatest=-np.inf
    for _ in range(32):
        n=8
        levels=group(d,rng.uniform(q/3,1-(1-p)/4,size=n))
        t=rng.dirichlet(np.ones(n))*rng.uniform(.02,8.)
        greatest=max(greatest,transfer(source,levels,t,z)-rate*t.sum(),
                     transfer(source,levels[::-1],t[::-1],z)-rate*t.sum())
    if max(abs(qt-sol.duration),abs(qw-sol.work),single-sol.net,greatest-sol.net)>1.e-9:
        raise ArithmeticError("inconsistent integrated solution")
    rows=[]
    for n in GRID:
        x,t=sol.steps(n)
        levels=group(d,x)
        gain=transfer(source,levels,t,z)
        reverse=transfer(source,levels[::-1],t[::-1],z)
        fast=transfer(source,levels,.9*t,z)-rate*.9*t.sum()
        slow=transfer(source,levels,1.1*t,z)-rate*1.1*t.sum()
        if max(gain-rate*t.sum(),reverse-rate*t.sum(),fast,slow)>sol.net+1.e-10:
            raise ArithmeticError("finite setting beat upper bound")
        rows.append(dict(d=d,p=p,z=z,fee_fraction=mult,rate=rate,slope=slope,
                         net=sol.net,time=sol.duration,work=sol.work,
                         first=sol.initial,last=sol.final,single=single,single_time=duration,
                         time_error=abs(qt-sol.duration),work_error=abs(qw-sol.work),
                         random_seed=9926400+i,random_max=greatest,n=n,
                         discrete=gain-rate*t.sum(),loss=sol.work-gain,
                         reverse=reverse-rate*sol.duration,fast=fast,slow=slow))
    return rows


def main_case(job):
    (d,p),base,mult=job
    law=group(d,p)
    q=1/d
    total=renyi(law,1.)
    slope,_=short(p,q)
    rate=mult*slope
    charge=total*base
    ideal_r,_=ideal(law,charge)
    theta=exponent(p,q,charge,rate)
    best=optimize(p,q,rate)
    one=isolated(p,q,rate)[0]
    def one_net(z):
        return isolated(p,q,rate,z)[0]-charge
    lonely=brentq(one_net,0.,ideal_r) if one>charge else 0.
    if not -1.e-11<=lonely<=theta+1.e-10<=ideal_r+2.e-10 or best.net<one-1.e-10:
        raise ArithmeticError("bounds disagree")
    if theta>0:
        sol=optimize(p,q,rate,theta)
        x,t=sol.steps(512)
        value=transfer(law,group(d,x),t)
        adjusted=value-rate*sol.duration-charge
        if adjusted<=0 or abs(sol.net-charge)>1.e-10:
            raise ArithmeticError("invalid exponential crossing")
        def target(z):
            return transfer(law,group(d,x),t,z)-rate*sol.duration-charge
        discrete=brentq(target,0.,ideal_r)
        if discrete>theta+1.e-10:
            raise ArithmeticError("finite schedule exceeded lifetime limit")
    else:
        sol=None
    return dict(d=d,p=p,base=base,fee_fraction=mult,load=charge,fee=rate,
                free_net=total-charge,free_rate=ideal_r,
                net=best.net-charge,mean_time=best.duration,net_per_clock=(best.net-charge)/(1+best.duration),
                one_net=one-charge,one_rate=lonely,rate=theta,
                risk_time=sol.duration if sol else "",risk_net=adjusted if sol else "",
                discrete_rate=discrete if sol else "",difference=theta-discrete if sol else "")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    flags=parser.parse_args()
    with ProcessPoolExecutor(flags.workers) as pool:
        groups=pool.map(profile,enumerate(product(CASES,Z,FEES)))
        table(OUT/"clock_check.csv",(x for group_rows in groups for x in group_rows))
        table(OUT/"clock.csv",pool.map(main_case,product(CASES,(.2,.5,.8),(.01,.1,.3))))
