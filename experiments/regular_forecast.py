"""Unfitted projections from the shared symmetric trajectory, and their controls."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import gammaincc

from genesis.randomness import stream
from genesis.regular import GRAPHS,reduce,effective,classify
from genesis.traffic import rates
from .common import table
from .regular_plan import OUT,design
from .numpy_kernel import build_numpy_kernel,DENSE,INT


@lru_cache
def library():
    src = Path(__file__).with_name("regular_proxy.cpp")
    dll = ct.CDLL(str(build_numpy_kernel(src,"regular_proxy")))
    i,n = ct.c_int,ct.c_int64
    dll.regular_approx.argtypes = [ct.c_void_p,i,n,DENSE,i,i,INT,DENSE]
    dll.regular_approx.restype = i
    return dll


def proxy(rule,g,K,cfg):
    t = np.array(cfg["time"],np.int64)
    if (g not in GRAPHS or t.ndim!=1 or not len(t) or t[-1]>100000 or t[0]<1
        or np.any(t[1:]<=t[:-1]) or K<=0):
        raise ValueError("invalid approximation")
    spec = cfg["proxy"]
    p = np.array([*rates(rule),rule.base,rule.same,2*rule.success**2*rule.reset*(1-rule.setting)])
    rng = stream(spec["seed"],"regular approximation",g,str(K))
    out = np.empty((spec["n"],len(t)))
    with rng.bit_generator.lock:
        err = library().regular_approx(rng.bit_generator.ctypes.bit_generator,int(g=="squares"),
                                     K,p,len(out),len(t),t,out)
    if err or not np.isfinite(out).all() or np.any(out<0) or np.any(out>1):
        raise ArithmeticError(f"invalid proxy draw {err}")
    return out


def crossing(rule,T,cut):
    def high(x):
        return list(reduce(rule,"squares",T,x))[-1][1]>=cut
    left,right = 0.,1.
    if high(left) or not high(right):
        raise ArithmeticError("bad numerical bracket")
    for _ in range(38):
        mid = (left+right)/2.
        if high(mid):
            right = mid
        else:
            left = mid
    return left,right


def profiles(cfg):
    for kind in GRAPHS:
        for tilt,s,r in (("zero",0.,0.),("two",.02,0.),("five",.05,0.),("past",0.,.05)):
            status,date = classify(cfg["rule"],kind,s,r)
            for t,n,m,a,b,e,G in reduce(cfg["rule"],kind,max(cfg["time"]),s,r):
                if t%5==0 or t in cfg["time"] or t==date:
                    yield dict(graph=kind,tilt=tilt,status=status,step=date,t=t,density=n,
                               prior=m,s=a,old=b,exposure=e,potential=G)


def forecast(job):
    cfg,kind,K,sigma,critical = job
    values = proxy(cfg["rule"],kind,K,cfg)
    seed = gammaincc(4.5,.5*K*(critical/sigma)**2) if kind=="squares" else 0.
    rows = []
    for i,t in enumerate(cfg["time"]):
        density = values[:,i]
        hit = density>=cfg["cut"]
        rows.append(dict(graph=kind,K=K,t=t,n=len(hit),
                    linear=seed if t==cfg["primary"] else None,proxy=hit.mean(),
                    mcse=hit.std(ddof=1)/np.sqrt(len(hit)),density=density.mean(),
                    density_mcse=density.std(ddof=1)/np.sqrt(len(hit))))
    return rows


def main(workers):
    cfg,_ = design()
    rule = cfg["rule"]
    left,right = crossing(rule,cfg["primary"],cfg["cut"])
    r = list(effective(rule,cfg["proxy"]["anchor"]))
    table(OUT/"seed.csv",[
        dict(t=x.t,density=x.n,amplitude=x.amplitude,variance=x.variance,sigma=x.sigma,
             lower=left,upper=right) for x in r])
    table(OUT/"profiles.csv",profiles(cfg))
    jobs = [(cfg,g,K,r[-1].sigma,right) for g in GRAPHS for K in cfg["K"]]
    library()
    with ProcessPoolExecutor(workers) as p:
        rows = [r for v in p.map(forecast,jobs) for r in v]
    table(OUT/"forecast.csv",rows)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=1)
    main(p.parse_args().workers)
