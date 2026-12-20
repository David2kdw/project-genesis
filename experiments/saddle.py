"""H4 delayed count simulator. See docs/theory/saddle-mean.md."""
from __future__ import annotations

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.finite import integer
from genesis.passage_law import slope_table,discounted_table
from genesis.saddle import coefficients,explicit_sites
from .numpy_kernel import build_numpy_kernel,DENSE,INT

EVENTS = ("low","extinct","level","previous")
FIRST = ("encounter","viable","first","retry","extra")


@lru_cache
def library():
    src = Path(__file__).with_suffix(".cpp")
    headers = tuple(src.with_name(k) for k in ("blind.hpp","allocation.hpp"))
    dll = ct.CDLL(str(build_numpy_kernel(src,"saddle",headers=headers)))
    i,k = ct.c_int,ct.c_int64
    dll.saddle_run.argtypes = [ct.c_void_p,k,DENSE,i,k,k,k,k,i,DENSE,INT,DENSE,INT,i]
    dll.saddle_run.restype = i
    return dll


@lru_cache(maxsize=8)
def lookup(lam,bins,discount=False):
    a = slope_table(lam,bins)
    if not np.all((a>0)&np.isfinite(a)):
        raise ArithmeticError("invalid derivative table")
    if discount:
        a = np.vstack((a,discounted_table(lam,bins)))
    a.setflags(write=False)
    return a


def simulate(rng,rule,service,B,K,now,old,cut,n,*,lam=0.,bins=8192,h=1.,cap=100000000,
             discount=False):
    """Simulate to zero. The optional lam affects only variance reduction.

    Return the low/zero hitting dates and the low crossing pair, a zero-mean
    stopped martingale per history, and the first update for auditing.
    With discount=True, the control array has three columns for the mean
    low time and its transforms with scaled arguments .1 and .5.
    """
    K = integer(K,"capacity",2,1<<27)
    cut = integer(cut,"cut",0,K-1)
    now = integer(now,"current",cut+1,K)
    old = integer(old,"previous",0,K)
    n = integer(n,"histories",1,10**6)
    bins = integer(bins,"bins",32,65536)
    cap = integer(cap,"ceiling",1,10**10)
    z = coefficients(rule,service)
    eps = K**(-1./3.)
    discount = bool(discount)
    hist = lookup(lam,bins,discount)
    out = np.empty((n,len(EVENTS)),np.int64)
    first = np.empty((n,len(FIRST)),np.int64)
    control = np.empty((n,3) if discount else n)
    p = np.array([*explicit_sites(rule,B,h).ravel(),service.retry,z.theta,z.beta,
                  1./(K*(1.+z.beta)*z.L*eps),z.D*eps/(z.L*(1.+z.beta))])
    if discount:
        p = np.r_[p,np.exp(-np.array([.1,.5])*eps/z.D),eps/z.D]
    with rng.bit_generator.lock:
        err = library().saddle_run(rng.bit_generator.ctypes.bit_generator,K,p,n,now,old,cut,cap,
                                   bins,hist,out,control,first,discount)
    if err:
        if err==3:
            raise TimeoutError(f"simulation would censor a history at step {cap}")
        raise ArithmeticError(f"clock sampler error {err}")
    low,extinct,level,previous = out.T
    encounter,tickets,f,r,e = first.T
    if (np.any(low<1) or np.any(extinct<low) or np.any(level>cut) or np.any(previous<=cut)
        or np.any(previous>K) or np.any((level==0)!=(low==extinct))
        or np.any(encounter>min(old,now)) or np.any(f+r>tickets) or np.any(e>r)
        or np.any(tickets>2*now) or np.any(f+e>K) or np.any(first<0)
        or np.any((low==1)!=((f+e)<=cut)) or not np.isfinite(control).all()):
        raise ArithmeticError("event or counting failure")
    return out,control,first
