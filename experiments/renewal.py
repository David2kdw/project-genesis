"""Fast numerical companion to the independently implemented CountChain."""
from __future__ import annotations

import ctypes
import os
from pathlib import Path
import subprocess

import numpy as np

from genesis.finite import Renewal, integer
from genesis.records import Rule, probability


class Kernels:
    def __init__(self, *, parallel=False):
        build=Path(".build")
        build.mkdir(exist_ok=True)
        target=build/("renewal-omp.so" if parallel else "renewal.so")
        source=Path(__file__).with_suffix(".cpp")
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-shared","-fPIC","-O3",
                        "-Wall","-Wextra","-Wpedantic",*(["-fopenmp"] if parallel else []),
                        "-o",str(target),str(source)],check=True)
        library=ctypes.CDLL(str(target.resolve()))
        arr=np.ctypeslib.ndpointer(dtype=np.float64,flags=["C_CONTIGUOUS","ALIGNED"])
        self.native=library.renewals
        self.native.restype=ctypes.c_int
        self.native.argtypes=[ctypes.c_int,ctypes.c_double,ctypes.c_double,ctypes.c_int,
                              arr,ctypes.c_double,arr]

    def build(self, capacity: int, policies: list[tuple[Rule,float]], cutoff=1.e-292):
        k=integer(capacity,"capacity",1,8192)
        size=integer(len(policies),"number of policies",1,20)
        h,l=policies[0][0].high,policies[0][0].low
        params=[]
        for rule,x in policies:
            x=probability(x)
            if (rule.high,rule.low,rule.depth)!=(h,l,1):
                raise ValueError("one depth and common yields needed")
            if rule.write=="off":
                x=0.
            a=rule.flip
            w={"uniform":(a,0.,1-2*a),"output":(a,1-2*a,0.),
               "external":(1-a,0.,0.),"off":(.5,0.,0.)}[rule.write]
            params.extend([((1.-x)*rule.cue+j*x,*w) for j in (1,0)])
        p=np.array(params,dtype=np.float64)
        if not np.isfinite(p).all() or not 0<=cutoff<=1e-10:
            raise ValueError("invalid probabilities or cutoff")
        result=np.empty((size,2*k,2*k),dtype=np.float64)
        status=self.native(k,h,l,size,p,cutoff,result)
        if status:
            raise ArithmeticError(f"kernel failed with code {status}")
        transitions=[]
        n=np.arange(1,k+1)
        for i,rows in enumerate(result):
            v=p[2*i:2*i+2,0,None]
            death=(v*np.exp(-h)+(1-v)*np.exp(-l))**n
            death=death.ravel()
            error=float(np.max(abs(rows.sum(axis=1)+death-1.)))
            if not np.isfinite(rows).all() or rows.min()<0 or error>1e-10:
                raise ArithmeticError("kernel check failed")
            transitions.append(Renewal(rows,death,error))
        return transitions
