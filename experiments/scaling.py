"""B3b: discrete extinction-time calculations at fixed mechanism parameters."""
from __future__ import annotations

import argparse
import math
import os
from dataclasses import dataclass,replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

from genesis.finite import CountChain,Renewal
from genesis.lifetime import mean_time
from genesis.records import Register,Rule

from .common import table
from .duel import critical_constant
from .renewal import Kernels


@dataclass(frozen=True)
class Design:
    name: str
    rule: Rule
    x: float
    ceiling: int


def designs():
    r=Rule()
    u=r.cue
    threshold=1-(1-r.low)/(r.spread*u)
    variants=[("private",0.,512),("light",.15,512),("critical",threshold,4096),
              ("near",.40,2048),("rounded_growth",.59,4096),("heavy",.75,4096),
              ("extreme",.90,2048),("declining",.99,2048)]
    ps=[Design(name,r,x,ceiling) for name,x,ceiling in variants]
    uniform=replace(r,write="uniform")
    external=replace(r,write="external")
    ps.extend([Design("uniform_critical",uniform,threshold,4096),
               Design("external_critical",external,threshold,4096),
               Design("external",external,.59,2048)])
    benchmark=Register(external).profile(.59)
    for name,output in [("equal_accuracy",benchmark.arithmetic),
                        ("equal_growth",math.exp(benchmark.growth))]:
        cue=(output-r.low)/r.spread
        ps.append(Design(name,replace(r,cue=cue),0.,512))
    return ps


def exponent(y,p):
    def log_radius(s):
        z=-s*np.log(y)
        a=z.max()
        return a+np.log(np.max(np.linalg.eigvals(np.exp(z-a)[:,None]*p).real))
    upper=1.
    while log_radius(upper)<0:
        upper*=2
        if upper>1e6:
            raise ArithmeticError("spectral root not bracketed")
    return brentq(log_radius,1e-8,upper,xtol=1.e-13)


def describe(d):
    r,x=d.rule,d.x
    chain=Register(r)
    pi=chain.profile(x)
    p=chain.matrix(x).toarray()[::-1,::-1]
    y=r.low+r.spread*np.array([x+r.cue*(1-x), r.cue*(1-x)])
    power=limit=None
    if y[1]>1+1e-10:
        regime="exponential"
    elif abs(y[1]-1)<1e-10:
        regime="critical"
        limit=critical_constant((1+(1-r.low)*(r.high-1))/2,.5,-np.log(p[1,1]))
    elif pi.growth>0:
        regime="polynomial"
        power=exponent(y,p)
    else:
        regime="nonpositive"
        power=0.
    return dict(case=d.name,write=r.write,cue=r.cue,reliance=x,
                y_good=y[0],y_bad=y[1],p_gg=p[0,0],p_bb=p[1,1],v=pi.accuracy,
                mean_accuracy=(pi.arithmetic-r.low)/r.spread,
                growth=pi.growth,regime=regime,predicted_power=power,coefficient=limit)


def founder_mean(k,rule,m):
    # The first visit has a blank archive. One action, serving as the
    # only candidate record if the sign is produced endogenously.
    value=1.
    for correct,w,l in [(True,rule.cue,rule.high),(False,1-rule.cue,rule.low)]:
        pg=1-rule.flip if (correct or rule.write=="external") else rule.flip
        m_next=pg*m[:k]+(1.-pg)*m[k:]
        value+=w*float(binom.pmf(np.arange(1,k+1),k,-np.expm1(-l/k))@m_next)
    return value


def reverse_solve(t):
    n=len(t.death)
    ix=np.arange(n-1,-1,-1)
    other=Renewal(t.active[np.ix_(ix,ix)],t.death[ix],t.error)
    return mean_time(other,block=23,overwrite=True)[ix]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serial",action="store_true",help="compile without OpenMP")
    args=parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS","4")
    builder=Kernels(parallel=not args.serial)
    dest=Path("results/scaling")
    ps=designs()
    theory={d.name:describe(d) for d in ps}
    table(dest/"renewal_design.csv",theory.values())
    output=[]
    previous={}
    for k in (8,16,32,64,128,256,512,1024,2048,4096):
        current=[d for d in ps if k<=d.ceiling]
        parameters=[(d.rule,d.x) for d in current]
        print("Building",k,"for",len(current),"policies",flush=True)
        batch=builder.build(k,parameters)
        alternative=builder.build(k,parameters,cutoff=1.e-205) if k<=512 else None
        for j,(d,t) in enumerate(zip(current,batch)):
            prediction=theory[d.name]
            reversed_m=reverse_solve(t) if k<=512 or d.name=="critical" else None
            simple=reference=diff=None
            if k<=64:
                reference=CountChain(d.rule,k).transition(d.x)
                diff=float(abs(reference.active-t.active).max())
                simple=mean_time(reference)
            m=mean_time(t,block=32,overwrite=True)
            reverse_difference=(abs(m/reversed_m-1).max() if reversed_m is not None else None)
            cross_difference=abs(m/simple-1).max() if simple is not None else None
            cutoff_difference=None
            if alternative is not None:
                alt=mean_time(alternative[j],block=41,overwrite=True)
                cutoff_difference=abs(m/alt-1).max()
            v=prediction["v"]
            lnT=math.log(float(v*m[k//2-1]+(1-v)*m[k+k//2-1]))
            if lnT>425:
                raise ArithmeticError("raise coefficient resolution for this design")
            old=previous.get(d.name)
            output.append(dict(case=d.name,capacity=k,ln_mean=lnT,
                          ln_mean_founder=math.log(founder_mean(k,d.rule,m)),
                          power_local=(lnT-old)/math.log(2.) if old is not None else None,
                          exponent_local=math.log2(lnT/old) if old is not None else None,
                          ln_over_k=lnT/k,ln_over_cuberoot=lnT/k**(1/3),max_row_error=t.error,
                          reverse_relative=reverse_difference,cutoff_relative=cutoff_difference,
                          reference_relative=cross_difference,max_probability_difference=diff))
            previous[d.name]=lnT
            for err in [reverse_difference,cross_difference,cutoff_difference,diff]:
                if err is not None and err>2e-9:
                    raise ArithmeticError(f"inaccurate result {d.name} K={k}: {err}")
        del batch,alternative,t
        print("Completed",k,flush=True)
        table(Path(".build")/"renewal-progress.csv",output)
    table(dest/"renewal.csv",output)


if __name__=="__main__":
    main()
