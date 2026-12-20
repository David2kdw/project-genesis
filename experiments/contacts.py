"""E3c. Partial thermalization, reset geometry and time ceilings."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import exp,expm1

import numpy as np

from genesis.contacts import (contacts,graph,timing,reference,transfer,subset_loss,
                              geometric_set)
from genesis.reserve import Cycle,renyi
from genesis.thermal import expansion,optimum

from .common import table
from .thermal import LAWS,OUT,Z


def uniform_test(levels,waits):
    """Propagate uniform mass multiplied by realized exp(work), no log stability trick."""
    r=contacts(waits)
    d=levels.shape[1]
    p=np.full(d,1/d)
    a=p.copy()
    for j,x in enumerate(levels):
        p=p*x/a
        p=(1-r[j])*p+r[j]*p.sum()*x
        a=x
    return abs(float(np.sum(p/(d*a)))-1)


def audit():
    for i,(name,z,n) in enumerate(product(LAWS,Z,(1,2,4,7))):
        seed=9739800+i
        rng=np.random.default_rng(seed)
        p=LAWS[name]
        v=rng.dirichlet(np.full(len(p),1.7),size=n)
        for setting,t in (("unequal",np.exp(rng.uniform(-3,1.6,n))),
                          ("equal",np.full(n,.6)),
                          ("all",np.full(n,np.inf)),("none",np.zeros(n))):
            w=graph(t)
            axis,k=timing(t)
            lap=np.diag(w.sum(axis=1)+w.sum(axis=0))-w-w.T
            harmonic=axis@lap@axis
            err=abs(harmonic-1/k)
            if setting!="none":
                exact=np.linalg.solve(lap[1:-1,1:-1],-lap[1:-1,-1])
                err=max(err,abs(exact-axis[1:-1]).max())
            ideal=renyi(p,1/(1+z))
            exact=transfer(p,v,t,z)
            loss=subset_loss(p,v,t,z)
            ordinary,floor,_=geometric_set(p,v,t,z)
            factor=uniform_test(v,t)
            if setting=="all":
                control=abs(exact-Cycle.finite(p,v,.02).value(z)-.02)
            elif setting=="none":
                control=abs(exact)
            else:
                control=0.
            if max(err,abs(ideal-loss-exact),control,factor,floor-ordinary,ordinary-loss)>1.e-10:
                raise ArithmeticError("contact checks failed")
            yield dict(law=name,z=z,n=n,wait=setting,seed=seed,effective=k,
                       graph_error=err,work=exact,loss=loss,mean_action=ordinary,
                       lower=floor,subset_error=abs(ideal-loss-exact),uniform_error=factor,
                       limit_error=control)


def timed(group):
    name,z=group
    p=LAWS[name]
    single=optimum(p,1,z)
    slope=-expm1(-z*single.work)/z if z else single.work
    f=renyi(p,1/(1+z))
    a,_=expansion(p,z)
    rows=[]
    schedules=[("total",t,n) for t,n in product((.25,1.,4.,16.,64.),(1,2,4,8,16,32,64,128,256,512))]
    schedules+=[("each",t,n) for t,n in product((.25,1.,4.),(1,2,4,8,16,32,64,128,256,512))]
    for kind,t,n in schedules:
        total=t*n if kind=="each" else t
        waits=np.full(n,total/n)
        _,k=timing(waits)
        adjusted=transfer(p,reference(p,waits,z),waits,z)
        plain=transfer(p,reference(p,waits,z,adjusted=False),waits,z)
        floor=a/(2*(1+z)*k)
        bound=min(f-floor,slope*total)
        one=transfer(p,single.path[1:-1],[total],z)
        if max(adjusted,plain,one)>bound+1.e-11:
            raise ArithmeticError("time ceiling violated")
        rows.append(dict(law=name,z=z,mode=kind,scale=t,contacts=n,total=total,
                         effective=k,ideal=f,geometric=f-floor,short=slope*total,
                         best_bound=bound,one=one,adjusted=adjusted,plain=plain,
                         delta=adjusted-plain,loss=f-adjusted,leading=a,
                         scaled=(f-adjusted)*k/a,scaled_plain=(f-plain)*k/a))
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=1)
    args=parser.parse_args()
    table(OUT/"reset_check.csv",audit())
    with ProcessPoolExecutor(args.workers) as pool:
        rows=pool.map(timed,product(LAWS,Z))
        table(OUT/"reset.csv",(row for part in rows for row in part))
