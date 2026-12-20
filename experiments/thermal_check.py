"""Independent high-precision scalar shooting for symmetric groups, E3b."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import mpmath as mp

from genesis.thermal import optimum,expansion
from .common import table


OUT=Path("results/thermal")


def logistic(l):
    return 1/(1+mp.exp(-l))


def logit(a):
    return mp.log(a/(1-a))


def shoot(contrast,dimension,edges,label,digits=64):
    """Eliminate every interior logit using stationarity, then match the end."""
    with mp.workdps(digits):
        d=mp.mpf(dimension)
        z0=mp.log(contrast)/(2*mp.log(d-1))-1
        z=z0+mp.mpf(label[1:]) if label.startswith("c") else mp.mpf(label)
        beta=1+z
        a=logistic(mp.log(contrast)/beta-mp.log(d-1))
        b=1/d
        start,end=logit(a),logit(b)
        t=mp.asin(mp.sqrt(a))
        distance=2*(t-mp.asin(mp.sqrt(b)))
        first=logit(mp.sin(t-distance/(2*edges))**2)

        def run(l,keep=False):
            prev=start
            nodes=[prev,l]
            for _ in range(1,edges):
                x=logistic(l)
                if z:
                    incoming=logistic(beta*prev-z*l)
                    outgoing=(x+z*incoming)/beta
                    nxt=l-(logit(outgoing)-l)/z
                else:
                    nxt=l-(logistic(prev)-x)/(x*(1-x))
                prev,l=l,nxt
                nodes.append(l)
            return nodes if keep else l-end

        initial=mp.findroot(lambda l: run(l),(first,(first+start)/2),tol=mp.mpf(10)**(-digits+13),
                            maxsteps=40,verify=True)
        path=run(initial,True)
        resid=abs(path[-1]-end)
        if resid>mp.mpf(10)**(-digits+18) or any(x<=y for x,y in zip(path,path[1:])):
            raise ArithmeticError("shooting produced invalid path")
        path[-1]=end
        mass=list(map(logistic,path))
        if z:
            terms=[mp.log(y*(x/y)**beta+(1-y)*((1-x)/(1-y))**beta)/z
                   for x,y in zip(mass,mass[1:])]
        else:
            terms=[x*mp.log(x/y)+(1-x)*mp.log((1-x)/(1-y)) for x,y in zip(mass,mass[1:])]
        value=mp.fsum(terms)
        lead=beta*distance**2/2
        cubic=distance**2*mp.log(b*(1-b)/(a*(1-a)))
        correction=-beta*(2*beta-1)*cubic/12
        source=[contrast/(contrast+dimension-1)]+[1/(contrast+dimension-1)]*(dimension-1)
        obj=optimum(source,edges-1,float(z))
        c1,c2=expansion(source,float(z))
        discrepancy=max(abs(float(x)-row[0]) for x,row in zip(mass,obj.path))
        c2obs=edges*(edges*value-lead)
        return dict(d=dimension,contrast=contrast,edges=edges,label=label,z=float(z),
                    leading=float(lead),second=float(correction),observed=float(c2obs),
                    third=float(edges*(c2obs-correction)),first=mp.nstr(mass[1],32),
                    high_precision=mp.nstr(value,36),terminal_residual=mp.nstr(resid,7),
                    max_path_gap=discrepancy,loss_gap=abs(float(value)-obj.loss),
                    c1_gap=abs(float(lead)-c1),c2_gap=abs(float(correction)-c2))


def compute(pair):
    return shoot(*pair)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=1)
    args=p.parse_args()
    jobs=[(contrast,d,edges,label) for d,contrast,labels in (
              (4,97,("0","c-.2","c0","c+.2","2")),
              (5,46,(".1","c0","1")))
          for label,edges in product(labels,(2,4,8,16,32,64,128,256,512))]
    with ProcessPoolExecutor(args.workers) as pool:
        table(OUT/"shoot.csv",pool.map(compute,jobs))
