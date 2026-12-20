"""Deterministic H1 bounds and resource comparisons."""
from __future__ import annotations

from itertools import product
from math import log
from pathlib import Path
import csv

from genesis.traffic import Blind,search,threshold_by_alphabet,floor_nats,density_floor,crossover
from .common import table

OUT = Path("results/traffic")


def resources():
    """Survey a fixed grid without interpreting grid frequencies as probabilities."""
    for h,L,g,R,v in product((0.,.25,.5,.75,1.),(.03,.1,.3,1.,3.),
                            (.75,.85,.9,.925,.95,.98,.99,.999),(.5,.8,.97,1.),(.5,1.)):
        z = Blind(h)
        best,last,bound,visits = search(z,L,g,R,v)
        direct = [threshold_by_alphabet(d,z,L,g,R,v) for d in range(2,65)]
        allow = [(x["nats"],x["d"]) for x in direct if x["nats"] is not None]
        n64,d64 = min(allow) if allow else (None,None)
        if best is None:
            if d64 is not None:
                raise ArithmeticError("feasible case below purported limit")
        else:
            if (bound<=best["nats"] or (n64 is not None and best["nats"]>n64+1.e-12)
                or (best["d"]<=64 and d64!=best["d"])):
                raise ArithmeticError("inconsistent optimum")
        b = best or {k:None for k in direct[0]}
        yield dict(retry=h,unit=L,g=g,reset=R,visibility=v,g_lower=z.lower_delivery(R*v),
                   possible=int(bool(best)),**b,last=last,tail=bound,probes=visits,d64=d64,nats64=n64)


def curves():
    """Vary retry and separately the required sustained density."""
    for i in range(101):
        h = i/100.
        z = Blind(h)
        f,q = floor_nats(h)
        m,x = floor_nats(h,relax=True)
        delivery = z.lower_delivery()
        yield dict(retry=h,quadratic=z.quadratic,nats=f,bits=f/log(2),d=round(1/q),
                   relaxed=m,high_mass=x,delivery=delivery,swap=crossover())


def density():
    for h in (0.,.5,1.):
        z = Blind(h)
        for i in range(100):
            m = i/100.
            b,f,d = density_floor(z,m)
            yield dict(retry=h,density=m,load=z.load(m),slope=b,nats=f,d=d)


def audit():
    with (OUT/"precision.csv").open(encoding="utf-8") as source:
        for row in csv.DictReader(source):
            j = int(row["loss_power"])
            if j>9:
                continue
            g = 1.-10.**(-j)
            r,last,bound,k = search(Blind(1.),.3,g,.97)
            yield dict(loss_power=j,size=r["d"],reference_size=row["size"],
                       shift=r["d"]-int(row["size"]),value=r["nats"],
                       reference=row["nats"],difference=r["nats"]-float(row["nats"]),
                       density=r["tangent"],probes=k,last=last,tail=bound)


def run():
    for name,func in (("resources",resources),("retry",curves),("density",density),("audit",audit)):
        table(OUT/(name+".csv"),func())


if __name__=="__main__":
    run()
