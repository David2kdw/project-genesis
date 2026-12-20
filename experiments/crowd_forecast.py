"""Compute and save limiting targets before new G4 samples."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import exp,expm1,log
from time import monotonic

import numpy as np

from genesis.crowding import services
from genesis.crowdclock import clocks
from genesis.passage import Window
from .common import table
from .assembly_panel import WEIGHT
from .crowd_panel import design,fields,OUT,METHODS
from .crowd_vertical import verticals,library


def targets(cells,method,spec):
    p = spec.p
    rho = p.perron()[0]
    lower,upper = spec.rates()
    gap = (upper-lower).sum()
    rate = .5*(lower+upper)
    z = rate.sum()
    chance = -expm1(-z)
    theta = p.theta@p.theta
    pair = 2*(p.reset*(p.same-p.base))**2/(p.d-1) if p.reader_law is None else None
    cc = p.contact_constant()
    mean,var = spec.amplitudes().sum(axis=1)
    shape = spec.shares(.08,38.,92.)
    coarse = spec.shares(.16,29.,64.)
    change = max(abs(x-coarse[k]) for k,x in shape.items())
    err = max(abs(shape[k]-chance) for k in ("route_total","partition_total"))
    if max(err,change)>1.e-7 or gap>1.e-11 or spec.budget()>1.e-17:
        raise ArithmeticError(f"review quadrature or schedules: {err} {change} {gap}")
    distinct = shape["distinct"]
    common = dict(rho=rho,relative=rho*p.success,depth=spec.T,first_service=spec.q[0],
                  simultaneous=rate[0],reader_first=rate[1],writer_first=rate[2],
                  rate=z,establish=chance,max_establish=-expm1(-upper.sum()),
                  one_origin=z*exp(-z)/chance,
                  one_offset=sum(exp(-z*(1-x))*(-expm1(-z*x)) for x in p.theta)/chance,
                  amplitude=mean,second=var+mean**2,cc=cc,gain=p.gain,match=theta,
                  root_cross=distinct,root_compatible=distinct*theta,root_work=distinct*p.gain,
                  root_reuse=pair*shape["repeated"] if pair is not None else None,
                  **shape,rate_gap=gap,schedule=spec.budget(),resolution=change,check=err)
    scale = rho**np.array([c.date for c in cells])/np.array([c.H for c in cells])
    F = spec.transforms(np.log(WEIGHT*scale)).sum(axis=0)
    phi = np.exp(-F[0])
    for j,c in enumerate(cells):
        x = scale[j]
        tp = phi[j]*(F[1,j]/WEIGHT)**2
        fixed = cc*(x*mean)**2
        yield dict(**fields(c,method),**common,scale=x,tilt=phi[j],tilt_pairs=tp,
                   tilt_compatible=tp*theta,fixed_cross=fixed,fixed_compatible=theta*fixed,
                   fixed_work=fixed*p.gain,fixed_reuse=(pair*(cc*x**2*var)**2
                                                      if pair is not None else None))


def forecast(args):
    config,cells = args
    start = monotonic()
    p = cells[0].rule
    depth = config["depth"]
    specs = services(p,depth)
    predictions,rows,profile = [],[],[]
    for method in METHODS:
        spec = specs[method]
        predictions.extend(targets(cells,method,spec))
        b = spec.arrivals
        for j in range(min(depth,300)):
            U,W,R = b.stock[j]
            extra = b.arrivals[j+1]
            profile.append(dict(case=cells[0].case,method=method,time=j,bare=U,writer=W,reader=R,
                                exposure=b.availability[j],family=spec.q[j],
                                joint=extra[0].sum(),from_reader=extra[1].sum(),
                                from_writer_blank=extra[2,0],from_writer_valid=extra[2,1]))
    timing = clocks(p,[c.H for c in cells],depth=depth,window=Window(**config["fourier"]),
                    lowest=config["lowest"],highest=config["highest"],joint=verticals)
    for method in METHODS:
        for c in cells:
            x = timing[method,c.H]
            for j,lo in enumerate(x["lower"]):
                rows.append(dict(cell=c.name,method=method,time=j,lower=lo,upper=x["upper"][j],
                                 inverted=int(x["covered"][j]),taylor=x["initial"][j],
                                 schedule=x["schedule"][j]))
    print(cells[0].case,len(rows),round(monotonic()-start,2),flush=True)
    return predictions,rows,profile


def run(workers):
    config,cells = design()
    library()
    groups = defaultdict(list)
    for c in cells:
        groups[c.case].append(c)
    with ProcessPoolExecutor(workers) as pool:
        parts = list(pool.map(forecast,[(config,b) for b in groups.values()]))
    for j,name in enumerate(("predictions","calendar","stock")):
        table(OUT/(name+".csv"),[r for part in parts for r in part[j]])


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
