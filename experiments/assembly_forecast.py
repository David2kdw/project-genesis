"""Forecasts of the G limiting law. No draws from finite-capacity trials."""
from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import ceil, log

import numpy as np

from genesis.origins import transform, weights
from genesis.passage import Window, calendar, moments, dynamics
from .assembly_panel import design, OUT, WEIGHT
from .common import table


def forecast(cell):
    p = cell.rule
    z = p.summary()
    grow = cell.growing
    theta = p.theta@p.theta
    pair = 2*(p.reset*(p.same-p.base))**2/(p.d-1) if p.reader_law is None else None
    second,mean,raw = moments(p) if grow else (None,None,None)
    shape = weights(p,low=40.,high=99.,step=4) if grow else {}
    check = weights(p,low=32.,high=76.,step=2) if grow else {}
    refine = max((abs(shape[k]-check[k]) for k in shape if
             k.startswith("share_") or k in ("distinct","one_pair","repeated")),default=None)
    row = dict(**cell.fields(),**z,match=theta,amplitude=mean,second=raw,refinement=refine)
    for name in ("share_simultaneous","share_reader","share_writer","share_total","one_pair",
                 "distinct","repeated","lower","upper","probability_gap","partition_gap",
                 "outside_distinct","outside_repeated"):
        row[name] = shape.get(name)
    for key in ("root_cross","root_compatible","root_work","root_reuse","scale","cc",
                "fixed_cross","fixed_compatible","fixed_work","fixed_reuse",
                "tilt","tilt_pairs","tilt_compatible"):
        row[key] = None
    if grow:
        scale = z["rho"]**cell.date/cell.H
        cc = p.contact_constant()
        argument = log(scale*WEIGHT)
        tr = transform(p,low=40.,high=6.,step=1,center=argument)
        index = np.flatnonzero(tr.axis==argument).item()
        phi = tr.phi[index]
        tilted_pairs = phi*(tr.intensity[index,:,1].sum()/WEIGHT)**2
        distinct = shape["distinct"]
        fixed = cc*(scale*mean)**2
        row.update(root_cross=distinct,root_compatible=distinct*theta,root_work=distinct*p.gain,
                   root_reuse=pair*shape["repeated"] if pair is not None else None,
                   scale=scale,cc=cc,fixed_cross=fixed,fixed_compatible=theta*fixed,
                   fixed_work=fixed*p.gain,tilt=phi,tilt_pairs=tilted_pairs,
                   tilt_compatible=tilted_pairs*theta,
                   fixed_reuse=(pair*(cc*scale**2*(raw-mean**2))**2
                                if pair is not None else None))
    return row


def timing(args):
    params,cells = args
    first = cells[0]
    stop = ceil(log(first.H*1.e5)/log(first.rule.perron()[0]))
    data = calendar({c.name:c.rule for c in cells},first.H,stop,window=Window(**params))
    out = []
    for name,x in data.items():
        for j in range(len(x.lower)):
            out.append(dict(curve=name,time=j,lower=x.lower[j],upper=x.upper[j],
                            smoothing_gap=x.upper[j]-x.lower[j],tail=x.window.tail,
                            alias=x.window.alias,initial=x.initial[j]))
    print(first.name,len(cells),len(out),flush=True)
    return out


def run(workers):
    cfg,cells = design()
    groups = defaultdict(list)
    for c in cells:
        if c.name==c.curve:
            groups[dynamics(c.rule),c.power].append(c)
    OUT.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(workers) as pool:
        table(OUT/"predictions.csv",pool.map(forecast,cells))
        data = pool.map(timing,[(cfg["fourier"],cs) for cs in groups.values()])
        table(OUT/"calendar.csv",(row for batch in data for row in batch))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args().workers)
