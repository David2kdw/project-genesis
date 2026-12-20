"""D2a Monte Carlo control. Generate full site trajectories forward from the oldest age."""
from __future__ import annotations

from itertools import combinations, product

import numpy as np

from genesis.relations import Relations
from .ages import NOISE, OUT, PATH
from .common import stats, table

SEED = 24861000
SAMPLES = 65536
BATCH = 4096


def path_sample(rng, g, design, timing, size):
    m,n = g.b.shape
    count = 1 if timing=="shared" else m
    if design=="binary":
        t = rng.integers(0,2,(size,count)).astype(float)
    else:
        t = rng.exponential(size=(size,count))
    t = np.broadcast_to(t,(size,m))
    order = np.argsort(-t, axis=1)
    t = np.take_along_axis(t, order, axis=1)
    length = t-np.column_stack((t[:,1:], np.zeros(size)))
    # Row-specific event times, always starting from the earliest recording.
    # Use an arbitrary, nonconstant initial field. Offset and order should cancel.
    theta = rng.normal(0,3,(size,n))
    shifts = rng.normal(0,7,(size,m))
    increments = np.sqrt(length[...,None])*rng.normal(size=(size,m,n))
    noise = np.sqrt(g.noise)*rng.normal(size=(size,m))
    left,right = g.b.argmin(axis=1),g.b.argmax(axis=1)
    record, direct = np.empty((size,m)),np.empty((size,m))
    row = np.arange(size)
    for i in range(m):
        ix = order[:,i]
        hi = theta[row,right[ix]]
        lo = theta[row,left[ix]]
        # The same unknown origin applies at both ends of each record.
        record[row,ix] = (hi+shifts[:,i])-(lo+shifts[:,i])+noise[:,i]
        direct[row,ix] = hi-lo+noise[:,i]
        theta += increments[:,i]
    # Reconstruct site levels with site zero grounded by least squares
    # on the recorded differences. Reverse alternating edge directions.
    mult = np.where(np.arange(m)%2==0,-1.,1.)
    fit = np.linalg.lstsq(mult[:,None]*g.b[:,1:],(record*mult).T,rcond=None)[0]
    check = np.max(np.abs(fit[0]-direct @ g.static))
    if check > 1.e-11:
        raise ArithmeticError(f"measurement origin or edge direction: {check}")
    return fit[0]+theta[:,0]-theta[:,1], check


def simulation():
    shapes = {"path":(5,PATH), "square":(4,[(0,2),(2,1),(1,3),(3,0)]),
              "clique":(5,list(combinations(range(5),2))),
              "pendant":(4,[(0,2),(1,2),(1,3),(2,3)])}
    for i,(name,design,timing) in enumerate(product(shapes,("binary","exponential"),("shared","iid"))):
        g = Relations(*shapes[name],noise=NOISE)
        h, q = (.5,.25) if design=="binary" else (1.,.5)
        theory = g.noise*g.resistance+2*h
        if timing=="iid":
            theory += 2*q*(g.resistance-1)
        rng = np.random.default_rng(SEED+i)
        outcomes = [path_sample(rng,g,design,timing,BATCH) for _ in range(SAMPLES//BATCH)]
        e = np.concatenate([x[0] for x in outcomes])
        risk = stats(e*e)
        z = (risk["mean"]-theory)/risk["mcse"]
        yield dict(graph=name, law=design, timing=timing, samples=len(e), seed=SEED+i,
                   resistance=g.resistance, theory=theory, mean=risk["mean"], se=risk["mcse"],
                   z=z, mean_error=e.mean(), max_residual=max(x[1] for x in outcomes))


if __name__=="__main__":
    data = list(simulation())
    table(OUT/"simulation.csv",data)
    print("Largest standardized discrepancy",max(data,key=lambda r:abs(r["z"])))
