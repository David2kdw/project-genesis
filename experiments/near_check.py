"""Independent explicit edge-state check of a large K=2 residual at 2 pc."""
from __future__ import annotations

import argparse
import csv
import itertools
import math
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import dijkstra
from scipy.stats import binomtest

from . import cns5,sky
from .common import table
from .observer import make_graph,OUT


def propagate(keep,u,v,n):
    """Synchronous expansion for three rounds on an explicit batch of masks."""
    reached = np.zeros((n,len(keep)),dtype=bool)
    reached[0] = True
    for _ in range(3):
        new = reached.copy()
        for i,(a,b) in enumerate(zip(u,v)):
            new[a] |= reached[b] & keep[:,i]
            new[b] |= reached[a] & keep[:,i]
        reached = new
    return np.minimum(3,reached.sum(axis=0)-1)


def check(filename):
    seed,rep = 14500011,14600011
    points = np.vstack([np.zeros(3),sky.samples(cns5.verify(filename.read_bytes()))["grouped"]])
    graph = make_graph(points,2.)
    mask = dijkstra(graph,unweighted=True,indices=0)<=3
    g = graph[mask][:,mask]
    u,v = np.nonzero(np.triu(g.toarray(),1))
    m,n = len(u),g.shape[0]
    if m!=14 or n!=10:
        raise ValueError("unexpected ball")
    p = 1.-.1**(1/g.indptr[1])
    bits = np.array(list(itertools.product((0,1),repeat=m)),dtype=bool)
    count = propagate(bits,u,v,n)
    opened = bits.sum(axis=1)
    weights = p**opened * (1.-p)**(m-opened)
    law = np.array([math.fsum(weights[count==i]) for i in range(4)])
    with (OUT/"local.csv").open(encoding="utf8") as f:
        row = next(r for r in csv.DictReader(f) if int(r["seed"])==seed)
    np.testing.assert_allclose(law[:3],[float(row[k]) for k in ("p0","p1","p2")],rtol=1e-12)
    with np.load(OUT/"sizes.npz") as z:
        h = z["hist"][z["seed"]==seed][0]
    initial = np.r_[h[:3],h[3:].sum()]
    rng = np.random.Generator(np.random.PCG64(rep))
    fresh = np.zeros(4,dtype=np.int64)
    for _ in range(64):
        sizes = propagate(rng.random((16384,m))<p,u,v,n)
        fresh += np.bincount(sizes,minlength=4)
    def report(name,seed,data):
        total = int(data.sum())
        for i,q in enumerate(law):
            yield dict(method=name,seed=seed,sites=n,edges=m,masks=2**m,trials=total,
                       count=str(i) if i<3 else "3+",prob=q,draws=data[i],
                       z=(data[i]-total*q)/math.sqrt(total*q*(1-q)),
                       two_sided=binomtest(data[i],total,q).pvalue)
    table(OUT/"near_check.csv",[*report("original",seed,initial),*report("synchronous",rep,fresh)])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    check(parser.parse_args().path)
