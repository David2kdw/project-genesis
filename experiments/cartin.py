"""Audit printed formulae and compare an independent Solar geometry."""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import connected_components,dijkstra

from genesis.connectivity import grouped
from genesis.routes import upper
from . import cns5
from .common import table
from .observer import make_graph,ALPHA,OUT


# arXiv:1104.4012v1 Tables I, II. Counts in the first table include the Sun.
CA10 = {2.:(75,5),2.2:(153,5),2.4:(399,399),2.6:(476,476),2.8:(562,562)}
RATIOS = {2.3:(2.8850,8.9655),2.6:(1.6649,3.4845),2.9:(1.3050,2.2548)}
# arXiv:1404.0204v1 Fig. 4, 5481 systems with p=1
CA14 = {2.:91,3.:2111,4.:5138}
# arXiv:1501.05904v1 Table II and illustration on p.4
NAMES = ("bright","dim","multiple")
A = np.array([2074,1598,1575])
C = np.array([[.4905,-5.743,18.52],[.2351,-2.714,9.668],[.4896,-5.753,18.60]])
WEIGHT = np.array([.0232,.309,.0174])


def fitted(p,r):
    if not 0<=p<=1 or not 3.<=r<=7.:
        raise ValueError("out of reported fit domain")
    exponent = C @ np.array([r*r,r,1.])
    return A*p**exponent


def arithmetic():
    rows = []
    for p in (0.,.01,.1,.25,.5,.75,.9,1.):
        for r in sorted([x/10 for x in range(30,71)]+list(-C[:,1]/(2*C[:,0]))):
            counts = fitted(p,r)
            s = float(counts @ WEIGHT)
            rows.append(dict(p=p,range_pc=r,**dict(zip(NAMES,counts)),total=counts.sum(),
                             earlier_p1=CA14.get(r,"") if p==1 else "",
                             weighted=s,rule=1./s if s else "",rule_capped=1./max(1.,s)))
    table(OUT/"fit.csv",rows)
    s = float(A @ WEIGHT)
    def independent(x):
        return math.exp(A @ np.log1p(-x*WEIGHT))
    table(OUT/"arithmetic.csv",[
        dict(case=tag,weight_sum=s,x=x,mean=x*s,bern_null=independent(x),poisson=math.exp(-x*s))
        for tag,x in (("printed_rounded",.00171),("printed_fraction",1./585),
                      ("rule",1./s),("independent",upper(independent,ALPHA)),
                      ("poisson",-math.log(ALPHA)/s))])


def solar_distances(p,r):
    """Shortest Euclidean-length paths in any number of eligible legs."""
    g = make_graph(p,r)
    count,label = connected_components(g,directed=False)
    sizes = np.bincount(label)
    g.data[:] = np.linalg.norm(p[g.indices]-np.repeat(p,np.diff(g.indptr),axis=0),axis=1)
    routed = dijkstra(g,indices=0,directed=False)
    assert (np.isfinite(routed)==(label==label[0])).all()
    assert np.all(routed>=np.linalg.norm(p-p[0],axis=1)-1e-10)
    return dict(components=count,largest=sizes.max(),solar=sizes[label[0]],
                mean_size=sizes.mean()),routed


def samples(rows):
    shell = rows[rows[:,6]>=40.]
    inside = shell[:,6]>=1000/15
    keep = np.isnan(shell[:,1]) | (shell[:,2]==1)
    x = cns5.coordinates(shell)
    yield "all",x[inside],x[~inside]
    yield "primary",x[inside & keep],x[~inside & keep]
    # Group separately on each side so that adding outside vertices
    # preserves every inner centroid and every inner distance.
    yield "grouped",grouped(x[inside],.1),grouped(x[~inside],.1)


def geometry(filename):
    rows = cns5.verify(filename.read_bytes())
    comps,ratios = [],[]
    for kind,p,q in samples(rows):
        inner = np.vstack([np.zeros(3),p])
        full = np.vstack([inner,q])
        n = len(inner)
        _,d0 = solar_distances(inner,2.3)
        target = np.isfinite(d0)
        target[0] = False
        direct = np.linalg.norm(inner[target],axis=1)
        previous = np.full((2,len(direct)),np.inf)
        for r in sorted(set(CA10)|set(RATIOS)|set(CA14)):
            paths = []
            for outer,x in enumerate((inner,full)):
                info,d = solar_distances(x,r)
                inside = int(np.isfinite(d[:n]).sum())
                if outer and np.any(d[:n]>paths[0]+1e-10):
                    raise ArithmeticError("outer paths cannot remove access")
                paths.append(d[:n])
                ca10,s10 = CA10.get(r,("",""))
                base = dict(sample=kind,range_pc=r,boundary_pc=25 if outer else 15,
                            n=len(x),inner_n=n)
                comps.append(dict(**base,**info,inner_solar=inside,
                                  ca10_largest=ca10,ca10_solar=s10,
                                  ca14_solar=CA14.get(r,"")))
                if r in RATIOS:
                    y = d[:n][target]/direct
                    if not np.all(np.isfinite(y)) or np.any(y>previous[outer]+1e-10):
                        raise ArithmeticError("lost or lengthened a path")
                    previous[outer] = y
                    ratios.append(dict(**base,destinations=len(y),mean=y.mean(),
                                       maximum=y.max(),ca10_n=257,ca10_mean=RATIOS[r][0],
                                       ca10_max=RATIOS[r][1]))
    table(OUT/"solar.csv",comps)
    table(OUT/"geodesic.csv",ratios)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    parser.add_argument("--geometry",action="store_true",help="also calculate on CNS5")
    args = parser.parse_args()
    arithmetic()
    if args.geometry:
        geometry(args.path)
