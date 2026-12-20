"""C4g. Exact small components and two refined tail envelopes."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np

from genesis.near import first_masses,refine
from genesis.routes import upper,Moments
from . import cns5,sky
from .common import table
from .observer import make_graph,ALPHA,GAMMA,OUT


def measure(filename):
    x = np.vstack([np.zeros(3),sky.samples(cns5.verify(filename.read_bytes()))["grouped"]])
    graphs = {}
    with (OUT/"runs.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    result = []
    for row in rows:
        r = float(row["range_pc"])
        if r not in graphs:
            graphs[r] = make_graph(x,r)
        g = graphs[r]
        d = np.diff(g.indptr)
        if d[0]!=int(row["degree"]):
            raise ValueError("changed solar degree")
        mode = row["model"]
        if mode=="split":
            p = -np.expm1(-float(row["parameter"])/d.clip(min=1))
        else:
            value = (-np.expm1(np.log(.1)/d[0]) if row["design"]=="isolated10"
                     else float(row["parameter"]))
            p = np.full(len(d),value)
        a,b,c = first_masses(g,p,mode=="sites")
        if abs(a-float(row["exact_isolation"]))>1e-10:
            raise ValueError("changed isolation probability")
        result.append(dict(seed=row["seed"],p0=repr(float(a)),p1=repr(float(b)),p2=repr(float(c))))
    table(OUT/"local.csv",result)


def analyse():
    def read(file):
        with (OUT/file).open(encoding="utf8") as f:
            return list(csv.DictReader(f))
    rows = read("runs.csv")
    fixed = read("local.csv")
    primary = read("limits.csv")
    with np.load(OUT/"sizes.npz") as f:
        hist,ids = f["hist"],f["seed"]
    nmodels = sum(int(r["samples"])>1 for r in rows)
    results = []
    for row,local,lim,h,key in zip(rows,fixed,primary,hist,ids,strict=True):
        if not row["seed"]==local["seed"]==lim["seed"]==str(key):
            raise ValueError("incompatible ordering")
        v = int(row["cap"])
        first = np.array([float(local[k]) for k in ("p0","p1","p2")])
        samples = int(row["samples"])
        env = refine(h[:v+1],first,GAMMA/nmodels,deterministic=samples==1)
        def diagnostic(i):
            p = first[i]
            if min(p,1-p)*samples<10:
                return ""
            return (h[i]-samples*p)/math.sqrt(samples*p*(1-p))
        base = {k:row[k] for k in ("seed","range_pc","model","design","cap")}
        a,b,c = first
        def u(obj):
            return upper(obj.null,ALPHA)
        def priv(e,i):
            return upper(lambda f: Moments(v,e.mean,a).private(f)[i],ALPHA)
        if env.empirical is None:
            raise ValueError("no tail sample, cannot produce point estimate")
        result = dict(**base,atom=a,p1=b,p2=c,z1=diagnostic(1),z2=diagnostic(2),
                      n_tail=env.tail,epsilon=env.eps,grid=env.points,
                      initial=lim["U"],initial_lo=lim["U_lo"],initial_hi=lim["U_hi"],
                      local_lo=u(env.long),local_hi=u(env.short),refined=u(env.empirical),
                      dkw_lo=u(env.dkw_long),dkw_hi=u(env.dkw_short),
                      bin_lo=u(env.bin_long),bin_hi=u(env.bin_short),
                      pbin_lo=priv(env.bin_long,0),pbin_hi=priv(env.bin_short,1))
        for method in ("dkw","bin"):
            if not (result["local_lo"]-1e-11 <= result[method+"_lo"] <= result["refined"]+1e-11
               and result["refined"]-1e-11 <= result[method+"_hi"] <= result["local_hi"]+1e-11):
                raise ArithmeticError("inconsistent bounds")
        results.append(result)
    table(OUT/"scarce.csv",results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    parser.add_argument("--measure",action="store_true",help="recompute local masses from CNS5")
    args = parser.parse_args()
    if args.measure:
        measure(args.path)
    analyse()


if __name__=="__main__":
    main()
