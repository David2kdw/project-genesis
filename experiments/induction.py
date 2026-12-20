"""Retrospective finite-time comparison with no refitting of parameters."""
from __future__ import annotations

import argparse
import ctypes as ct
import csv
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

from genesis.induction import Approx
from .numpy_kernel import DENSE,build_numpy_kernel
from .audience_plan import cases,OUT as INPUT
from .common import table

OUT = Path("results/induction")


@lru_cache
def library():
    dll = ct.CDLL(str(build_numpy_kernel(Path(__file__).with_suffix(".cpp"),"induction")))
    i,d = ct.c_int,ct.c_double
    dll.induction_cf.argtypes = [i,i,i,d,d,d,d,DENSE,DENSE]
    dll.induction_cf.restype = i
    return dll


def fast(a,theta):
    v = np.ascontiguousarray(theta,dtype=np.float64)
    if v.ndim!=1 or not np.isfinite(v).all() or v.size>10**6:
        raise ValueError("invalid quadrature")
    z = np.zeros((len(v),2))
    err = library().induction_cf(len(v),a.T,a.df,a.C,a.D,a.weight,a.discount,v,z)
    if err or not np.isfinite(z).all() or np.any((z*z).sum(1)>1.+1.e-9):
        raise ArithmeticError("characteristic function outside domain")
    return z[:,0]+1j*z[:,1]


def predict(args):
    m,T,K,obs = args
    c = m.predict(T,K,obs)
    a = Approx.start(m,T,K,obs)
    nodes = 96 if m.delta<0 else 320
    f = a.forecast(c["cut"],fast,nodes)
    diff = abs(a.at_cut(c["cut"],nodes//2,fast)-a.at_cut(c["cut"],nodes,fast))
    if diff>1.e-8:
        high = a.at_cut(c["cut"],2*nodes,fast)
        diff = abs(high-a.at_cut(c["cut"],nodes,fast))
        f = a.forecast(c["cut"],fast,2*nodes)
        nodes *= 2
    if diff>1.e-7:
        raise ArithmeticError("quadrature mismatch")
    return dict(cut=c["cut"],late=c["accuracy"],late_mean=c["alt_mean"],
                late_variance=c["alt_variance"],**f,nodes=nodes,numerical=diff)


def forecasts(workers,jobs):
    library()
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(predict,jobs))


def retrospective(workers):
    groups = {x.name():x for x in cases()[1]}
    files = []
    for filename in ("scores","distributions"):
        with (INPUT/(filename+".csv")).open(encoding="utf8") as f:
            files.append({(r["case"],int(r["T"]),r["observable"]):r for r in csv.DictReader(f)
                          if r["observable"] in ("ticket","people") and r["design"]!="prepare"
                          and r.get("arm","alt")=="alt"})
    score,distrib = files
    ids = list(score)
    jobs = [(groups[key].model,T,groups[key].K,obs) for key,T,obs in ids]
    for key,row in zip(ids,forecasts(workers,jobs)):
        m,T,obs = key
        c = groups[m]
        a,d = score[key],distrib[key]
        yield dict(case=m,k=c.model.k,K=c.K,T=T,design=a["design"],obs=obs,
                   observed=float(a["value"]),mcse=float(a["mcse"]),
                   observed_mean=float(d["mean"]),observed_variance=float(d["variance"]),**row)


if __name__=="__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers",type=int,default=1)
    table(OUT/"retrospective.csv",retrospective(ap.parse_args().workers))
