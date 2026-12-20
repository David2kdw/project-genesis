"""C4f. Draw the Solar component's size under three percolation assumptions."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from . import cns5,sky
from .common import table

OUT = Path("results/observer")
RANGES = (2.,2.3,2.5,3.,3.5,4.,5.)
M = 16384
ALPHA = .05
GAMMA = .01


def compile_library():
    build = Path(".build")
    build.mkdir(exist_ok=True)
    target = build/"observer.so"
    src = Path(__file__).with_suffix(".cpp")
    with tempfile.TemporaryDirectory(dir=build) as folder:
        tmp = Path(folder)/"observer.so"
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-shared","-fPIC",
                        "-O3","-Wall","-Wextra","-Wpedantic","-o",str(tmp),str(src)],
                       check=True)
        tmp.replace(target)
    return target.resolve()


def draw(library,graph,p,site,seed,samples):
    native = ctypes.CDLL(str(library)).component_sizes
    iptr = np.ctypeslib.ndpointer(dtype=np.int32,flags=["C_CONTIGUOUS","ALIGNED"])
    dptr = np.ctypeslib.ndpointer(dtype=np.float64,flags=["C_CONTIGUOUS","ALIGNED"])
    native.argtypes = [ctypes.c_int,ctypes.c_int,iptr,iptr,dptr,ctypes.c_int,
                       ctypes.c_uint64,ctypes.c_int,iptr]
    native.restype = ctypes.c_int
    if getattr(graph,"format",None)!="csr" or not isinstance(samples,(int,np.integer)):
        raise ValueError("need a CSR graph and integer trial count")
    n = graph.shape[0]
    p = np.ascontiguousarray(p,dtype=float)
    if (p.shape!=(n,) or graph.shape!=(n,n) or not 0<samples<2**31-1
            or not 0<n<=2000000 or graph.indptr.shape!=(n+1,)
            or graph.indptr[0]!=0 or not 0<=graph.indptr[-1]<2**31
            or graph.indptr[-1]!=len(graph.indices)):
        raise ValueError("invalid dimensions")
    counts = np.zeros(n,dtype=np.int32)
    status = native(n,graph.nnz,graph.indptr,graph.indices,p,int(site),seed,samples,counts)
    if status or counts.sum()!=samples:
        raise ValueError(f"percolation trial error {status}")
    return counts


def make_graph(points,r):
    edges = cKDTree(points).query_pairs(r,output_type="ndarray")
    n = len(points)
    upper = coo_matrix((np.ones(len(edges)),edges.T),shape=(n,n)).tocsr()
    graph = (upper+upper.T).tocsr()
    graph.sort_indices()
    return graph


def initialize(path,library):
    global _graphs,_lib
    _lib = library
    raw = sky.samples(cns5.verify(path.read_bytes()))["grouped"]
    x = np.vstack([np.zeros(3),raw])
    _graphs = {r:make_graph(x,r) for r in RANGES}


def experiment(job):
    r,mode,param,seed = job
    g = _graphs[r]
    n = g.shape[0]
    d = np.diff(g.indptr)
    neighbors = g.indices[:d[0]]
    _,labels = connected_components(g,directed=False)
    cap = int(np.sum(labels==labels[0]))-1
    reciprocal = float(np.sum(1/d[neighbors]))
    if mode=="split":
        p = -np.expm1(-param/d.clip(min=1))
        a = np.exp(-param*reciprocal)
        value = param
    else:
        value = (-np.expm1(np.log(.1)/d[0]) if param=="isolated10" else param)
        p = np.full(n,value)
        a = (1.-value)**int(d[0])
    size = 1 if mode!="split" and value==1. else M
    c = draw(_lib,g,p,mode=="sites",seed,size)
    if np.any(c[cap+1:]) or (size==1 and c[cap]!=1):
        raise ValueError("geometric access exceeded")
    err = (c[0]-size*a)/np.sqrt(size*a*(1-a)) if min(a,1.-a)*size>=10 else ""
    row = dict(range_pc=r,model=mode,design=param,parameter=value,seed=seed,samples=size,
               candidates=n-1,cap=cap,degree=int(d[0]),in_weight=reciprocal,
               zero_counts=int(c[0]),zero_rate=c[0]/size,exact_isolation=a,diagnostic=err)
    return row,c


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path",type=Path,default=cns5.DEFAULT)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    library = compile_library()
    jobs = []
    for r in RANGES:
        for mode in ("sites","bonds","split"):
            params = (1,3,6,12) if mode=="split" else (.1,.25,.5,.75,1.,"isolated10")
            for value in params:
                jobs.append((r,mode,value,14500000+len(jobs)))
    rows,hist = [],[]
    with ProcessPoolExecutor(max_workers=args.workers,initializer=initialize,initargs=(args.path,library)) as pool:
        for i,(row,c) in enumerate(pool.map(experiment,jobs)):
            if i%8==0:
                print(i,len(jobs),row,flush=True)
            rows.append(row)
            hist.append(c)
    table(OUT/"runs.csv",rows)
    np.savez_compressed(OUT/"sizes.npz",hist=np.array(hist),seed=[r["seed"] for r in rows])


if __name__=="__main__":
    main()
