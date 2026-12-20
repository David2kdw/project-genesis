"""Thin optional C++ bridge for aggregate percolation experiments."""
from __future__ import annotations

import ctypes
from dataclasses import dataclass
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.spatial import cKDTree

from genesis.finite import integer


@dataclass(frozen=True)
class Graph:
    first: np.ndarray
    dest: np.ndarray
    degree: np.ndarray

    @classmethod
    def from_arcs(cls,n,vertices,costs,limits):
        n = integer(n,"number of vertices",1,8192)
        edges = np.asarray(vertices)
        costs = np.asarray(costs,float)
        r = np.asarray(limits,float)
        if (edges.ndim!=2 or edges.shape[1]!=2 or len(edges)>10**7 or
                edges.dtype.kind not in "iu" or (edges<0).any() or (edges>=n).any()):
            raise ValueError("need a list of valid integer edges")
        if (costs.shape!=(len(edges),) or (costs<0).any() or not np.isfinite(costs).all()
                or r.ndim!=1 or not len(r) or (r<0).any() or not np.isfinite(r).all()):
            raise ValueError("need finite nonnegative costs and cutoffs")
        source,target = edges.T
        order = np.lexsort((target,costs,source))
        first = np.r_[0,np.bincount(source.astype(int),minlength=n).cumsum()].astype(np.int32)
        dest = target[order].astype(np.int32)
        degree = np.array([np.bincount(source[costs<=x].astype(int),minlength=n)
                           for x in r],dtype=np.int32)
        return cls(first,dest,degree)

    @classmethod
    def from_positions(cls,x,limits):
        x = np.asarray(x,float)
        pairs = cKDTree(x).query_pairs(max(limits),output_type="ndarray")
        d = np.linalg.norm(x[pairs[:,0]]-x[pairs[:,1]],axis=1)
        return cls.from_arcs(len(x),np.vstack((pairs,pairs[:,::-1])),np.tile(d,2),limits)


def compile_library():
    build = Path(".build")
    build.mkdir(exist_ok=True)
    source = Path(__file__).with_suffix(".cpp")
    target = build/"reach.so"
    with tempfile.TemporaryDirectory(dir=build) as temp:
        tmp = Path(temp)/"reach.so"
        subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-shared","-fPIC",
                        "-O3","-march=native","-Wall","-Wextra","-Wpedantic",
                        "-o",str(tmp),str(source)],check=True)
        tmp.replace(target)
    return target.resolve()


class Reach:
    def __init__(self,path):
        lib = ctypes.CDLL(str(path))
        def ptr(kind):
            return np.ctypeslib.ndpointer(dtype=kind,flags=["C_CONTIGUOUS","ALIGNED"])
        self.native = lib.reach
        self.native.restype = ctypes.c_int
        self.native.argtypes = [ctypes.c_int]*4+[ptr(np.int32)]*3+[ptr(np.float64)]*2+[ptr(np.int64)]

    def solve(self,g:Graph,marks,budgets):
        m = np.ascontiguousarray(marks,dtype=np.float64)
        rates = np.ascontiguousarray(budgets,dtype=np.float64)
        if m.shape!=g.dest.shape or g.dest.ndim!=1 or g.first.ndim!=1:
            raise ValueError("one mark per directed edge")
        if (rates.ndim!=1 or not len(rates) or np.isnan(rates).any()
                or (rates<0.).any() or g.degree.ndim!=2
                or g.degree.shape[1]!=len(g.first)-1 or
                max(g.degree.size,len(rates)*len(g.degree),len(g.dest))>100_000_000):
            raise ValueError("invalid grid")
        n = len(g.first)-1
        out = np.empty((len(g.degree),len(rates)),np.int64)
        status = self.native(n,len(m),len(g.degree),len(rates),g.first,g.dest,
                             g.degree,m,rates,out)
        if status or (out<n).any() or (out>n*n).any():
            raise ValueError(f"invalid directed graph or result, status {status}")
        return out
