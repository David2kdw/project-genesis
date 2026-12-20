"""What can the first few hops of an observer's graph tell us?"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.special import betaincinv

from .routes import Exposure


def first_masses(graph,p,site=False):
    """P(K=0), P(K=1), P(K=2) exactly up to floating-point rounding.

    Symmetric geometric graph rooted at vertex zero. For site mode p[i]
    is availability of i (root always open). Otherwise each potential
    incoming link i -> j succeeds independently with probability p[i].
    If p is constant, the root's set has the undirected bond law too.
    """
    g = graph.tocsr()
    n = g.shape[0]
    p = np.asarray(p,dtype=float)
    if (n<1 or g.shape!=(n,n) or p.shape!=(n,) or
            not np.all((p>=0)&(p<=1)) or (g!=g.T).nnz
            or np.any(g.diagonal()!=0) or not g.has_canonical_format or np.any(g.data==0)):
        raise ValueError("need simple symmetric graph and per-vertex probabilities")
    def neighbors(i):
        return set(g.indices[g.indptr[i]:g.indptr[i+1]].tolist())
    root = neighbors(0)
    near = {0:root,**{i:neighbors(i) for i in root}}
    for i in root:
        for j in near[i]:
            if j not in near:
                near[j] = neighbors(j)
    q = (1.-p).tolist()
    p = p.tolist()
    def closed(s):
        # Outside senders on separate arcs count with multiplicity.
        # A closed site blocks all its arcs in a single test.
        if site:
            return math.prod(q[v] for v in sorted(set.union(*(near[u] for u in s))-s))
        return math.prod(q[v] for u in sorted(s) for v in sorted(near[u]-s))

    def pairs():
        for i in sorted(root):
            for j in sorted((root | near[i]) - {0,i}):
                if j in root and i>j:
                    continue
                if site:
                    inside = p[i]*p[j]
                else:
                    a,b = p[i],p[j] if j in root else 0.
                    inside = a*b
                    if j in near[i]:
                        inside += a*(1-b)*p[j]+(1-a)*b*p[i]
                yield inside*closed({0,i,j})
    return np.array([closed({0}), math.fsum(p[i]*closed({0,i}) for i in root),
                     math.fsum(pairs())])


@dataclass(frozen=True)
class Refined:
    short: Exposure
    long: Exposure
    empirical: Exposure | None
    dkw_short: Exposure
    dkw_long: Exposure
    bin_short: Exposure
    bin_long: Exposure
    points: int
    tail: int
    eps: float


def thresholds(cap):
    """Fine below 16, then alternating increments on a doubling scale."""
    grid = list(range(3,min(cap,17)))
    k = 16
    while k<cap:
        for x in (k*3//2,k*2):
            if x<cap:
                grid.append(x)
        k *= 2
    return np.asarray(grid,dtype=int)


def binomial_band(total,successes,error):
    """Two-sided, equal tail binomial bounds by numerical beta inversion."""
    k = np.asarray(successes)
    if (total<1 or np.any(k<0) or np.any(k>total) or not 0.<error<1.
            or k.dtype.kind not in "iu"):
        raise ValueError("invalid trials, counts or error probability")
    # Using a clipped positive beta parameter avoids NaNs at the endpoints.
    a = np.where(k==0,0.,betaincinv(np.maximum(k,1),total-k+1,error/2))
    b = np.where(k==total,1.,1.-betaincinv(np.maximum(total-k,1),k+1,error/2))
    return a,b


def refine(histogram,first,error=.01,deterministic=False):
    """Three approaches after fixing exact probabilities up to K=2.

    Treat DKW and binomial envelopes as separate statements at level
    1-error. Do not intersect without further allowance for multiplicity.
    """
    h = np.asarray(histogram)
    v = h.size-1
    p = np.asarray(first,dtype=float)
    if (v<3 or h.ndim!=1 or h.dtype.kind not in "iu" or np.any(h<0)
            or p.shape!=(3,) or not np.all(p>=0.) or np.sum(p)>1.+1e-12
            or np.any((p==0.) & (h[:3]>0)) or not 0.<error<1.):
        raise ValueError("need compatible histogram, cap >=3, first masses and error")
    tail_mass = max(0.,1.-math.fsum(p))
    n = int(h[3:].sum())
    if (tail_mass==0. and n>0) or (deterministic and (n==0 or h[-1]!=n or tail_mass!=1.)):
        raise ValueError("incompatible exact information")
    def law(cdf):
        return Exposure(np.r_[p,tail_mass*np.diff(np.r_[0.,cdf,1.])])
    short = law(np.ones(v-3))
    long = law(np.zeros(v-3))
    grid = thresholds(v)
    if deterministic:
        return Refined(short,long,long,long,long,long,long,0,n,0.)
    if n==0:
        return Refined(short,long,None,short,long,short,long,len(grid),n,1.)
    cum = np.cumsum(h[3:-1])
    c = cum/n
    empirical = law(c)
    eps = min(1.,math.sqrt(math.log(2./error)/(2*n)))
    # Among all compatible CDFs, the largest can jump immediately to
    # the next tested upper bound. The smallest waits until each test.
    a,b = binomial_band(n,cum[grid-3],error/max(1,len(grid)))
    key = np.arange(3,v)
    lower = np.r_[0.,a][np.searchsorted(grid,key,side="right")]
    higher = np.r_[b,1.][np.searchsorted(grid,key,side="left")]
    return Refined(short,long,empirical,
                   law(np.minimum(c+eps,1.)),law(np.maximum(c-eps,0.)),
                   law(higher),law(lower),len(grid),n,eps)
