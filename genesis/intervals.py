"""Poisson spells on a finite, irregular grid with independent recoveries.

Indices are zero-based here. Bit i is visit i, so table[5] is the probability
of hits on 0 and 2 only. w[i,j] counts spells eligible exactly from i to j
inclusive. Small calendars only. See docs/theory/intervals.md for assumptions.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import isfinite

import numpy as np

from .finite import integer

MAX_VISITS = 9


def _matrix(w):
    x = np.asarray(w,dtype=float)
    if (x.ndim!=2 or x.shape[0]!=x.shape[1] or not 1<=len(x)<=MAX_VISITS
            or not np.isfinite(x).all() or (x<0).any() or np.tril(x,-1).any()):
        raise ValueError("expected nonnegative finite upper triangle of interval means")
    return x


def _detection(q,m):
    p = np.asarray(q,dtype=float)
    if p.ndim==0:
        p = np.full(m,float(p))
    if p.shape!=(m,) or not np.isfinite(p).all() or (p<=0).any() or (p>1).any():
        raise ValueError("supply a probability in (0,1] for each date")
    return p


def _table(table):
    t = np.asarray(table,dtype=float)
    n = t.shape[-1] if t.ndim else 0
    if (not 2<=n<=1<<MAX_VISITS or n&(n-1) or not np.isfinite(t).all() or
            (t<0).any() or np.any(abs(t.sum(axis=-1)-1)>2.e-12)):
        raise ValueError("expected a probability table on nonempty calendars")
    return t,n.bit_length()-1


@lru_cache(maxsize=MAX_VISITS)
def matrices(m):
    """Row vector x @ void gives silence probabilities. B @ alt gives h."""
    m = integer(m,"visits",1,MAX_VISITS)
    u = np.arange(1<<m)
    v = u[:,None] & u[None,:]
    void = (v==0).astype(float)
    sign = np.array([0]+[1 if i.bit_count()%2 else -1 for i in range(1,1<<m)])
    alt = (v==u[:,None])*sign[:,None]
    void.setflags(write=False)
    alt.setflags(write=False)
    return void,alt


def log_void(table):
    """Require nonzero full silence. Use the smaller tail before taking logs."""
    t,m = _table(table)
    if np.any(t[...,0]<=0):
        raise ValueError("full silence is absent, cannot form finite log voids")
    v = matrices(m)[0]
    z = t@v
    return np.where(z<.5,-np.log(z),-np.log1p(-np.minimum(.75,t@(1.-v))))


def overlaps(table):
    """Vector of observed h values. Negative entries possible on empirical tables."""
    b = log_void(table)
    return b@matrices(b.shape[-1].bit_length()-1)[1]


def coverage(w):
    """Mean number of spells spanning each date pair, including diagonals."""
    x = _matrix(w)
    return np.triu(x.cumsum(axis=0)[:,::-1].cumsum(axis=1)[:,::-1])


def difference(c):
    """Inverse differences, without truncating negative empirical estimates."""
    a = np.asarray(c,dtype=float)
    if a.ndim<2 or a.shape[-1]!=a.shape[-2] or not np.isfinite(a).all():
        raise ValueError("expected square, finite coverage matrices")
    z = a.copy()
    z[...,1:,:] -= a[...,:-1,:]
    z[...,:,:-1] -= z[..., :,1:].copy()
    return np.triu(z)


def rival(w,q,r):
    """Every single and pair law preserved when common q is raised by factor r."""
    x = _matrix(w)
    if (not isfinite(q) or not isfinite(r) or r<1 or q<=0 or r*q>1):
        raise ValueError("require r>=1 and 0<r*q<=1")
    return (x+(r-1)*np.diag(np.diag(coverage(x))))/r**2,r*q


def marked(w,q):
    """Mean of independent counts by nonempty successful-date mask."""
    x = _matrix(w)
    m = len(x)
    p = _detection(q,m)
    v = np.zeros(1<<m)
    for i in range(m):
        a = np.ones(1)
        for j in range(i,m):
            a = np.concatenate((a*(1-p[j]),a*p[j]))
            if x[i,j]:
                v[np.arange(1,len(a))<<i] += x[i,j]*a[1:]
    if not np.isfinite(v).all():
        raise ValueError("too much total intensity for floating point")
    return v


def combine(v):
    """Add independent Poisson masks by OR, avoiding subtraction of near equals.

    This direction permits arbitrary nonempty footprints including interrupted
    emission, with v[0]=0 by convention.
    """
    a = np.asarray(v,dtype=float)
    if (a.ndim!=1 or len(a)<2 or len(a)>1<<MAX_VISITS or len(a)&(len(a)-1)
            or not np.isfinite(a).all() or np.any(a<0) or a[0]!=0):
        raise ValueError("expected nonnegative mask intensities, starting with zero")
    k = np.arange(len(a))
    p = np.zeros(len(a))
    p[0] = 1.
    for j in np.flatnonzero(a):
        hit = -np.expm1(-a[j])
        p = np.exp(-a[j])*p+hit*np.bincount(k|j,weights=p,minlength=len(a))
    return p/p.sum()


def forward(w,q):
    return combine(marked(w,q))


def _inverse(h,p):
    m = len(p)
    c = np.zeros((m,m))
    for i in range(m):
        c[i,i] = h[1<<i]/p[i]
        for j in range(i+1,m):
            c[i,j] = h[(1<<i)|(1<<j)]/(p[i]*p[j])
    return difference(c)


def inverse(table,q):
    """Unconstrained (possibly signed) intensity inverse assuming known q."""
    t,m = _table(table)
    if t.ndim!=1:
        raise ValueError("expected a single calendar")
    return _inverse(overlaps(t),_detection(q,m))


@dataclass(frozen=True, slots=True)
class Solution:
    minimum: np.ndarray
    maximum: np.ndarray
    at_maximum: np.ndarray
    crossed: tuple[int,...]


def identify(table,*,common=True,tol=1.e-10):
    """Sharp marginal q ranges and one joint fit, under the population model.

    A zero infimum excludes zero. Minima need not be jointly feasible for
    distinct recoveries. Tolerance is absolute on the h and w scales. Extremely
    low detection can require greater precision. Not a sampling test.
    """
    t,m = _table(table)
    if t.ndim!=1 or not isfinite(tol) or tol<0:
        raise ValueError("expected one table and nonnegative tolerance")
    h = overlaps(t)
    ratios = {}
    for i,j,k in combinations(range(m),3):
        pair = (1<<i)|(1<<k)
        if h[pair]>tol:
            den,val = h[pair],h[pair|(1<<j)]
            if val<=0 or val>den+tol:
                raise ValueError("impossible or unresolved middle detection")
            if j not in ratios or den>ratios[j][0]:
                ratios[j] = den,min(1.,val/den)
    p = np.ones(m)
    if common and ratios:
        p[:] = max(ratios.values())[1]
    else:
        for j,(_,q) in ratios.items():
            p[j] = q
    for a in range(1,1<<m):
        if a.bit_count()<3:
            continue
        i,k = (a&-a).bit_length()-1,a.bit_length()-1
        v = h[(1<<i)|(1<<k)]
        for j in range(i+1,k):
            if a&(1<<j):
                v *= p[j]
        if abs(h[a]-v)>tol:
            raise ValueError("higher overlaps violate interval recovery")
    w = _inverse(h,p)
    if np.min(w)<-tol:
        raise ValueError("negative interval intensity")
    low = p.copy()
    if common and not ratios:
        b = np.diag(w)
        first = h[1<<np.arange(m)]
        use = first>tol
        low[:] = max(0.,float(np.max(1.-b[use]/first[use],initial=0.)))
    elif not common:
        for j in range(m):
            if j in ratios:
                continue
            half = p.copy()
            half[j] = .5
            d = _inverse(h,half)-w
            z = d < -tol
            low[j] = 1./(1.+np.min(np.maximum(0.,w[z])/(-d[z]))) if z.any() else 0.
    return Solution(low,p,w,tuple(sorted(ratios)))
