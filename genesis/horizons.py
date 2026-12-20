"""Allocating repeated binary visits to learn an eligible fraction.

Assume independent fields with no false positives. H[j] bounds silence after
j visits conditional on eligibility. The second-hit design additionally
needs recurrence assumptions. See docs/theory/visit-{budget,risk}.md and
stationary-visits.md. Indices for fields start at 0, visit indices at 1.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import fsum,sqrt
from typing import Callable

import numpy as np

from .chain import positive
from .finite import integer
from .records import probability


def geometric(budget: int, visibility: float) -> np.ndarray:
    """H for a positive lower bound on effective visibility per visit."""
    b = integer(budget,"visit budget")
    e = probability(visibility)
    if e==1:
        return np.r_[1.,np.zeros(b)]
    return np.exp(np.log1p(-e)*np.arange(b+1,dtype=float))


def power(budget: int, exponent: float) -> np.ndarray:
    b = integer(budget,"visit budget")
    return np.arange(1,b+2,dtype=float)**(-positive(exponent,zero=True))


def checked(h) -> np.ndarray:
    """A monotone sequence of bounds starting at h[0]=1."""
    values = np.asarray(h)
    if values.dtype.kind not in "iuf" or values.ndim!=1 or values.size<2:
        raise ValueError("include age 0 and at least one later probability")
    v = values.astype(float,copy=False)
    if v[0]!=1. or v[-1]<0. or not np.all(np.isfinite(v)) or np.any(v[1:]>v[:-1]):
        raise ValueError("silence curve must be finite, nonnegative, nonincreasing and start at 1")
    return v


def hull(h):
    """Greatest convex minorant on the supplied grid and pooled drops.

    Return slopes separately to preserve exact ties and avoid tiny spurious
    differences after interpolating a long segment. Work back from the
    right endpoint when interpolating a chord near zero.
    """
    v = checked(h)
    initial = v[:-1]-v[1:]
    if np.all(initial[:-1]>=initial[1:]):
        return v.copy(),initial
    # Stack of vertex indices and outgoing drops. A disallowed dip in
    # the sequence of drops merges the two adjacent segments.
    ends = [0]
    slopes = []
    for i in range(1,len(v)):
        a = ends[-1]
        x = (v[a]-v[i])/(i-a)
        while slopes and slopes[-1]<x:
            slopes.pop()
            ends.pop()
            a = ends[-1]
            x = (v[a]-v[i])/(i-a)
        slopes.append(x)
        ends.append(i)
    widths = np.diff(ends)
    drops = np.repeat(np.array(slopes),widths)
    out = v.copy()
    for k in np.flatnonzero(widths>1):
        a,i = ends[k:k+2]
        out[a+1:i] = v[i]+slopes[k]*np.arange(i-a-1,0,-1)
    return out,drops


def _counts(d,b):
    if len(d)==0:
        return np.zeros(0,np.int64)
    q = np.sqrt(d)
    den = fsum(q)
    x = b*q/den
    # Guard a last-bit roundoff at one. The retained drops guarantee
    # the unrounded quota is at least 1 in exact arithmetic.
    n = np.maximum(1,np.floor(x).astype(np.int64))
    if n.sum()>b or np.any(n[:-1]<n[1:]):
        raise ArithmeticError("invalid allocation")
    return n


def depths(counts):
    """Yield (number of fields, assigned depth) groups, deepest first."""
    v = np.asarray(counts)
    if v.ndim!=1 or (len(v) and (v.dtype.kind not in "iu" or np.any(v<1)
                                  or np.any(v[1:]>v[:-1]))):
        raise ValueError("expected positive, nonincreasing integer counts")
    last = 0
    for j in range(len(v),0,-1):
        n = int(v[j-1])
        if n>last:
            yield n-last,j
        last = n


@dataclass(frozen=True,slots=True)
class Plan:
    upper: np.ndarray
    minorant: np.ndarray
    drops: np.ndarray
    counts: np.ndarray
    scale: float
    cap: int
    area: float

    @property
    def budget(self):
        return len(self.drops)

    @property
    def J(self):
        return len(self.counts)

    def summary(self):
        """Scales are rates up to constants. A scale is not an observed error."""
        return dict(budget=self.budget,first_fields=int(self.counts[0]) if self.J else 0,
                    first_visits=int(self.counts.sum()),first_max_depth=self.J,
                    first_scale=self.scale**2,first_upper=min(.25,2*self.scale**2),
                    stationary_cap=self.cap,stationary_scale=self.area/self.budget,
                    second_fields=return_count(self.budget,self.cap))


def plan(h) -> Plan:
    """Design for a hard visit budget B given h[0],...,h[B].

    Empty counts recommend a constant of one half. For nonempty counts
    the first-hit rule itself has risk at most 2*scale**2. To attain the
    extra cap in first_upper one can choose the better certified rule
    between it and a constant. No extra terminal zero is necessary.
    """
    v = checked(h).copy()
    c,d = hull(v)
    b = len(d)
    j = int(np.count_nonzero(d>=1./b))
    n = _counts(d[:j],b)
    m = int(np.argmax(b*c[1:]<=np.arange(1,b+1)))+1
    scale = fsum(np.sqrt(d[:j]))/sqrt(b)+c[j]
    if c[j]!=v[j] or b*c[m]>m:
        raise ArithmeticError("convex envelope error at cutoff")
    for a in (v,c,d,n):
        a.setflags(write=False)
    return Plan(v,c,d,n,float(scale),m,fsum(c[:m]))


def return_count(budget,cap):
    b = integer(budget,"visit budget")
    k = integer(cap,"return cap",1,b)
    return b if k==1 else b//2


@dataclass(frozen=True,slots=True)
class Observation:
    estimate: float
    visits: int
    fields: int
    positives: int
    reached_ceiling: bool


Probe = Callable[[int,int],int]


def _bit(probe: Probe,i: int,j: int) -> int:
    value = probe(i,j)
    if not isinstance(value,(int,np.integer,np.bool_)) or value not in (0,1):
        raise ValueError("a visit must return a binary observation")
    return int(value)


def first_hits(counts,probe: Probe) -> Observation:
    """Use fresh first-hit records. Skip later visits without replacing fields."""
    hits = np.zeros(len(counts),np.int64)
    fields = visits = 0
    for size,length in depths(counts):
        for i in range(fields,fields+size):
            for j in range(1,length+1):
                visits += 1
                if _bit(probe,i,j):
                    hits[j-1] += 1
                    break
        fields += size
    if not fields:
        return Observation(.5,0,0,0,False)
    x = fsum(hits/np.asarray(counts))
    return Observation(min(1.,x),visits,fields,int(hits.sum()),x>=1.)


def second_hits(budget,cap,probe: Probe) -> Observation:
    """Stop when n credits are reached, exactly realizing the clipped average.

    Credit one for each extra visit through the second hit or the cap.
    The final bit at the cap does not affect the credit, so skip that visit.
    Every visit made to a field is consecutive on the local schedule.
    """
    n = return_count(budget,cap)
    credit = visits = positives = 0
    for i in range(n):
        visits += 1
        if _bit(probe,i,1):
            positives += 1
            for j in range(1,cap+1):
                credit += 1
                if credit>=n:
                    return Observation(1.,visits,i+1,positives,True)
                if j<cap:
                    visits += 1
                    if _bit(probe,i,j+1):
                        break
    return Observation(credit/n,visits,n,positives,False)
