"""Preassigned stationary histories and pilot-free reciprocal-tail surveys.

See docs/theory/{centered-visits,renewal-budget}.md. Independent design
randomness is required. Every call to probe(i,j) costs one visit, starting
with field 0, visit 1. An uncompleted adaptive field is excluded.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import ceil, floor, fsum, log, pi, sqrt
from typing import Iterable

from .finite import integer
from .horizons import Probe, _bit


C = 1. + log(2.)/2
Z2 = pi**2/6
FIXED = ("fixed", "center", "count")
METHODS = FIXED + ("recycle", "single", "block", "wait")


def periodic_record(word: Iterable[int]) -> tuple[int, ...]:
    """Convert a nonempty word by the finite stationary reduction.

    Returns synthetic periodic data. Do not substitute for the input for
    tasks such as diagnosing periodicity, drift or gap dependence.
    """
    w = tuple(word)
    m = len(w)
    if not m:
        raise ValueError("empty history")
    for x in w:
        if x not in (0, 1):
            raise ValueError("use zero and one")
    a = m//2
    left = next((i for i in range(a-1,-1,-1) if w[i]), None)
    right = next((i for i in range(a,m) if w[i]), None)
    if left is None or right is None:
        return tuple(int(i in (left,right)) for i in range(m))
    return tuple(int((i-left)%(right-left)==0) for i in range(m))


@dataclass(frozen=True, slots=True)
class Sizes:
    budget: int
    cap: int
    longest: int
    radius: int
    starts: int
    waits: int
    rounds: int


def sizes(budget: int, starts=None, waits=None) -> Sizes:
    b = integer(budget,"budget")
    l = max(1., log(b))
    m = floor(sqrt(b))
    q = floor(sqrt(b*l))
    k = floor(sqrt(l)) if starts is None else integer(starts,"starts",1,m)
    d = floor(l**.25) if waits is None else integer(waits,"waits")
    return Sizes(b,m,q,max(1,q//2),k,d,m//k)


@dataclass(frozen=True, slots=True)
class Window:
    length: int
    r: float = 0.
    offset: float = 0.  # coordinate of first date relative to origin


def window(s: Sizes, method: str, rng) -> Window:
    """Independent design draw, usable before visiting any field."""
    u = rng.random()
    if method in ("fixed","recycle"):
        return Window(min(s.cap, floor(1./(1.-u))))
    if method=="count":
        return Window(min(s.longest, floor(1./(1.-u*s.longest/(s.longest+1)))))
    if method=="center":
        r = .5/(1.-u*(1.-.5/s.radius))
        shift = rng.random()
        lo,hi = ceil(-r-shift),floor(r-shift)
        return Window(hi-lo+1,r,lo+shift)
    raise ValueError("unknown window type")


def layout(s: Sizes, method: str, rng):
    """All fixed record lengths and offsets before calling a probe."""
    if method not in FIXED:
        raise ValueError("requires a preassigned survey")
    left = s.budget
    records = []
    while left:
        w = window(s,method,rng)
        if w.length>left:
            break
        records.append(w)
        left -= w.length
    return records


def center_score(r, left, right):
    """None means that the given half of the window contains no hits."""
    if left is None and right is None:
        return 0.
    if left is None:
        return r+right
    if right is None:
        return r+left
    return (left+right)/2


def fixed_credit(s: Sizes, method: str, w: Window, word):
    if len(word)!=w.length:
        raise ValueError("incomplete record")
    if method=="fixed":
        return next((j+1 for j,x in enumerate(word) if x),0)
    if method=="count":
        n = sum(word)
        return (s.longest/(s.longest+1)*(w.length+1)/(n*Z2)) if n else 0.
    if method!="center":
        raise ValueError("unknown fixed method")
    left = right = None
    for j,x in enumerate(word):
        if x:
            where = j+w.offset
            if where<0.:
                left = -where
            elif right is None:
                right = where
    z = center_score(w.r,left,right)
    # Under stationarity the actual first date also has expectation
    # P(hit) = E(1/K). This saves the conversion for this term.
    return ((1.-.5/s.radius)*z + .75*word[0])/C


class _Incomplete(Exception):
    pass


def _adaptive(s: Sizes, method: str, next_bit, rng):
    if method=="recycle":
        for j in range(1, window(s,method,rng).length+1):
            if next_bit():
                return j
        return 0
    if method in ("block","single"):
        k = s.starts if method=="block" else 1
        hits = [j for j in range(1,k+1) if next_bit()]
        if not hits:
            return 0.
        # Internal waits telescope. No internal gap can exceed the cap.
        t = k
        while t-hits[-1]<s.cap:
            t += 1
            if next_bit():
                break
        return (t-hits[0])/k
    if method!="wait":
        raise ValueError("unknown adaptive method")
    if not any(next_bit() for _ in range(s.starts)):
        return 0.
    total = 0
    for _ in range(s.waits):
        for j in range(1,s.starts*s.rounds+1):
            if next_bit():
                break
        total += (j+s.starts-1)//s.starts
    return total/s.waits


@dataclass(frozen=True,slots=True)
class Completed:
    estimate: float
    raw: float
    visits: int
    completed: int
    discarded_visits: int


def completed(budget: int, method: str, probe: Probe, rng, *,
              starts=None, waits=None) -> Completed:
    """Project the mean credit of the completed records under a hard budget."""
    s = sizes(budget,starts,waits)
    visits = discarded = 0
    scores = []
    if method in FIXED:
        for i,w in enumerate(layout(s,method,rng)):
            word = [_bit(probe,i,j+1) for j in range(w.length)]
            visits += w.length
            scores.append(fixed_credit(s,method,w,word))
    else:
        while visits<s.budget:
            begin = visits

            def next_bit():
                nonlocal visits
                if visits==s.budget:
                    raise _Incomplete()
                visits += 1
                return _bit(probe,len(scores),visits-begin)

            try:
                scores.append(_adaptive(s,method,next_bit,rng))
            except _Incomplete:
                discarded = visits-begin
                break
    raw = fsum(scores)/len(scores) if scores else .5
    return Completed(min(1.,raw),raw,visits,len(scores),discarded)
