"""Two partially preserved histories, ordered jobs and unordered encounters.

See theory/39-41. Counting endpoints in time order is a device of the
experimenter. The independent check 'from_contacts' gets no timestamps.
"""
from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import exp, expm1, sqrt

import numpy as np
from scipy.integrate import quad


def blocks(adjacency):
    """Connected unit interval graph -> ordered twin blocks, either way round.

    Try every candidate first vertex. Simpler than a linear-time algorithm.
    The vertices may be arbitrary hashable names. Among one BFS level,
    counts in the previous and next levels fix order up to true twins.
    """
    n = len(adjacency)
    for root in adjacency:
        distance = {root: 0}
        todo = deque([root])
        while todo:
            u = todo.popleft()
            for v in adjacency[u]:
                if v not in distance:
                    distance[v] = distance[u]+1
                    todo.append(v)
        if len(distance) != n:
            raise ValueError("connected input required")

        def key(u):
            return (distance[u], -sum(distance[v] < distance[u] for v in adjacency[u]),
                    sum(distance[v] > distance[u] for v in adjacency[u]))

        names = sorted(adjacency, key=key)
        rank = {x: i for i, x in enumerate(names)}
        result = []
        last = None
        for u in names:
            nbrs = adjacency[u] | {u}
            places = [rank[v] for v in nbrs]
            if len(places) != max(places)-min(places)+1:
                break
            if nbrs != last:
                result.append([])
            result[-1].append(u)
            last = nbrs
        else:
            return result
    raise ValueError("no unit interval order")


def from_contacts(adjacency, earlier, x, y):
    """Direction or None from a connected, induced local question graph.

    'earlier' lists known ordered comparisons (first before second),
    potentially including additional names outside the induced graph.
    Requires a full one-hop neighborhood of the requested edge or more.
    """
    parts = blocks(adjacency)
    rank = {u: i for i, group in enumerate(parts) for u in group}
    local = [(u, v) for u, v in earlier if u in rank and v in rank]
    if rank[x] != rank[y]:
        for u, v in local:
            if rank[u] != rank[v]:
                return (rank[x] < rank[y]) == (rank[u] < rank[v])
        return None

    for src, dst in ((x, y), (y, x)):
        reachable = {src}
        while True:
            more = {v for u, v in local if u in reachable and rank[v] == rank[src]}
            if dst in more:
                return src == x
            if more <= reachable:
                break
            reachable |= more
    return None


@dataclass(frozen=True)
class Trace:
    """Dates on and around a marked overlapping pair i < j."""
    dates: np.ndarray
    i: int
    j: int
    span: float

    def ends(self):
        """Actual neighbors cover indices left[v]..right[v], inclusive."""
        return (np.searchsorted(self.dates, self.dates-self.span, side="right"),
                np.searchsorted(self.dates, self.dates+self.span, side="left")-1)

    def balls(self, steps):
        """Generate (h, length, sizes of twin classes, query twins).

        -1 requests the full component. h=0 uses the *unseen* rank gap,
        since without any other contacts only paths in G can certify.
        """
        left, right = self.ends()
        a, b, depth = self.i, self.j, 0
        for h in steps:
            if h == 0:
                yield 0, 2, None, False
                continue
            if (h <= 0 and h != -1) or (0 < h < depth):
                raise ValueError("supply increasing radii, then optionally -1")
            while depth < h or h == -1:
                new_a, new_b = left[a], right[b]
                if a == new_a and b == new_b:
                    break
                a, b = new_a, new_b
                depth += 1
            # Restrict closed neighborhoods to the induced subgraph.
            l = np.maximum(left[a:b+1], a)
            r = np.minimum(right[a:b+1], b)
            starts = np.flatnonzero((l[1:] != l[:-1]) | (r[1:] != r[:-1]))+1
            sizes = np.diff(np.r_[0, starts, b-a+1])
            twins = (left[self.i] == left[self.j] and right[self.i] == right[self.j])
            yield h, int(b-a+1), sizes, twins


def tagged(n, T, farthest, rng):
    """Exact size-biased sample from a finite exponential-gap timeline.

    With unlimited reach, draw only the containing component, by geometric
    stopping and conditional short gaps. For finite h, generate only the
    possible range h*T on each side, clipping by rank near the two ends.
    """
    if n < 2 or T <= 0 or farthest < -1:
        raise ValueError
    while True:
        i, x = rng.integers(n), rng.uniform(0., T)
        middle = rng.poisson(x)
        j = i+middle+1
        if j < n:
            break

    def side(available):
        if farthest == -1:
            if T > 32:
                raise ValueError("use a finite reach or full timeline for such long spans")
            k = min(available, rng.geometric(exp(-T))-1)
            return np.cumsum(-np.log1p(expm1(-T)*rng.random(k)))
        distance = farthest*T
        return np.sort(rng.uniform(0., distance, rng.poisson(distance)))[:available]

    before, after = side(i), side(n-j-1)
    dates = np.r_[-before[::-1], 0., np.sort(rng.uniform(0., x, middle)), x, x+after]
    return Trace(dates, len(before), len(before)+middle+1, T)


def limit(u, v, reference=False):
    """Eq. 223. Integrate over two capped independent exponentials."""
    def f(x):
        return -expm1(-x if reference else -.5*x*x)

    if min(u, v) == 0:
        return 0.
    if np.isinf(u):
        return f(2*v)
    cap = v/u
    if cap > 45:
        return quad(lambda z: f(u*z)*z*exp(-z), 0., 90., epsabs=1e-13, epsrel=1.e-12)[0]
    # No cap hit; one hit; both hit (atom). Density of the sum is triangular
    # times exp(-z) in the first case.
    low = quad(lambda z: f(u*z)*z*exp(-z), 0., cap, epsabs=1.e-13)[0]
    high = quad(lambda z: f(u*z)*(2*cap-z+2)*exp(-z), cap, 2*cap, epsabs=1.e-13)[0]
    return low + high + exp(-2*cap)*f(2*v)


@lru_cache(maxsize=256)
def _endpoint_terms(gap):
    """Integer polynomial for a comparison path, using q = 1-p.

    If f is the expected number reached beyond the root up to gap-1,
    the new expected number is (1+f)(1-q**gap), by eq. 196.
    """
    if gap < 1:
        raise ValueError
    one_plus_f = [1]
    for i in range(1, gap):
        y = one_plus_f + [0]*i
        y[0] += 1
        for k, coef in enumerate(one_plus_f):
            y[k+i] -= coef
        one_plus_f = y
    return [1]+[0]*(gap-1)+[-x for x in one_plus_f]


@lru_cache(maxsize=512)
def mesh_path(N, m, gap):
    """Exact fixed-size sample probability for a given gap. Small gaps only."""
    # q**j in an independent-edge expectation stands for the absence
    # of j *distinct* edges. Evaluate instead under uniform sampling.
    terms = _endpoint_terms(gap)
    # Horner with variable factors, no cancellation in floating point.
    val = Fraction(terms[-1])
    for j in range(len(terms)-2, -1, -1):
        val = terms[j]+val*Fraction(N-m-j, N-j)
    return float(val)


@lru_cache(maxsize=512)
def _same_group(n, w, size):
    """Coefficient b counts assignments to b villages, omitting (v)_b.

    Normalization of the b-th coefficient is v**b / n**size, v=n/w.
    Allocate the next item to any unused place in these b villages or
    start a new village. These local coefficients multiply across groups
    because the event in question requires disjoint village sets.
    """
    c = np.array([1.])
    for i in range(size):
        y = np.zeros(i+2)
        y[:-1] = c*(np.arange(i+1)*w-i)/n
        y[1:] += c
        c = y
    return c[1:]


class Design:
    """Condition on a concrete time record and average over *all* names.

    The village and reference designs use identical numbers of jobs for
    n=k(k+1) with odd k, w=2k. Mesh chooses exactly the same number.
    """
    def __init__(self, k):
        if k < 3 or k % 2 == 0:
            raise ValueError
        self.k = k
        self.n = n = k*(k+1)
        self.w = w = 2*k
        self.d = w-1
        self.v = n//w
        self.m = n*(w-1)//2
        self.N = n*(n-1)//2
        self.S = sqrt(n/self.d)
        self.R = n/k
        self.rho = self.m/self.N
        self._avoid = np.array([1.])
        self._refs = np.array([1.])
        self._norm = np.array([1.])
        self._mult = np.r_[1., np.cumprod(1.-np.arange(self.v)/self.v)]

    def _miss(self, y, N, m, attr):
        """Probability all y prescribed positions avoid m selections."""
        if y > N-m or y*m > 40*N:
            return 0.
        a = getattr(self, attr)
        if y >= len(a):
            stop = min(N-m, max(2*len(a), y))
            a = np.r_[1., np.cumprod(1.-m/(N-np.arange(stop, dtype=float)))]
            setattr(self, attr, a)
        return a[y]

    def references(self, length):
        return 1.-self._miss(length, self.n, self.k, "_refs")

    def mesh(self, cross):
        return 1.-self._miss(cross, self.N, self.m, "_avoid")

    def villages(self, length, sizes):
        """Probability of any repeated village *across* the given groups."""
        g = len(sizes)
        if g <= 1:
            return 0.
        if g > self.v or g*(g-1)*self.d > 80*self.n:
            return 1.  # one from each group already misses with prob < exp(-40)
        c = np.array([1.])
        for r in sizes[sizes > 1]:
            c = np.convolve(c, _same_group(self.n, self.w, int(r)))
        if length >= len(self._norm):
            self._norm = np.r_[1., np.cumprod(1.-np.arange(length)/self.n)]
        mult = self._mult[g:length+1]
        value = float(np.dot(c[:len(mult)], mult))/self._norm[length]
        if not 0 <= value <= 1.000000001:
            raise ArithmeticError
        return max(0., 1.-value)

    def probabilities(self, trace, steps):
        gap = trace.j-trace.i
        for h, length, sizes, twins in trace.balls(steps):
            if h == 0 or twins:
                village = self.rho
                reference = self.references(gap+1)
                scattered = mesh_path(self.N, self.m, gap)
            else:
                cross = (length*length-int(sizes @ sizes))//2
                village = self.villages(length, sizes)
                reference = self.references(length)
                scattered = self.mesh(cross)
            yield h, length, twins, village, scattered, reference
