"""Once per station. Fastest reception under a bound on a shared recent past.

All stations and the observer are at rest; use light-years and years. In the
optimal schedule delay[i] is the time for which a direct report has to be
held. Pointers describe binding constraints, never actual message relays.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.special import expit, xlogy


def points(x, tau):
    x = np.asarray(x, float)
    if not np.isfinite(tau) or tau <= 0:
        raise ValueError("require positive finite separation time")
    if (x.ndim != 2 or not 1 <= x.shape[1] <= 3 or len(x) < 1 or
            not np.isfinite(x).all() or np.any((x == 0).all(axis=1))):
        raise ValueError("require finite nonzero points of one to three coordinates")
    return x


def thin(x, tau, order):
    """Greedy maximal (not necessarily maximum) set at distances >= 2*tau."""
    x = points(x, tau)
    seq = np.asarray(order)
    if seq.dtype.kind not in "iu" or not np.array_equal(np.sort(seq), np.arange(len(x))):
        raise ValueError("order must permute the points")
    seen = np.zeros(len(x), bool)
    keep = np.zeros_like(seen)
    tree = cKDTree(x)
    for i in seq:
        if not seen[i]:
            js = tree.query_ball_point(x[i], 2*tau)
            js = np.asarray(js, int)
            d = cdist(x[i:i+1], x[js])[0]
            seen[js[d < 2*tau]] = True
            keep[i] = True
    return np.flatnonzero(keep)


@dataclass
class Schedule:
    radius: np.ndarray
    delay: np.ndarray
    pair_only: np.ndarray  # largest delay of this station if pairs can be handled separately
    parent: np.ndarray
    tau: float

    @property
    def span(self):
        return float(self.delay.max())

    @property
    def lookback(self):
        return self.radius + self.delay

    def path(self, start=None):
        i = int(np.argmax(self.delay) if start is None else start)
        chain = []
        while i >= 0:
            chain.append(i)
            i = self.parent[i]
        return chain

    def disjoint(self, limit):
        """Greedily find vertex-disjoint certificates that span > limit.

        Necessary deletions, not the exact minimum number to omit.
        """
        if limit < 0:
            raise ValueError("need nonnegative target")
        candidates = []
        for i in np.flatnonzero(self.delay > limit):
            path = self.path(i)
            for k, j in enumerate(path[1:], start=2):
                if self.delay[i] - self.delay[j] > limit + 1.e-10:
                    candidates.append(path[:k])
                    break
        used = set()
        paths = []
        for path in sorted(candidates, key=len):
            if used.isdisjoint(path):
                used.update(path)
                paths.append(path)
        return paths


def earliest(x, tau):
    """O(n²) dense multi-source Dijkstra, with O(n) additional space."""
    x = points(x, tau)
    r = np.linalg.norm(x, axis=1)
    n = len(x)
    todo = r.copy()
    u = r.copy()
    parent = np.full(n, -1, int)
    pair = np.zeros(n)
    for _ in range(n):
        i = np.argmax(todo)
        b = cdist(x[i:i+1], x)[0] - 2*tau
        b[i] = 0.
        if b.min() < 0.:
            raise ValueError("these stations cannot be separated for that long")
        pair[i] = np.max(r-b)-r[i]
        # u[i] is final. Relay this lower bound to every other node.
        proposed = u[i] - b
        better = proposed > u
        parent[better] = i
        u[better] = proposed[better]
        todo[better] = proposed[better]
        todo[i] = -np.inf
    return Schedule(r, u-r, pair, parent, tau)


def forgetting(weight, error, prob=None):
    """Optimal error allocations and cost in the growing-block limit, note 34."""
    w = np.asarray(weight, float)
    if w.ndim != 1 or not w.size or not np.isfinite(w).all() or (w < 0).any():
        raise ValueError("nonnegative finite costs required")
    if not 0 <= error <= 0.5:
        raise ValueError("error outside [0,.5]")
    q = np.ones_like(w)/len(w) if prob is None else np.asarray(prob, float)
    if q.shape != w.shape or (q <= 0).any() or not np.isclose(q.sum(), 1., atol=1.e-12, rtol=0):
        raise ValueError("positive distribution required")
    if error == 0:
        return np.zeros_like(w), float(w.sum())
    used = w > 0
    p = np.zeros_like(w)
    if error >= .5*q[used].sum():
        p[used] = .5
        return p, 0.
    rate = q[used]/w[used]
    # The scale here incorporates ln(2); solve for a natural-log multiplier.
    def gap(z):
        return float(q[used] @ expit(-z*rate)) - error
    high = 1/rate.min()
    while gap(high) > 0:
        high *= 2
    z = brentq(gap, 0., high)
    p[used] = expit(-z*rate)
    retained = 1. + (xlogy(p, p) + xlogy(1-p, 1-p))/np.log(2.)
    return p, float(w @ retained)
