"""Compatibility limits from two expiry graphs, no arrival law (notes 45-46)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from .clock import positions


def schedule(contacts):
    """Get a joint order (up to direction and twins) and last-neighbor ranks."""
    if len(contacts) != 2 or any(not np.all(np.diag(a)) or not np.array_equal(a, a.T)
                                 for a in contacts):
        raise ValueError("two undirected lists, including self, required")
    short, long = sorted(contacts, key=np.count_nonzero)
    if np.any(short & ~long) or np.array_equal(short, long) or np.all(long):
        raise ValueError("need strictly nested, noncomplete contacts")
    # Every joint edge has coordinate difference given by eq. 250.
    c = positions(contacts)
    ix = np.argsort(c)
    limits = []
    for adj in (short, long):
        ordered = adj[np.ix_(ix, ix)]
        limits.append((len(ix)-1)-ordered[:, ::-1].argmax(axis=1))
    return ix, np.array(limits)


def blocks(limits):
    """First and last ranks of each common twin group. Zero-based."""
    n = limits.shape[1]
    j = np.arange(n)
    left = np.array([np.searchsorted(last, j) for last in limits])
    cut = np.any(np.diff(limits, axis=1) != 0, axis=0) | np.any(np.diff(left, axis=1) != 0, axis=0)
    bounds = np.r_[0, np.flatnonzero(cut)+1, n]
    return np.repeat(bounds[:-1], np.diff(bounds)), np.repeat(bounds[1:]-1, np.diff(bounds))


@dataclass
class Envelope:
    minimum: float
    maximum: float
    # Closed bounds per ordered rank if the true ratio is any feasible value.
    lo: np.ndarray
    hi: np.ndarray
    # Closed bounds attainable for one common ratio (the midpoint).
    low: np.ndarray
    high: np.ndarray
    first: np.ndarray
    last: np.ndarray

    @property
    def inner(self):
        return self.high[self.last]-self.low[self.first]

    @property
    def outer(self):
        return self.hi[self.last]-self.lo[self.first]


def bounds(limits):
    """Bracket the width of every name's set of possible coordinates.

    Coordinates in units of the shorter duration from the earliest event.
    Orientation has been chosen, internal twin permutations are still free.
    Input is a 2 x n matrix of rightmost neighbors in compatible rank order.
    Requires data known to arise from two thresholds on a line.
    """
    limits = np.asarray(limits)
    k, n = limits.shape
    ix = np.arange(n)
    if (k != 2 or np.any(limits < ix) or np.any(limits >= n)
            or np.any(np.diff(limits, axis=1) < 0) or np.any(limits[0, :-1] < ix[1:])
            or np.any(limits[0] > limits[1]) or limits[1, 0] == n-1
            or np.array_equal(*limits)):
        raise ValueError("need connected, strictly nested, noncomplete graphs")
    # y[j] - y[i] <= a + b * ratio. Keep immediate order, farthest
    # meeting and nearest nonmeeting constraints. Work with the closure.
    arcs = [(ix[1:], ix[:-1], 0, 0)]
    for z, right in enumerate(limits):
        near, far = right > ix, right+1 < n
        arcs.extend([(ix[near], right[near], 1-z, z),
                     (right[far]+1, ix[far], z-1, -z)])
    i, j, a, b = (np.concatenate([np.broadcast_to(item[m], len(item[0])) for item in arcs])
                  for m in range(4))
    rows = np.arange(len(i))
    ratio = np.nonzero(b)[0]
    matrix = coo_matrix((np.r_[-np.ones(len(i)), np.ones(len(i)), -b[ratio]],
                         (np.r_[rows, rows, ratio], np.r_[i, j, np.full(len(ratio), n)])),
                        shape=(len(i), n+1)).tocsr()
    cols = [(0., 0.)]+[(0., None)]*(n-1)

    def solve(c, lhs, rhs, variables):
        result = linprog(c, A_ub=lhs, b_ub=rhs, bounds=variables, method="highs")
        if not result.success:
            raise ValueError(result.message)
        return result.x

    def extreme(sign):
        return solve(np.r_[np.zeros(n), sign], matrix, a, cols+[(1., None)])[-1]

    xmin, xmax = extreme(1), extreme(-1)
    mid = (xmin+xmax)/2.
    fixed = a+b*mid
    relaxed = a+np.maximum(b*xmin, b*xmax)
    scale = matrix[:, :-1]
    lo, hi, low, high = (solve(sign*np.ones(n), scale, rhs, cols)
                          for rhs in (relaxed, fixed) for sign in (1, -1))
    return Envelope(xmin, xmax, lo, hi, low, high, *blocks(limits))
