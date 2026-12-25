"""What uncalibrated overlap records can retain (theory/43-44).

The first three functions do not receive dates, durations, or the order.
Input contact lists include self. Rows have persistent, unordered identifiers.
"""
from __future__ import annotations

from fractions import Fraction
from math import comb

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial.distance import pdist, squareform


def groups(contacts):
    """One column per plate, codes significant only within a column."""
    ids = []
    for adj in contacts:
        if not np.all(np.diag(adj)) or not np.array_equal(adj, adj.T):
            raise ValueError("undirected closed neighborhoods expected")
        keys = np.packbits(adj, axis=1)
        ids.append(np.unique(keys, axis=0, return_inverse=True)[1])
    return np.column_stack(ids)


def group_histogram(ids):
    """Read counts of coincident group labels using any minimum tree.

    Dense Prim for moderate n, including off-diagonal distances of zero.
    """
    n, r = ids.shape
    if n < 2 or r < 1:
        raise ValueError
    scores = squareform(np.rint(pdist(ids, "hamming")*r)).astype(np.int64)
    left = np.ones(n, bool)
    v = 0
    dist = scores[0].copy()
    cost = []
    for _ in range(n-1):
        left[v] = False
        dist[~left] = r+1
        v = int(np.argmin(dist))
        cost.append(int(dist[v]))
        dist = np.minimum(dist, scores[v])
    if sum(cost) != sum(len(np.unique(row))-1 for row in ids.T):
        raise ValueError("cannot be consecutive groups on one timeline")
    return np.bincount(r-np.asarray(cost), minlength=r+1)


def positions(contacts):
    """Return line coordinates up to translation and reflection.

    Each common edge is weighted by total change of neighborhoods. Keep
    explicit zero-length edges between vertices with identical records.
    No assumptions about input order, intervals, or real distances supplied.
    """
    reaches = np.logical_and.reduce(contacts)
    n = len(reaches)
    a, b = np.nonzero(np.triu(reaches, 1))
    weights = np.zeros(len(a), dtype=np.int64)
    counts = np.array([k.bit_count() for k in range(256)], dtype=np.int8)
    for adj in contacts:
        code = np.packbits(adj, axis=1)
        for first in range(0, len(a), 8192):
            z = slice(first, first+8192)
            weights[z] += counts[code[a[z]] ^ code[b[z]]].sum(axis=1, dtype=np.int64)
    graph = csr_matrix((np.r_[weights, weights], (np.r_[a, b], np.r_[b, a])),
                       shape=(n, n))
    origin = dijkstra(graph, indices=0)
    if not np.isfinite(origin).all():
        raise ValueError("joint contacts do not connect all names")
    return dijkstra(graph, indices=origin.argmax())/(2*len(contacts))


def estimate(hist, probabilities):
    """Approximate normalized gap quantiles from the histogram, eq. 248."""
    p = np.asarray(probabilities, dtype=float)
    if np.any((p <= 0) | (p >= 1)):
        raise ValueError
    hist = np.asarray(hist)
    support = np.flatnonzero(hist)
    z = np.sqrt(support/(len(hist)-1))
    H = hist[support].cumsum()/hist.sum()
    integrals = (np.diff(z, append=1.)/H)[::-1].cumsum()[::-1]
    return integrals[np.searchsorted(H, 1-p)]


def history(dates, durations, checkpoints):
    """Fast exact evaluation *on a known synthetic history*.

    Use the path guaranteed to have the MST's histogram and endpoint sums
    that must equal the shortest-path coordinates up to shift and reversal.
    Return gap lengths only when the common edges connect all names.
    """
    actual = np.diff(dates)
    if not np.all(actual > 0):
        raise ValueError("distinct arrivals required")
    longest = actual.max()
    whole = True
    together = np.zeros(len(actual), np.int64)
    lengths = np.zeros_like(together)
    for r, T in enumerate(durations, 1):
        if T <= 0:
            raise ValueError
        whole = whole and longest < T
        L = np.searchsorted(dates, dates-T, side="right")
        R = np.searchsorted(dates, dates+T, side="left")
        shift = np.diff(L+R)
        together += shift == 0
        lengths += shift
        if r in checkpoints:
            yield r, np.bincount(together, minlength=r+1), lengths/(2*r) if whole else None


def matched_density(R):
    """Polynomial coefficients in increasing order for eq. 241."""
    m = 2*R+1
    # Shifted Legendre P_m(2v-1) plus one, so constant terms cancel.
    return [0]+[(-1)**(m-j)*comb(m, j)*comb(m+j, j) for j in range(1, m+1)]


def matched_moment(R, r):
    """Exact limit even moment under a competing gap law."""
    return sum(Fraction(c, j+2*r+1) for j, c in enumerate(matched_density(R)))
