"""Finite spatial connectivity. Edges express geometric possibility only."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree
from scipy.spatial import cKDTree


def _points(points) -> np.ndarray:
    p = np.asarray(points, dtype=float)
    if p.ndim != 2 or p.shape[1] != 3 or len(p) < 2 or not np.isfinite(p).all():
        raise ValueError("need at least two finite 3D points")
    return p


def groups(points, link: float):
    """Return count and partition by proximity links without self loops."""
    p = _points(points)
    if not np.isfinite(link) or link < 0:
        raise ValueError("need a finite nonnegative linking length")
    edges = cKDTree(p).query_pairs(link, output_type="ndarray")
    graph = coo_matrix((np.ones(len(edges)), edges.T), shape=(len(p), len(p)))
    return connected_components(graph, directed=False)


def grouped(points, link: float) -> np.ndarray:
    """One equal-weight centroid per connected group under proximity linking."""
    p = _points(points)
    n, labels = groups(p,link)
    totals = np.zeros((n, 3))
    np.add.at(totals, labels, p)
    return totals / np.bincount(labels)[:, None]


@dataclass(frozen=True)
class Connectivity:
    n: int
    r50: float
    r90: float
    nearest: np.ndarray
    radii: np.ndarray
    largest: np.ndarray
    accessible: np.ndarray


def _sweep(n, forest, radii, weights=None):
    """Kruskal sweep. For any cut radius, the forest keeps the same components."""
    parent = list(range(n))
    counts = [1]*n if weights is None else list(map(int,weights))
    total = sum(counts)
    size, squares = [max(counts)], [sum(w*w for w in counts)]

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    # Use a positive offset only for exact coincident pairs (stored zeros
    # would be treated as missing by a sparse minimum-spanning-tree solver).
    order = np.argsort(forest.data)
    d = forest.data[order].copy()
    d[d == np.nextafter(0., 1.)] = 0.
    for i, j in zip(forest.row[order].tolist(), forest.col[order].tolist()):
        a, b = root(i), root(j)
        if counts[a] < counts[b]:
            a, b = b, a
        parent[b] = a
        squares.append(squares[-1] + 2*counts[a]*counts[b])
        counts[a] += counts[b]
        size.append(max(size[-1], counts[a]))
    if size[-1]*10 < 9*total:
        return None
    sizes = np.asarray(size)
    thresholds = np.searchsorted(sizes, [(total+1)//2, (9*total+9)//10])
    critical = np.r_[0., d][thresholds]
    pos = np.searchsorted(d, radii, side="right")
    return critical, sizes[pos]/total, np.asarray(squares)[pos]/(total*total)


def connectivity(points, radii, *, max_edges=4_000_000) -> Connectivity:
    """Exact r50, r90, nearest distances and two fractions at requested radii.

    The search radius grows only until the largest required threshold is certified.
    The edge budget is a memory guard. This helper targets local scenes, not the
    lazy event engine for galaxy-scale point sets.
    """
    p = _points(points)
    n = len(p)
    grid = np.asarray(radii, float)
    if grid.ndim != 1 or not np.isfinite(grid).all() or (grid < 0).any():
        raise ValueError("expected a vector of finite nonnegative radii")
    tree = cKDTree(p)
    nearest = tree.query(p, k=2)[0][:, 1]
    radius = max(grid.max(initial=0.), np.ptp(p, axis=0).max()*1.2/np.cbrt(n))
    while True:
        if n*(n-1)//2 > max_edges:
            # Avoid dense pair allocations on unexpected inputs.
            if tree.count_neighbors(tree, radius) > n+2*max_edges:
                raise ValueError("search would exceed edge budget")
        edges = tree.query_pairs(radius, output_type="ndarray")
        if len(edges)>max_edges:
            raise ValueError("search exceeds edge budget")
        dist = np.linalg.norm(p[edges[:,0]] - p[edges[:,1]], axis=1)
        dist[dist==0] = np.nextafter(0., 1.)
        sparse = coo_matrix((dist,edges.T), shape=(n,n))
        sweep = _sweep(n, minimum_spanning_tree(sparse).tocoo(), grid)
        if sweep is not None:
            (r50,r90),largest,accessible = sweep
            return Connectivity(n,float(r50),float(r90),nearest,grid,largest,accessible)
        if radius==0. or not np.isfinite(radius*2):
            raise ValueError("could not bracket 90% threshold")
        radius *= 2
