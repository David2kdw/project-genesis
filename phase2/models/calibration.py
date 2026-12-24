"""Passing the opportunity to calibrate. See notes 18 and 19.

An array of edges has shape (m, 2) with endpoints 0 <= i < j < n.
The reading at j minus that at i is theta[j] - theta[i] modulo q.
Only references and comparisons survive one dawn. The offsets never do.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def couples(rng, n, degree):
    """Uniform G(n, degree/n), independent every day, via a binomial mixture."""
    if n < 2 or not 0 <= degree <= n:
        raise ValueError("need n >= 2 and a probability")
    population = n*(n-1)//2
    count = rng.binomial(population, degree/n)
    idx = rng.choice(population, size=count, replace=False)
    # Increasing j, then increasing i. Use integer offsets, including
    # the boundary pair (0, j) for every j.
    stop = np.arange(1, n+1, dtype=np.int64)
    start = stop*(stop-1)//2
    j = np.searchsorted(start, idx, side="right")
    i = idx - start[j-1]
    return np.column_stack((i, j))


def without(candidates, yesterday, n):
    """Additional control removing every chance to repeat a recent attempt."""
    def ids(pairs):
        return pairs[:, 0]*n + pairs[:, 1]
    return candidates[~np.isin(ids(candidates), ids(yesterday))]


def initial(n, size):
    """A path through the first size instruments, plus singleton groups."""
    if not 0 <= size <= n:
        raise ValueError("impossible initial group")
    i = np.arange(size-1, dtype=np.int64)
    return np.column_stack((i, i+1))


def flashes(theta, links, light, q):
    """Paired exposures to one random phase per prior successful link."""
    return (light[:, None] + theta[links]) % q


@dataclass(frozen=True)
class Learning:
    root: np.ndarray   # identifier of the reference used at each endpoint
    relative: np.ndarray  # offset of this endpoint relative to that reference


def learn(n, q, links, readings, hops=None):
    """Construct a fresh scale from the observed pairs only.

    Synchronous messages. Each port sends the least numbered port it has
    heard from, and the relative phase. Only one identifier and one offset
    per directed edge per round. A finite cutoff may leave multiple
    references in one connected component. All trials then use *only*
    the common references, possibly ignoring accessible information.
    """
    if hops is not None and hops < 0:
        raise ValueError("negative propagation time")
    delta = readings[:, 1] - readings[:, 0]
    src = links.T.ravel()
    dst = links[:, ::-1].T.ravel()
    correction = np.concatenate((delta, -delta))
    root = np.arange(n)
    relative = np.zeros(n, np.int64)
    for _ in range(n-1 if hops is None else min(hops, n-1)):
        new_root = root.copy()
        np.minimum.at(new_root, dst, root[src])
        if np.array_equal(new_root, root):
            break
        deliver = (root[src] < root[dst]) & (root[src] == new_root[dst])
        # Ties all imply the same value on noiseless, consistent paths.
        out = relative.copy()
        out[dst[deliver]] = (relative[src[deliver]] + correction[deliver]) % q
        root, relative = new_root, out
    return Learning(root, relative)


def components(n, links):
    """Fast unlimited-time case, with minimum vertex as the reference."""
    a, b = links.T
    graph = csr_matrix((np.ones(len(links), dtype=np.int8), (a, b)), (n, n))
    k, labels = connected_components(graph, directed=False)
    first = np.full(k, n)
    np.minimum.at(first, labels, np.arange(n))
    return first[labels]


def shortcuts(theta, q, links):
    """Exact telescoping shortcut, *only* for noiseless unlimited propagation.

    Tests compare this calculation to learn(), which has no access to
    hidden offsets or to the true phases of the individual flashes.
    """
    root = components(len(theta), links)
    return Learning(root, (theta - theta[root]) % q)


def separation(arr, pairs, q):
    return (arr[pairs[:, 1]] - arr[pairs[:, 0]]) % q


@dataclass(frozen=True)
class Trial:
    certified: np.ndarray
    prediction: np.ndarray
    attempted: np.ndarray


def choose(state, pairs, q, policy, draws):
    """No access to the true phases or to any outcome of a current trial.

    'common' completes all readings by assigning one offset to each root.
    The zero guess for every root suffices by the symmetry argument.
    'local' uses separate guesses at the uncalibrated connections.
    'islands' shares a guess if both have any comparison. Otherwise the
    uncalibrated instrument tries separately on each route (full messages).
    'safe' skips uncalibrated trials. 'archive' and 'none' are no-learning controls.
    """
    root, relative = state.root, state.relative
    certified = root[pairs[:, 0]] == root[pairs[:, 1]]
    prediction = separation(relative, pairs, q)
    attempted = np.ones(len(pairs), bool)
    if policy == "safe":
        attempted = certified
    elif policy == "local":
        prediction[~certified] = draws[~certified]
    elif policy == "common":
        pass
    elif policy == "islands":
        alone = np.bincount(root, minlength=len(root))[root] == 1
        use = alone[pairs[:, 0]] | alone[pairs[:, 1]]
        prediction[use] = draws[use]
    elif policy in ("none", "archive"):
        certified = np.zeros(len(pairs), bool)
        prediction = draws
    else:
        raise ValueError(policy)
    return Trial(certified, prediction, attempted)


def stats(root):
    n = len(root)
    sizes = np.bincount(root, minlength=n)
    top = np.partition(sizes, -2)[-2:]
    return (int(top[-1]), int(top[-2]),
            float(sizes @ (sizes-1))/(n*(n-1)))


def limit(x, q=8, degree=4., policy="local"):
    """Size of tomorrow's largest component in the fixed-day n -> infinity limit.

    Requires at most one extensive component today. The restriction d < q
    excludes additional extensive classes. See the finite-type argument.
    """
    from math import expm1
    if not (0 <= x <= 1 and 0 <= degree < q and q >= 2):
        raise ValueError("require 0 <= x <= 1 and 0 <= d < q")
    d = degree

    if policy == "local":
        a = d/q

        def residual(y):
            outside = -(1-x)*expm1(-a*y)
            return -x*expm1(-d*y + (d-a)*outside) + outside - y

        slope = x*(d - (d-a)*a*(1-x)) + a*(1-x)
    else:
        share = dict(common=x+(1-x)/q, safe=x, none=1/q, archive=1/q)[policy]

        def residual(y):
            return -share*expm1(-d*y) - y

        slope = d*share

    if slope <= 1:
        return 0.
    lo, hi = 0., 1.
    for _ in range(70):
        mid = .5*(lo+hi)
        if residual(mid) > 0.:
            lo = mid
        else:
            hi = mid
    return .5*(lo+hi)


def conflicts(state, pairs, proposal, q):
    """Disjoint witnesses of unavoidable misses known *before* the reveal.

    Count outside vertices receiving at least two different implied offsets
    relative to the largest group. This is a lower bound: we ignore further
    differences at a vertex and constraints elsewhere in the graph.
    """
    root = state.root
    anchor = np.argmax(np.bincount(root))
    i, j = pairs.T
    left, right = root[i] == anchor, root[j] == anchor
    use = (left != right) & proposal.attempted
    other = np.where(left, j, i)[use]
    if not len(other):
        return 0
    pred = proposal.prediction
    implied = np.where(left, state.relative[i]+pred, state.relative[j]-pred)[use] % q
    small = np.full(len(root), q)
    large = np.full(len(root), -1)
    np.minimum.at(small, other, implied)
    np.maximum.at(large, other, implied)
    return int((large > small).sum())
