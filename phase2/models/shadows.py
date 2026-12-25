"""Borrowed darkness, derivations 73–75."""
from fractions import Fraction
from math import comb

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow


def fold(inverse, r: int):
    """Inverse of the original schedule, then move the first r pairs.

    Slot 2*i becomes empty and slot 2*i+1 crowded. Can take several
    independent rows. For speed, permutation validity is the caller's job.
    """
    a = np.asarray(inverse)
    if a.ndim not in (1, 2) or not 0 <= 2*r <= a.shape[-1] or a.shape[-1] % 2:
        raise ValueError("need even number of slots and one early/late pair per swap")
    return np.where(a < 2*r, a | 1, a)


def q_table(pred):
    """Simultaneous leaf removal, one independent predecessor graph per row.

    Q[:, j] = number of slots remaining after j rounds, including cycles.
    The final column persists. Each vertex is removed at most once.
    """
    a = np.atleast_2d(np.asarray(pred, dtype=np.int64))
    if a.ndim != 2 or not a.size:
        raise ValueError("empty or invalid input")
    m, n = a.shape
    if a.min() < 0 or a.max() >= n:
        raise ValueError("invalid predecessor")
    f = (a + n*np.arange(m)[:, None]).ravel()
    left = np.bincount(f, minlength=f.size)
    front = np.flatnonzero(left == 0)
    rows = [np.full(m, n)]
    while front.size:
        rows.append(rows[-1] - np.bincount(front // n, minlength=m))
        targets, cnt = np.unique(f[front], return_counts=True)
        left[targets] -= cnt
        front = targets[left[targets] == 0]
    return np.stack(rows, axis=1)


def tail(n: int, r: int, k: int):
    """Exact Pr(C >= k) by counting samples containing no complete pair."""
    if n <= 0 or not 0 <= 2*r <= n or not 0 <= k <= n:
        raise ValueError("out of range")
    ways = sum(comb(r, i)*2**i * comb(n-2*r, k-i)
               for i in range(min(k, r)+1))
    return Fraction(ways, comb(n, k))


def aid(q, b: int, g: float):
    """Two models of outside help. Return proportions per sampled graph."""
    if not 0 <= g <= 1 or b < 0:
        raise ValueError("invalid aid")
    j = np.arange(q.shape[1])
    gift = np.min(q+b*j, axis=1)
    late = q[:, -1] + g * (((1-g)**j)*(q-q[:, -1:])).sum(axis=1)
    return gift/q[:, 0], late/q[:, 0]


def trial_graph(h: tuple[int, ...], length: int, closed: set[int]):
    """One year's links, including both sites. Index by (side, day, position).
    0 = guardian, 1..length = P. A missing day bars both exchanges.
    """
    r = len(h)
    if (not r or sorted(h) != list(range(r)) or length < 1
            or not closed.issubset(range(r))):
        raise ValueError("invalid calendar")
    links = []
    for site in range(2):
        for i in range(r):
            g = (site*r+i)*(length+1)
            links.append((g, g+1))
            links.extend((u+1,) for u in range(g+1, g+length))
            first = ((1-site)*r+h[i])*(length+1)
            links.append(() if h[i] in closed else (first, first+1))
    return links


def optimum(h, length, calendar):
    """Independent time-expanded flow, maximizing the final year's count."""
    n = 2*len(h)*(length+1)
    top = 2*(len(calendar)+1)*n
    source, sink = top, top+1
    edges = [(source, 2*i) for i in range(n)]
    edges.extend((u, u+1) for u in range(0, top, 2))
    for t, closed in enumerate(calendar):
        for i, dest in enumerate(trial_graph(h, length, closed)):
            old = 2*(t*n+i)+1
            edges.extend((old, 2*((t+1)*n+j)) for j in dest)
    edges.extend((u, sink) for u in range(top-2*n+1, top, 2))
    a, b = zip(*edges)
    cap = csr_matrix((np.ones(len(a), dtype=np.int32), (a, b)),
                     shape=(top+2, top+2))
    return int(maximum_flow(cap, source, sink).flow_value)


def keep_guardians(h, length, calendar):
    """Direct annual allocation. Guardians keep their own opportunity."""
    live = list(range(2*len(h)*(length+1)))
    yield len(live)
    for closed in calendar:
        adj = trial_graph(h, length, closed)
        live = [adj[u][int(u % (length+1) == length)] for u in live if adj[u]]
        if len(set(live)) != len(live):
            raise AssertionError("conflict")
        yield len(live)


def rotating(r: int, length: int, step: int, years: int):
    return [{step*(t//length) % r} for t in range(years)]
