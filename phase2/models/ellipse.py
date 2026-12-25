"""A shared one-shot problem. Time in years, distances in light-years.

Directed edges mean "if the tail acts early, its outcome can reach the head
before the latter must act". Self edges are forbidden. Station indices always
follow nondecreasing radius, with stable input order for ties.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import heapq

import numpy as np
from scipy.spatial.distance import cdist


def _natural(x, low):
    if not isinstance(x, (int, np.integer)) or x < low:
        raise ValueError(f"expected an integer >= {low}")
    return int(x)


def _mask(flags, n):
    if flags is None:
        return np.zeros(n, bool)
    flag = np.asarray(flags)
    if flag.shape != (n,) or flag.dtype.kind != "b":
        raise ValueError("expected one boolean per station")
    return flag


@dataclass(frozen=True)
class Lottery:
    """Exact mean accuracy of a late attempt after i iid tests, for i=0..M.

    For zero reports this is also the accuracy of blind trial. Counts of
    occupied labels give integer numerators over a common denominator.
    """

    choices: int
    value: tuple[int, ...]
    denominator: int

    @classmethod
    def make(cls, choices, maximum):
        k = _natural(choices, 2)
        m = _natural(maximum, 0)
        counts = [1]   # sequences of length 0 with exactly 0 distinct labels
        scale = k**m
        output = []
        for i in range(m+1):
            output.append(scale*sum(min(d+1, k)*v for d, v in enumerate(counts)))
            if i < m:
                nxt = [0] * (min(k, i+1)+1)
                for d, v in enumerate(counts):
                    nxt[d] += v*d
                    if d < k:
                        nxt[d+1] += v*(k-d)
                counts = nxt
                scale //= k
        return cls(k, tuple(output), k**(m+1))

    def accuracy(self, m):
        return np.array([v/self.denominator for v in self.value])[m]


@dataclass(frozen=True)
class Links:
    radius: np.ndarray
    tail: np.ndarray
    head: np.ndarray
    slack: np.ndarray
    distance: np.ndarray

    def __len__(self):
        return len(self.radius)

    @property
    def inward(self):
        return int((self.tail >= self.head).sum())

    @property
    def capacity(self):
        return np.bincount(self.head, minlength=len(self))

    def restrict(self, spare=np.inf, reach=np.inf):
        if not (spare >= 0 and reach >= 0):
            raise ValueError("negative or NaN cutoff")
        ok = (self.slack <= spare) & (self.distance <= reach)
        return Links(self.radius, self.tail[ok], self.head[ok],
                     self.slack[ok], self.distance[ok])

    def received(self, early):
        """How many reports could a station use *if it waited*?"""
        e = _mask(early, len(self))
        return np.bincount(self.head[e[self.tail]], minlength=len(self))

    def samples(self, early):
        e = _mask(early, len(self))
        return np.where(e, 0, self.received(e))

    def stable(self, early, forced=None):
        e = _mask(early, len(self))
        return np.array_equal(e, _mask(forced, len(self)) | (self.received(e) == 0))

    def rows(self):
        order = np.argsort(self.tail, kind="stable")
        heads = self.head[order]
        starts = np.r_[0, np.cumsum(np.bincount(self.tail, minlength=len(self)))]
        return [heads[l:r] for l, r in zip(starts, starts[1:])]

    def individual(self, forced=None):
        """One pure equilibrium (the only timing on an outward graph)."""
        early = _mask(forced, len(self)).copy()
        blocked = self.received(early) > 0
        for i, targets in enumerate(self.rows()):
            if not blocked[i]:
                early[i] = True
                blocked[targets] = True
        if not self.stable(early, forced):
            raise ArithmeticError("inconsistent radial ordering or edges")
        return early

    def cut(self, lottery):
        """Best of n+1 policies: first j stations try, all others wait.

        The inner group is ordered by radius; stable indices break ties.
        Labels are still iid. Smallest cutoff breaks exact score ties.
        """
        value, n = lottery.value, len(self)
        m = [0]*n
        score = best = n*value[0]
        boundary = 0
        for i, targets in enumerate(self.rows()):
            score += value[0]-value[m[i]]
            for j in targets:
                if j > i:
                    score += value[m[j]+1]-value[m[j]]
                    m[j] += 1
            if score > best:
                best, boundary = score, i+1
        return boundary, best/(n*lottery.denominator)


def links(x, spare):
    """Build graph sorted by necessary slack, blocking by rows to save RAM."""
    coords = np.asarray(x, dtype=float)
    if (coords.ndim != 2 or min(coords.shape) < 1 or not np.isfinite(coords).all()
            or (coords == 0).all(axis=1).any() or not np.isfinite(spare) or spare < 0):
        raise ValueError("finite nonzero points, nonnegative finite slack required")
    r = np.linalg.norm(coords, axis=1)
    order = np.argsort(r, kind="stable")
    coords, r = coords[order], r[order]
    blocks = []
    for lo in range(0, len(x), 128):
        sec = slice(lo, lo+128)
        d = cdist(coords[sec], coords)
        delay = d + (r[sec, None]-r[None, :])
        delay[np.arange(len(d)), lo+np.arange(len(d))] = np.inf
        i, j = np.where(delay <= spare)
        blocks.append((lo+i, j, np.maximum(0., delay[i, j]), d[i, j]))
    i, j, t, d = (np.concatenate(col) for col in zip(*blocks))
    idx = np.lexsort((i, j, t))
    return Links(r, i[idx], j[idx], t[idx], d[idx])

@dataclass(frozen=True)
class Step:
    slack: float
    arcs: int
    start: int       # late -> early
    stop: int        # early -> late
    increase: int    # more usable reports, treating blind as zero
    decrease: int
    change: Counter  # changes to the histogram by number of usable reports

    def delta(self, lottery):
        return sum(lottery.value[m]*amount for m, amount in self.change.items())


def sweep(graph, forced=None):
    """Start with no edges. Insert all ties together. Requires only outward edges.

    Counts include incoming reports a forced early tester could have used by
    waiting. The score uses zero in their place. Dependencies are revisited in
    topological order, once per affected vertex per distinct event.
    """
    if graph.inward or (np.diff(graph.slack) < 0).any():
        raise ValueError("need sorted outward edges")
    n = len(graph)
    short = _mask(forced, n)
    incoming = [0]*n
    out = [[] for _ in range(n)]
    a = 0
    while a < len(graph.slack):
        b = a
        before = {}
        work = []

        def alter(j, amount):
            if j not in before:
                before[j] = incoming[j]
                heapq.heappush(work, j)
            incoming[j] += amount

        while b < len(graph.slack) and graph.slack[a] == graph.slack[b]:
            i, j = int(graph.tail[b]), int(graph.head[b])
            out[i].append(j)
            # Earlier edges inserted in this same batch may point to i.
            # Use pre-batch timing; the worklist applies each switch once.
            if not before.get(i, incoming[i]) or short[i]:
                alter(j, 1)
            b += 1

        change = Counter()
        more = less = start = stop = 0
        while work:
            i = heapq.heappop(work)
            if short[i] or before[i] == incoming[i]:
                continue
            old, new = before[i], incoming[i]
            if new < 0:
                raise ArithmeticError("negative number of testers")
            change[old] -= 1
            change[new] += 1
            more += old < new
            less += old > new
            if (old == 0) != (new == 0):
                start += new == 0
                stop += old == 0
                for j in out[i]:
                    alter(j, 1 if new == 0 else -1)
        yield Step(float(graph.slack[a]), b-a, start, stop, more, less, change)
        a = b
