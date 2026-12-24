"""The comparison left by each job. Equations 191-211 in notes 35-38.

When computing a census, internal integers are true ranks (earlier first).
All job graphs are chosen independently of that order. The separate visitor
below only ever receives opaque, independently named endpoints and records.
"""
from __future__ import annotations

from collections import deque
from math import expm1, lgamma, log, log1p

import numpy as np


def comparable(n: int, p: float) -> float:
    """Expected fraction of comparable pairs for independent edges, eq. 196."""
    if not 0 <= p <= 1 or n < 2:
        raise ValueError((n, p))
    if p == 1 or p == 0:
        return p
    # Track E(reachable except self) instead of E(missing) to avoid
    # subtracting two very large counts at small p.
    q = log1p(-p)
    total = prev = 0.
    for j in range(1, n):
        # j - u[j+1] = (j-u[j])*(1-q**j)
        prev = (1. + prev) * -expm1(j*q)
        total += prev
    return float(total / (n*(n-1)//2))


def reference_entropy(n: int, k: int) -> float:
    """Nats about the full order retained by counts alone (eq. 211)."""
    if not 0 <= k <= n:
        raise ValueError((n, k))
    prob, gap = 1., 0.
    for s in range(1, n-k+1):
        prob *= (n-k+1-s)/(n+1-s)
        gap += log(s) * prob
    return lgamma(n+1)-lgamma(k+1)-(k+1)*gap


def without_names(k: int, upper: int) -> float:
    """Common k references, only the bound upper on the total is certified."""
    if upper < k or k < 1:
        raise ValueError
    d = min(k, upper-k)
    return (k-d)*(k-d+1)/((k+1)*(k+2))


def random_pairs(rng, n, m):
    """Uniform simple fixed-size graph, one triangular index per edge."""
    z = rng.choice(n*(n-1)//2, m, replace=False)
    j = np.arange(1, n+1, dtype=np.int64)
    tri = j*(j-1)//2
    b = np.searchsorted(tri, z, side="right")
    return z - tri[b-1], b


def jobs(which, days, k, rng):
    """Three equal job budgets. days[label] is the rank of that name."""
    n = len(days)
    m = n*k-k*(k+1)//2
    if not 1 <= k or 2*k+2 > n:
        raise ValueError
    if which == "references":
        # All pairs with at least one of the first k labels.
        a, b = np.triu_indices(k, k=1, m=n)
    elif which == "villages":
        edges, offset = [], 0
        for group in np.array_split(np.arange(n), n//(2*k+2)):
            edges.append(np.array(np.triu_indices(len(group), k=1))+offset)
            offset += len(group)
        ab = np.concatenate(edges, axis=1)
        a, b = ab[:, rng.choice(ab.shape[1], m, replace=False)]
    elif which == "mesh":
        a, b = random_pairs(rng, n, m)
    else:
        raise ValueError(which)
    if len(a) != m:
        raise ArithmeticError
    x, y = days[a], days[b]
    return np.minimum(x, y), np.maximum(x, y)


def guess(n, a, b):
    """Earlier vs later by empirical win rate. Exact half credit on ties.

    Return accuracy on all pairs, on *unused* pairs and degree counts.
    Scores are exact fractions converted to double at these modest sizes
    (different fractions are separated by at least 1/(n-1)**2).
    """
    wins = np.bincount(a, minlength=n)
    deg = wins + np.bincount(b, minlength=n)
    scores = np.divide(wins, deg, out=np.full(n, .5), where=deg > 0)
    order = np.unique(scores, return_inverse=True)[1]
    # Fenwick tree of counts of later items. Query total with lower score.
    tree = [0]*(n+1)
    freq = [0]*n
    twice = 0
    for r in reversed(order.tolist()):
        i = r
        twice += freq[r]
        freq[r] += 1
        while i:
            twice += 2*tree[i]
            i -= i & -i
        i = r+1
        while i <= n:
            tree[i] += 1
            i += i & -i
    used = np.sign(order[a]-order[b]).sum()+len(a)
    total = n*(n-1)
    new = total-2*len(a)
    return twice/total, (twice-int(used))/new if new else None, deg


def _rows(n, a, b):
    counts = np.bincount(a, minlength=n)
    cols = b[np.argsort(a, kind="stable")]
    return [row.tolist() for row in np.split(cols, np.cumsum(counts[:-1]))]


def census(n, a, b, *, ends_only=False):
    """Exact CDF in *counts* of minimum proof length, no self pairs.

    The h-mask at i unions the (h-1)-masks at every outgoing partner.
    Masks include the point itself. Bit 0 is last in real time.
    ends_only returns counts for h = 1, 2, infinity, with one backward
    sweep for infinity. Isolated names are included in the population.
    """
    edges = _rows(n, a, b)
    prev = [1 << j for j in range(n-1, -1, -1)]
    counts = []
    while True:
        curr = prev.copy()
        total = 0
        for i in range(n-1, -1, -1):
            mask = prev[i]
            for j in edges[i]:
                mask |= prev[j]
            curr[i] = mask
            total += mask.bit_count()-1
        if ends_only and counts:
            end = 0
            for i in range(n-1, -1, -1):
                mask = curr[i]
                for j in edges[i]:
                    mask |= curr[j]
                curr[i] = mask
                end += mask.bit_count()-1
            return len(a), total, end
        if counts and counts[-1] == total:
            return counts
        counts.append(total)
        prev = curr


def erase(n, a, b, names):
    keep = np.ones(n, bool)
    keep[names] = False
    present = keep[a] & keep[b]
    return a[present], b[present]


def explore(open_page, x, y, budget):
    """First visitor. No directory. Two hypotheses, two queues per hypothesis.

    Query only names found on pages and the initial x,y. Partner order on
    the page is not a clue to time. Return a witness path if one was found
    and the number of different pages obtained. One opening per live queue
    per round; already seen pages are free to reuse. The first intersection
    suffices. The path needn't be shortest. A None result names no winner.
    """
    old = {}
    waves = [deque([s]) for s in (x, y, y, x)]
    back = [{s: None} for s in (x, y, y, x)]

    def route(i, s):
        path = []
        while s is not None:
            path.append(s)
            s = back[i][s]
        return path

    while (waves[0] and waves[1]) or (waves[2] and waves[3]):
        for i in range(4):
            if not waves[i] or not waves[i^1]:
                continue
            u = waves[i].popleft()
            if u not in old:
                if len(old) >= budget:
                    return None, len(old)
                old[u] = open_page(u)
                # The very first page may itself solve either hypothesis.
                if u == x and y in old[u][1]:
                    return [y, x], len(old)
            for v in old[u][i % 2]:
                if v in back[i]:
                    continue
                back[i][v] = u
                if v in back[i^1]:
                    start = route(i & ~1, v)
                    end = route(i | 1, v)
                    return start[::-1]+end[1:], len(old)
                waves[i].append(v)
    return None, len(old)


class NoDirectory:
    """A deferred G(n,p) with randomly named vertices.

    Hidden ranks are 0..n-1. Give out opaque tokens 0 and 1 first, others
    in order of discovery with no repeats. At each opening take a fresh
    Bernoulli subset of *all* ranks in random order and ignore the already
    opened, including self. Edges to earlier pages have already been drawn.
    This needs no quadratic array, nor any precomputed order or directory
    visible to the visitor. Answers are grouped as (later, earlier).
    """
    def __init__(self, rng, n, p):
        self.rng, self.n, self.p = rng, n, p
        self._rank = rng.choice(n, 2, replace=False).tolist()
        self._token = {r: i for i, r in enumerate(self._rank)}
        self._opened = set()
        self._waiting = {}
        self.articles = 0
        self.first_two_guess = None
        self._rates = [None, None]

    def page(self, token):
        if token in self._opened:
            raise ValueError("visitor must cache pages")
        self._opened.add(token)
        here = self._rank[token]
        front, back = self._waiting.pop(token, ([], []))
        count = self.rng.binomial(self.n, self.p)
        for r in self.rng.choice(self.n, count, replace=False).tolist():
            t = self._token.get(r)
            if t is None:
                t = len(self._rank)
                self._rank.append(r)
                self._token[r] = t
            elif t in self._opened:
                continue
            if t not in self._waiting:
                self._waiting[t] = [], []
            (front if here < r else back).append(t)
            self._waiting[t][int(here < r)].append(token)
        self.articles += len(front)+len(back)
        if token < 2:
            self._rates[token] = len(front)/(len(front)+len(back)) if front or back else .5
            if None not in self._rates:
                i, j = (0, 1) if self._rank[0] < self._rank[1] else (1, 0)
                self.first_two_guess = (.5 if self._rates[i] == self._rates[j]
                                        else int(self._rates[i] > self._rates[j]))
        return front, back

    def check(self, path):
        return (set((path[0], path[-1])) == {0, 1}
                and all(self._rank[a] < self._rank[b] for a, b in zip(path, path[1:])))
