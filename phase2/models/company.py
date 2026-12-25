"""Changing partners, T83–85. Two separate representations:
logical days -> live teacher/pupil graph, or counts of blocked residues.
"""
from dataclasses import dataclass
from itertools import product
from math import exp, expm1, log1p

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_flow


@dataclass(frozen=True)
class Port:
    d: int
    b: int = 4
    u: tuple = (1, 2)

    def __post_init__(self):
        x, y = self.u
        if not (self.d > self.b >= 4 and 1 <= x < y < self.b):
            raise ValueError("need d>b>=4 and two distinct increasing interior indices")

    @property
    def size(self):
        return self.d+self.b+1

    def labels(self):
        """Rows 0..3 mean 00, 10, 01, 11, least significant bit first."""
        p = np.tile(np.arange(self.size), (4, 1))
        for ship, h in product(range(4), range(2)):
            if ship & (1 << h):
                j = self.u[h]
                p[ship, [j, j+self.d]] = p[ship, [j+self.d, j]]
        return p

    def contacts(self, ships, mask):
        """All chances to teach: mask=0 one fixed coalition, otherwise
        pair within the four by changing bit(s) in mask, 1=A, 2=B, 3=C.
        Return flattened (teachers, students) in logical coordinates.
        """
        ids = list(ships)
        if not ids or len(set(ids)) != len(ids) or not set(ids) <= set(range(4)):
            raise ValueError("need distinct ship names")
        if mask not in (0, 1, 2, 3) or (mask and set(ids) != set(range(4))):
            raise ValueError("a changing fleet needs all four ships")
        cal = self.labels()[ids]
        # A student's ID is the logical position at which they will teach.
        # G = 0 and student 1 both need the teacher at logical time 0.
        when = cal[:, np.maximum(0, np.arange(self.size)-1)]
        teacher = np.argsort(cal, axis=1)
        edges = []
        for i, j in product(range(len(ids)), repeat=2):
            if not mask or i == j or ids[i] ^ ids[j] == mask:
                edges.append(np.stack([i*self.size+teacher[i, when[j]],
                                       j*self.size+np.arange(self.size)]))
        return np.concatenate(edges, axis=1)

    def flow(self, word, gifts=None, ships=(0, 1, 2, 3)):
        """Integer flow. No residue or optimal allocation formulas used.
        gifts[y] arbitrary extra starts available at the end of transition y.
        """
        h = len(word)
        n = len(ships)*self.size
        if gifts is None:
            gifts = (0,)*h
        if len(gifts) != h or min(gifts, default=0) < 0:
            raise ValueError("one nonnegative count per year")
        # Entry->exit of each student is a unit capacity edge.
        hub = 2*n*(h+1)
        source, sink = hub+h, hub+h+1
        students = np.arange(0, hub, 2)
        one_row = students[:n]
        endpoints = [np.stack([students, students+1]),
                     np.stack([np.full(n, source), one_row]),
                     np.stack([one_row+2*h*n+1, np.full(n, sink)])]
        lookup = {m: self.contacts(ships, m) for m in set(word)}
        for y, m in enumerate(word):
            start, end = lookup[m]
            endpoints.append(np.stack([2*(n*y+start)+1, 2*(n*(y+1)+end)]))
            if gifts[y]:
                endpoints.append(np.stack([np.full(n, hub+y), one_row+2*n*(y+1)]))
        a, b = np.concatenate(endpoints, axis=1)
        cap = np.concatenate([np.ones(len(a), dtype=np.int32),
                              np.asarray(gifts, dtype=np.int32)])
        a, b = np.r_[a, np.full(h, source)], np.r_[b, hub+np.arange(h)]
        graph = coo_matrix((cap, (a, b)), shape=(sink+1,)*2).tocsr()
        return int(maximum_flow(graph, source, sink).flow_value)

    def failure(self, word, s):
        return word[s+self.u[0]] == 2 and word[s+self.u[1]] == 1

    def track(self, word):
        """All four ships combined, t=0 to t=len(word), (476)."""
        if not set(word) <= {1, 2, 3}:
            raise ValueError("use A=1 B=2 C=3")
        bad = set()
        yield self.size*4
        for t in range(1, len(word)+1):
            s = t-self.b-1
            if s >= 0 and self.failure(word, s):
                bad.add(s % self.d)
            yield 4*(1+self.d+max(0, self.b-t)-len(bad))

    def aid(self, word, gifts):
        """End of word only. Look backwards in linear time, (405) and (476)."""
        if len(gifts) != len(word) or min(gifts, default=0) < 0:
            raise ValueError("one nonnegative count per year")
        value, later = 4*self.size, 0
        misses = set()
        for i in reversed(range(len(word))):
            h = len(word)-i
            later += gifts[i]
            if h > self.b and self.failure(word, i):
                misses.add(i % self.d)
            value = min(value, 4*(1+self.d+max(0, self.b-h)-len(misses))+later)
        return value

    def drops(self, budget, rho=0.5, rounds=1):
        """Steady expected lower and upper bounds for weather after allocation,
        with exactly budget uniformly chosen students. T85."""
        if budget not in (1, 2) or rounds < 1 or not 0 < rho < 1:
            raise ValueError("parameters outside T85")
        g = budget/(4*self.size)
        q = rho*(1-rho)
        x = self.d*log1p(-g)
        z = (1-q)*exp(x)
        r = q/(1-z) * (1-g)*(-expm1(x))/(g*self.d)
        low = (1+self.d*(1-r))/self.size
        extra = (4+8*self.b)*g*(self.b+rounds*self.d)
        high = low+(4*self.d*r*z**rounds+extra)/(4*self.size)
        a = budget/4
        limit = 1-q*(-expm1(-a))/(a*(1-(1-q)*exp(-a)))
        return low, min(1., high), limit

    def windows(self, rho=.5):
        """T86 expected counts with two fixed zero-level windows.
        Current only (sharp), next pair (upper), timely signal (sharp)."""
        if self.u != (1, 2) or not 0 < rho < 1:
            raise ValueError("requires consecutive windows 1, 2 and a mixture")
        q = rho*(1-rho)
        base = 4*self.size-2*self.b
        return (base-2*self.d*q, base-2*self.d*(1-rho)*q, base-2*q)

    def guide(self, word, early=True):
        """Execute T86 using actual teacher and pupil IDs. The final two
        pairs supply the last forecast and are not played. The short
        memory rule jumps if the other ship has no teacher downstairs.
        """
        if self.u != (1, 2) or len(word) < 2 or not set(word) <= {1, 2}:
            raise ValueError("T86, use A/B with two years of trailing pairs")
        n = self.size
        edges = {m: set(zip(*self.contacts(range(4), m))) for m in (1, 2)}
        old = set(range(4*n))
        previous = False
        yield len(old)
        for s in range(len(word)-2):
            mask = word[s]
            alert = early and self.failure(word, s)
            new = {0, 3*n}  # exactly the same two pupils every year
            for t in old:
                ship, d = divmod(t, n)
                peer = ship ^ mask
                if d == n-1:
                    continue
                if d == 0:
                    if alert:
                        pupil = ship*n+1
                    elif previous:
                        pupil = peer*n
                    else:
                        pupil = ship*n+int(ship in (0, 3))
                elif d == self.d+mask and peer*n+mask not in old:
                    pupil = peer*n+mask+1
                else:
                    pupil = t+1
                if (t, pupil) not in edges[mask] or pupil in new:
                    raise AssertionError("impossible or repeated assignment")
                new.add(pupil)
            old, previous = new, alert
            yield len(old)
