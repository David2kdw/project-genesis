import unittest
from itertools import combinations, permutations, product
from math import comb, inf

import numpy as np

from phase2.models.traces import (Design, blocks, from_contacts, limit,
                                  mesh_path, tagged)


def timelines(n):
    """Every possible right-end sequence in a connected unit interval graph."""
    for r in product(*(range(min(i+1, n-1), n) for i in range(n))):
        if sorted(r) != list(r):
            continue
        adj = {i: set() for i in range(n)}
        for i, last in enumerate(r):
            for j in range(i+1, last+1):
                adj[i].add(j)
                adj[j].add(i)
        yield adj


def compatible(adj, order):
    for i, friends in adj.items():
        v = [order[j] for j in friends | {i}]
        if max(v)-min(v)+1 != len(v):
            return False
    return True


def can_reach(edges, last):
    a = {0}
    for x, y in sorted(edges):
        if x in a:
            a.add(y)
    return last in a


class Traces(unittest.TestCase):
    def test_directions(self):
        # Independently try every orientation consistent with a complete
        # induced meeting graph, rather than trusting a count in true order.
        for n in range(2, 6):
            pairs = list(combinations(range(n), 2))
            for adj in timelines(n):
                matches = [p for p in permutations(range(n)) if compatible(adj, p)]
                answer = [i for group in blocks(adj) for i in group]
                self.assertIn(tuple(answer.index(j) for j in range(n)), matches)
                for m in range(1 << len(pairs)) if n < 5 else range(0, 1024, 11):
                    edges = [e for i, e in enumerate(pairs) if m >> i & 1]
                    left = [p for p in matches if all(p[u] < p[v] for u, v in edges)]
                    for u, v in pairs:
                        if v in adj[u]:
                            expected = True if all(p[u] < p[v] for p in left) else None
                            self.assertIs(from_contacts(adj, edges, u, v), expected)

    def test_projection(self):
        rng = np.random.default_rng(92151)
        for n in (8, 23, 48):
            for _ in range(40):
                tr = tagged(n, rng.uniform(.4, 7.), -1, rng)
                ts = tr.dates
                labels = rng.permutation(len(ts))
                for h, length, twins, eq in tr.balls((1, 2, 4, -1)):
                    depth = len(ts) if h == -1 else h
                    visible = {tr.i, tr.j}
                    for _ in range(depth):
                        old = visible.copy()
                        visible.update(i for i in range(len(ts))
                                       if any(abs(ts[i]-ts[j]) < tr.span for j in old))
                        if visible == old:
                            break
                    adj = {labels[i]: {labels[j] for j in visible if i != j and
                                       abs(ts[i]-ts[j]) < tr.span} for i in visible}
                    groups = blocks(adj)
                    sizes = list(map(len, groups))
                    self.assertIn(twins.tolist(), (sizes, sizes[::-1]))
                    self.assertEqual(length, len(adj))
                    self.assertEqual(eq, any(labels[tr.i] in g and labels[tr.j] in g
                                             for g in groups))
                    # Pass only actual comparisons and the unlabelled-in-time
                    # graph, in shuffled insertion order of the names.
                    es = [(i, j) for i, j in combinations(range(len(ts)), 2)
                          if labels[i]//3 == labels[j]//3]
                    shown = {int(u): set(map(int, adj[u])) for u in rng.permutation(list(adj))}
                    shown_edges = [(int(labels[i]), int(labels[j])) for i, j in es]
                    possible = any(i in visible and j in visible
                                   and adj[labels[i]] | {labels[i]} != adj[labels[j]] | {labels[j]}
                                   for i, j in es) if not eq else (tr.i, tr.j) in es
                    self.assertIs(from_contacts(shown, shown_edges, int(labels[tr.j]),
                                                int(labels[tr.i])), False if possible else None)

    def test_fixed_population(self):
        for n in range(2, 6):
            jobs = list(combinations(range(n), 2))
            for m in range(len(jobs)+1):
                for g in range(1, n):
                    p = sum(can_reach(gr, g) for gr in combinations(jobs, m))/comb(len(jobs), m)
                    self.assertEqual(mesh_path(len(jobs), m, g), p)

    def test_samples(self):
        for k, sizes in ((3, (1, 2)), (3, (3, 2)), (3, (2, 1, 2)), (5, (2, 1, 1)),
                         (5, (2, 2)), (7, (1, 1, 1, 1))):
            d = Design(k)
            length = sum(sizes)
            pos = np.repeat(range(len(sizes)), sizes)
            count = 0
            # Sum over all ordered village assignments. Given a village list,
            # the number of name choices is a product of falling factorials.
            for pick in product(range(d.v), repeat=length):
                if any(pick[i] == pick[j] and pos[i] != pos[j]
                       for i, j in combinations(range(length), 2)):
                    ways = 1
                    for i, v in enumerate(pick):
                        ways *= d.w-pick[:i].count(v)
                    count += ways
            total = 1
            for i in range(length):
                total *= d.n-i
            self.assertAlmostEqual(d.villages(length, np.array(sizes)), count/total)
            self.assertAlmostEqual(d.references(length), 1-comb(d.n-k, length)/comb(d.n, length))
            cross = (length**2-sum(i*i for i in sizes))//2
            self.assertAlmostEqual(d.mesh(cross), 1-comb(d.N-cross, d.m)/comb(d.N, d.m))

    def test_limit(self):
        for u in (.1, .4, 1., 4., 40.):
            for v in (.01, .1, .9, 1., 16., inf):
                # Laplace transform of the sum of two capped exponentials.
                stay = (1+u*np.exp(-v*(1.+1./u)))/(1.+u)
                self.assertAlmostEqual(limit(u, v, True), 1-stay*stay, places=11)
        self.assertEqual(limit(0., inf), 0.)
        self.assertEqual(limit(inf, inf), 1.)
        self.assertAlmostEqual(limit(inf, 1.), 1.-np.exp(-2))

    def test_melting(self):
        from phase2.experiments.melt import known_edges, schedules
        from scipy.integrate import quad
        rng = np.random.default_rng(105)
        dates = np.r_[0., rng.exponential(size=99)].cumsum()
        jobs = rng.permutation(100).reshape(-1, 2)
        for key, levels, loss in schedules(100):
            for span in levels:
                neighbors = np.abs(dates[:, None]-dates) < span
                same, works = known_edges(dates, span, jobs)
                np.testing.assert_equal(same, (neighbors[:-1] == neighbors[1:]).all(axis=1))
                cross = any(not np.array_equal(neighbors[u], neighbors[v]) for u, v in jobs)
                self.assertEqual(works, all(np.diag(neighbors, 1)) and cross)
            if key.startswith("part"):
                continue
            gaps = np.diff(levels)

            def ambiguous(x):
                return np.exp(-3*x-2*np.minimum(gaps, x).sum())

            numeric = quad(ambiguous, 0, 30, points=np.unique(gaps), epsabs=1e-13)[0]
            self.assertAlmostEqual(numeric, loss, places=11)
