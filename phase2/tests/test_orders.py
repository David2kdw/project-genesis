import unittest
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb, log, lgamma
from fractions import Fraction as Q

import numpy as np

from phase2.models.orders import (NoDirectory, census, comparable, erase, explore,
                                  guess, jobs, random_pairs, reference_entropy,
                                  without_names)


def graphs(n):
    pairs = list(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        yield [p for i, p in enumerate(pairs) if mask >> i & 1]


def words(g, order):
    return tuple(order[a] < order[b] for a, b in g)


def h(freq):
    n = sum(freq.values())
    return -sum(v/n*log(v/n) for v in freq.values())


def words_and_scores(n, graph):
    subset = defaultdict(list)
    by_score = {}
    for perm in permutations(range(n)):
        y = words(graph, perm)
        subset[y].append(perm)
        score = [0]*n
        for pair, outcome in zip(graph, y):
            score[pair[int(not outcome)]] += 1
        key = tuple(score)
        if key in by_score:
            assert y == by_score[key]
        by_score[key] = y
    return subset


def rank_arrays(g):
    return tuple(np.array([p[j] for p in g], int) for j in (0, 1))


class Orders(unittest.TestCase):
    def test_score_and_entropy(self):
        n = 5
        for g in graphs(n):
            sub = words_and_scores(n, g)
            degree = Counter(i for edge in g for i in edge)
            cap = sum(log(x+1) for x in degree.values())
            info = h({y: len(v) for y, v in sub.items()})
            self.assertLessEqual(info, cap+1e-14)
            self.assertGreaterEqual(info, cap-2*n-1e-14)
            a, b = rank_arrays(g)
            # In the natural order, compare with EVERY compatible order.
            histories = sub[(True,)*len(g)]
            exact = sum(all(z[i] < z[j] for z in histories)
                        for i, j in combinations(range(n), 2))
            self.assertEqual(census(n, a, b)[-1], exact)
            # Independent check of the guessing score, including ties.
            rates = [Q(np.sum(a == i), degree[i]) if degree[i] else Q(1, 2)
                     for i in range(n)]
            pair = {(i, j): int(rates[i] > rates[j]) + .5*int(rates[i] == rates[j])
                    for i, j in combinations(range(n), 2)}
            all_, new, _ = guess(n, a, b)
            self.assertEqual(all_, sum(pair.values())/10)
            if len(g) < 10:
                self.assertEqual(new, sum(v for e, v in pair.items() if e not in g)/(10-len(g)))

    def test_independent_edges(self):
        n = 5
        counts = Counter()
        for g in graphs(n):
            a, b = rank_arrays(g)
            x = census(n, a, b)
            t1, t2, t = census(n, a, b, ends_only=True)
            self.assertEqual((len(g), x[min(1, len(x)-1)], x[-1]), (t1, t2, t))
            counts[len(g)] += x[-1]
        N = comb(n, 2)
        for p in (Q(0), Q(1, 40), Q(3, 7), Q(1, 2), Q(1)):
            f = sum(v*p**k*(1-p)**(N-k) for k, v in counts.items())/N
            self.assertAlmostEqual(comparable(n, float(p)), float(f), places=14)

    def test_counts_only(self):
        n = 7
        for k in range(1, n+1):
            freq = Counter()
            with_names = Counter()
            for perm in permutations(range(n)):
                w = tuple(sum(r < t for t in perm[:k]) for r in perm[k:])
                freq[w] += 1
                with_names[words([(i, j) for i in range(k) for j in range(i+1, n)], perm)] += 1
            self.assertAlmostEqual(h(freq), reference_entropy(n, k), places=11)
            self.assertAlmostEqual(h(with_names)-h(freq), lgamma(k+1), places=11)

    def test_unknown_total(self):
        for k in range(1, 5):
            actual = [(i, j) for i, j in permutations(range(k+2), 2)]
            for upper in range(k, 2*k+1):
                # Independent choices of distinct reference subsets.
                caps = [set() for _ in range(upper+1)]
                for gap in range(upper+1):
                    for chosen in combinations(range(upper), k):
                        caps[gap].add(sum(x >= gap for x in chosen))
                takes = {(wi, wj) for i, j in combinations(range(upper+1), 2)
                         for wi, wj in product(caps[i], caps[j])}
                takes.update((wi, wj) for group in caps for wi, wj in product(group, repeat=2))
                for wi, wj in product(range(k+1), repeat=2):
                    self.assertEqual((wj, wi) not in takes, wi-wj > upper-k)
                forced = sum(abs(i-j)-1 > upper-k for i, j in actual)
                self.assertEqual(forced/len(actual), without_names(k, upper))

    def test_draw(self):
        n, k = 210, 10
        rng = np.random.default_rng(5)
        day = rng.permutation(n)
        m = n*k-k*(k+1)//2
        for mode in ("references", "mesh", "villages"):
            a, b = jobs(mode, day, k, rng)
            self.assertTrue((a < b).all())
            self.assertEqual(len(set(zip(a, b))), m)
            if mode == "references":
                self.assertEqual(len(erase(n, a, b, day[:k])[0]), 0)
                self.assertLessEqual(len(census(n, a, b)), 2)
        a, b = random_pairs(rng, n, comb(n, 2))
        self.assertEqual(set(zip(a, b)), set(combinations(range(n), 2)))

    def test_grouped_certificates(self):
        # Record a bit per local slot. Try *all* wirings and all timelines
        # with three places and up to three anonymous or grouped references.
        for groups in ((1,), (2,), (3,), (1, 2), (1, 1, 1)):
            k = sum(groups)
            g = []
            last = 0
            for r in groups:
                g.append(range(last, last+r))
                last += r
            wiring = [sum(part, ()) for part in product(*map(permutations, g))]
            flips = set()
            expected = {}
            for order in permutations(range(k+3)):
                dates = order[k:]
                if dates[0] < dates[1]:
                    obs = tuple(t < r for t in dates for r in order[:k])
                    size = min((len(q)+1 for q in g
                                if any(dates[0] < order[j] < dates[1] for j in q)),
                               default=3*k+1)
                    expected.setdefault(obs, size)
                    self.assertEqual(expected[obs], size)
                else:
                    # Local permutations are allowed to differ independently.
                    opts = [{tuple(t < order[i] for i in q) for q in wiring}
                            for t in dates]
                    for s in product(*opts):
                        flips.add(sum(s, ()))
            for b, size in expected.items():
                # Can an opposite history match the entire submitted subset?
                possible = b in flips
                if possible:
                    self.assertEqual(size, 3*k+1)
                    continue
                found = next(t for t in range(1, 3*k+1)
                             if any(all(any(c[i] != b[i] for i in keys) for c in flips)
                                    for keys in combinations(range(3*k), t)))
                self.assertEqual(found, size)

    def test_exploration(self):
        n = 5
        for g in graphs(n):
            pages = {i: ([v for u, v in g if u == i],
                         [u for u, v in reversed(g) if v == i]) for i in range(n)}
            count = Counter()
            for x, y in combinations(range(n), 2):
                for s, t in ((x, y), (y, x)):
                    calls = set()

                    def page(u):
                        self.assertNotIn(u, calls)
                        calls.add(u)
                        return pages[u]

                    path, total = explore(page, s, t, n)
                    self.assertEqual(len(calls), total)
                    if path:
                        self.assertEqual((path[0], path[-1]), (x, y))
                        self.assertTrue(all((u, v) in g and (u in calls or v in calls)
                                            for u, v in zip(path, path[1:])))
                        count[s < t] += 1
            exact = census(n, *rank_arrays(g))[-1]
            self.assertEqual(count[True], exact)
            self.assertEqual(count[False], exact)

    def test_first_visits(self):
        rng = np.random.default_rng(6)
        for p in (0., .02, .2, .9, 1.):
            for b in range(16):
                field = NoDirectory(rng, 16, p)
                path, used = explore(field.page, 0, 1, b)
                self.assertLessEqual(used, b)
                self.assertEqual(used, len(field._opened))
                if path:
                    self.assertTrue(field.check(path))
                if p == 1. and b:
                    self.assertEqual(len(path), 2)
                if p == 0.:
                    self.assertIsNone(path)
