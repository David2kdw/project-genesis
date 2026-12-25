from collections import Counter
from fractions import Fraction
from itertools import product
from unittest import TestCase

import numpy as np

from phase2.models.ellipse import links, Lottery, sweep


def independent_counts(g, m):
    adj = np.zeros((len(g), len(g)), dtype=int)
    adj[g.tail, g.head] = 1
    return m @ adj


class Ellipses(TestCase):
    def test_lottery(self):
        for k in range(2, 6):
            p = Lottery.make(k, 6)
            for m in range(7):
                hits = 0
                for sample in product(range(k), repeat=m):
                    # Exhaust all possible correct labels, guessing first untried if needed.
                    guess = next((x for x in range(k) if x not in sample), None)
                    hits += sum(x == guess or x in sample for x in range(k))
                self.assertEqual(Fraction(p.value[m], p.denominator),
                                 Fraction(hits, k**(m+1)))

    def test_ray(self):
        g = links(np.arange(1., 14.)[:, None], .3)
        for l in range(14):
            z = g.restrict(reach=l)
            self.assertEqual(z.individual().sum(), 1+12//(l+1))
            np.testing.assert_array_equal(z.capacity, np.minimum(l, np.arange(len(z))))

    def test_timing(self):
        rng = np.random.default_rng(394867)
        for _ in range(30):
            x = rng.normal(size=(6, 3))
            for slack in (.12, .7, 2., 3.):
                g = links(x, slack)
                for forced in (None, rng.random(len(g)) < .3):
                    stable = []
                    for m in product((False, True), repeat=len(g)):
                        flags = independent_counts(g, np.array(m)) == 0
                        valid = tuple(flags if forced is None else flags | forced) == m
                        self.assertEqual(valid, g.stable(m, forced))
                        if valid:
                            stable.append(m)
                    self.assertIn(tuple(g.individual(forced)), stable)
                    if g.inward == 0:
                        self.assertEqual(len(stable), 1)

    def test_direct_geometry(self):
        rng = np.random.default_rng(394867)
        for n in (6, 281):
            x = rng.normal(size=(n, 3))
            g = links(x, .6).restrict(.55, 2.3)
            actual = set(zip(g.tail, g.head))
            r = np.linalg.norm(x, axis=1)
            x = x[np.argsort(r, kind="stable")]
            for i in range(n):
                for j in range(n):
                    path = np.linalg.norm(x[i]-x[j])
                    expected = (i != j and path <= 2.3 and
                                np.linalg.norm(x[i])+3+path <= np.linalg.norm(x[j])+3+.55)
                    self.assertEqual((i, j) in actual, expected)

    def test_all_breaks(self):
        rng = np.random.default_rng(78658)
        xs = [np.array([[1., 0], [2, 0], [3, 0], [4, 0], [4, 2], [4, -2]])]
        for _ in range(15):
            x = np.arange(1, 21, dtype=float)
            xs.append(np.stack([x, rng.normal(size=len(x))], axis=1))
        for x in xs:
            g = links(x, .99)
            for forced in (None, rng.random(len(g)) < .3):
                previous = np.zeros(len(g), int)
                early = np.ones(len(g), bool)
                for event in sweep(g, forced):
                    new = g.restrict(event.slack)
                    m = new.individual(forced)
                    now = new.samples(m)
                    diff = Counter(now)
                    diff.subtract(previous)
                    self.assertEqual(diff, event.change)
                    self.assertEqual(event.stop, int((early & ~m).sum()))
                    self.assertEqual(event.start, int((~early & m).sum()))
                    self.assertEqual(event.increase, int((now > previous).sum()))
                    self.assertEqual(event.decrease, int((now < previous).sum()))
                    previous, early = now, m

    def test_prefix(self):
        rng = np.random.default_rng(568526)
        for _ in range(16):
            g = links(rng.normal(size=(13, 2)), rng.random()*4)
            for k in (2, 8, 32):
                lottery = Lottery.make(k, 12)
                scores = []
                for i in range(len(g)+1):
                    use = g.samples(np.arange(len(g)) < i)
                    scores.append(sum(lottery.value[t] for t in use))
                boundary, rate = g.cut(lottery)
                self.assertEqual(boundary, scores.index(max(scores)))
                self.assertEqual(rate, max(scores)/(13*lottery.denominator))

    def test_boundaries(self):
        g = links(np.array([[1], [2], [-1]]), 2)
        self.assertGreater(g.inward, 0)
        with self.assertRaises(ValueError):
            list(sweep(g))
        for x in ([[0]], [[np.inf]], [], [1, 2]):
            with self.assertRaises(ValueError):
                links(x, 1)
        with self.assertRaises(ValueError):
            g.individual([False, True])
        with self.assertRaises(ValueError):
            Lottery.make(1, 0)
