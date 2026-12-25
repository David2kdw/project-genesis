import unittest
from fractions import Fraction as F
from itertools import permutations

import numpy as np

from phase2.experiments.shadows import exact, sample
from phase2.models import schools, shadows as s, weather


class Shadows(unittest.TestCase):
    def test_all_images(self):
        inv = np.array(list(permutations(range(6))))
        for r in range(4):
            a = s.fold(inv, r)
            for row, q in zip(a, s.q_table(a), strict=True):
                v = set(range(6))
                for count in q:
                    self.assertEqual(count, len(v))
                    v = set(row[list(v)])
                self.assertEqual(q[-1], len(v))

    def test_opposite_sides(self):
        inv = np.array(list(permutations(range(6))))
        a = s.q_table(s.fold(inv, 1))
        b = s.q_table(np.where(inv == 1, 0, inv))
        for row, loss in zip(inv, 12-a[:, -1]-b[:, -1], strict=True):
            v = {0, 1}
            for _ in range(6):
                v.update(row[list(v)])
            self.assertEqual(loss, len(v))

    def test_single_pair(self):
        for n in (2, 4, 6, 8, 64, 100):
            mean = sum(s.tail(n, 1, k) for k in range(1, n+1))
            self.assertEqual(n-mean, F(n+1, 3))
        self.assertEqual(len(list(exact(6))), 18)

    def test_weather_and_gifts(self):
        for r in (1, 2):
            inv = np.array(list(permutations(range(4))))
            for row in np.unique(s.fold(inv, r), axis=0):
                graph = tuple(sum(1 << j for j in range(4) if row[j] == i)
                              for i in range(4))
                permanent = schools.stationary(graph)
                qs = s.q_table(row)
                w = weather.optimal(graph, F(1, 3))
                early = weather.optimal(graph, F(1, 3), forecast=True)
                self.assertTrue(w <= early <= w+F(r, 4))
                for b in range(r+1):
                    value, late = s.aid(qs, b, 1/3)
                    self.assertEqual(value[0], permanent[b]/4)
                    self.assertAlmostEqual(late[0], float(w))
        schools.clear()

    def test_permanent(self):
        for h in permutations(range(4)):
            for mask in range(16):
                cut = {i for i in range(4) if mask & (1 << i)}
                years = [cut]*8
                v = set(cut)
                for _ in range(4):
                    v.update(h[i] for i in list(v))
                reachable = 24-4*len(v)
                self.assertEqual(s.optimum(h, 2, years), reachable)
                self.assertEqual(list(s.keep_guardians(h, 2, years))[-1], reachable)

    def test_rotation(self):
        r, length = 6, 3
        h = (1, 2, 3, 4, 5, 0)
        for k, span in ((0, r), (1, 1), (-1, r//2)):
            cal = s.rotating(r, length, k, 2*r*length)
            for t, x in enumerate(s.keep_guardians(h, length, cal)):
                self.assertEqual(x, 48-2*min(t, span*length))
                self.assertEqual(s.optimum(h, length, cal[:t]), x)

    def test_must_forecast(self):
        h = (1, 2, 3, 0)
        for t in (2, 3):
            years = [{0}]+[set()]*(t-1)+[{1}]
            self.assertEqual(s.optimum(h, 2, years), 22)
            self.assertEqual(list(s.keep_guardians(h, 2, years))[-1], 22 if t == 2 else 20)

    def test_repeats(self):
        a = next(sample(1024, 64, 12))
        b = next(sample(1024, 64, 27))
        for k, value in a.items():
            np.testing.assert_allclose(value, b[k][:12], atol=1e-14, rtol=0)
