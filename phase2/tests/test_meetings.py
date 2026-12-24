"""Continuous overlaps, the two-color limit, injections and residual effects."""
import unittest
from fractions import Fraction as F

import numpy as np

from phase2.experiments.meetings import exact_window, offers
from phase2.models.meetings import (C, R1, advance, evolution, first_full,
                                   masks, odd, start)


class TestMeetings(unittest.TestCase):
    def test_individual_intersections(self):
        # Independent edge-by-edge calculation in units of time.
        rng = np.random.default_rng(2456)
        for n in (3, 7):
            x = rng.uniform(0, 10, (n, n))
            d = rng.uniform(5.8, 6.2, (n, n))
            hand = np.zeros((n, n))
            for (i, j), v in np.ndenumerate(x):
                intersection = min(v + 11, 21) - max(v, 10)
                hours = max(0., intersection - (1 + d[i, j]))
                hand[i, j] += 2.6 * hours/(C - d[i, j])
                for k, l in ((i+1, j), (i-1, j), (i, j+1), (i, j-1)):
                    if 0 <= k < n and 0 <= l < n:
                        hand[k, l] += 1.35 * hours
            np.testing.assert_allclose(advance(x, d, 2.6), np.minimum(C, hand),
                                       atol=2e-14, rtol=0.)

    def test_binary_corner_against_random_weather(self):
        rng = np.random.default_rng(28)
        for n in [2, 3, 11]:
            for r in [0., .1]:
                x = C * (rng.random((n, n)) < .57)
                for _ in range(30):
                    lit = np.pad((x == C).astype(int), 1)
                    count = (lit[2:, 1:-1] + lit[:-2, 1:-1] + lit[1:-1, 2:]
                             + lit[1:-1, :-2])
                    x = advance(x, rng.uniform(5.8, 6.2, x.shape), r)
                    np.testing.assert_array_equal(x == C, count >= 2)
                    self.assertTrue((x[count < 2] < 5.8).all())

    def test_independent_sectors(self):
        rng = np.random.default_rng(18)
        n = 21
        x = C * (rng.random((n, n)) < .48)
        y = x.copy()
        y[odd(n)] = 0.
        for t in range(20):
            same = odd(n) == t % 2
            np.testing.assert_array_equal(x[same], y[same])
            self.assertFalse(y[~same].any())
            d = rng.uniform(5.8, 6.2, x.shape)
            x, y = advance(x, d, 0.), advance(y, d, 0.)

    def test_equal_budgets(self):
        for n in (12, 20, 36):
            s = masks(n, "same")
            b = masks(n, "both")
            np.testing.assert_array_equal(np.sum(s, axis=0), np.sum(b, axis=0))
            for a, z in (s, b):
                self.assertEqual(a.sum(), n)
                self.assertEqual(z.sum(), n)
                self.assertFalse((a & z).any())
                self.assertFalse((advance(C*a, 6., 0.)[z] > 6.).any())
            for r in [0., 1.3, 3., 5.7]:
                seq = evolution(n, "same", r, seed=5)
                for t, (x, d) in zip(range(2*n), seq):
                    self.assertFalse((x > d)[odd(n) != t % 2].any())
                self.assertEqual((x == C).sum(), n*n//2)
                self.assertIsNotNone(first_full(n, "both", r, 2*n, seed=5))

    def test_constructions_and_bounds(self):
        # Both extrema of d, and time- and space-varying d in between.
        for n in (7, 8, 12, 17):
            for r, b, k, plan in [(0., False, 2*n, "double"),
                                  (0., True, n, "diagonal"),
                                  (1.3, False, n+1, "joint"),
                                  (1.3, True, 2, "pair"),
                                  (3., False, n+1, "joint"),
                                  (3., True, 1, "one"),
                                  (6.5, False, n, "diagonal"),
                                  (6.5, True, 0, "none")]:
                self.assertEqual(k, offers(n, plan))
                low, mid, high = [
                    first_full(n, plan, r, 500, background=b, fixed=d, seed=j)
                    for d, j in [(5.8, None), (6., 816), (6.2, None)]]
                self.assertIsNotNone(high)
                self.assertLessEqual(low, mid)
                self.assertLessEqual(mid, high)

    def test_dying_out(self):
        for r in (1.3, R1 - .00001):
            seq = evolution(19, "one", r, background=True)
            for t, (x, d) in zip(range(31), seq):
                pass
            self.assertTrue((x[~odd(19)] <= d).all())
        self.assertIsNotNone(first_full(19, "one", R1+.00001, 200,
                                         background=True))

    def test_rational_orbit(self):
        for t, work in enumerate(exact_window(80)):
            if t == 0:
                self.assertEqual(work, {(0, 0): 4})
            elif t % 2:
                self.assertEqual(len(work), 4)
                self.assertEqual(set(work.values()), {F(101, 69)})
            else:
                self.assertEqual(len(work), 5)
                self.assertEqual(work[0, 0], F(1369, 345))
                self.assertEqual(sum(work.values()) - work[0, 0], 4*F(11, 690))

    def test_remove_after_or_before(self):
        for time, expect_full in [(0, False), (150, True)]:
            seq = evolution(36, "pair", 1.3, background=True, cut=time)
            for t, (x, d) in zip(range(180), seq):
                pass
            self.assertEqual(np.min(x) == C, expect_full)
        self.assertTrue((start(5, 1.3, True)[~odd(5)] == 1.3).all())

    def test_invalid(self):
        for n, plan in ((6, "joint"), (10, "both"), (4, "same"), (8, "other")):
            with self.assertRaises(ValueError):
                masks(n, plan)
        for n, r in ((1, .1), (3, -1), (4, 11)):
            with self.assertRaises(ValueError):
                start(n, r)
