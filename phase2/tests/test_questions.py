"""Finite checks without using the search product or edge independence twice."""
import unittest
from fractions import Fraction as F
from itertools import product
from math import log

import numpy as np

from phase2.experiments.questions import batches, distributions, exhaustive, tuning
from phase2.models.questions import bound, capacity, floor_score, error_rate


class TestQuestions(unittest.TestCase):
    def test_all_terns(self):
        rows = exhaustive()
        self.assertEqual(len(rows), 400)
        self.assertTrue(all(r["by_formula"] == r["by_states"] for r in rows))
        self.assertEqual(capacity(1024, 1, 1), 1)
        self.assertEqual(capacity(1024, 12, 1), 11)
        self.assertEqual(capacity(1024, 12, 10), 1024)
        with self.assertRaises(ValueError):
            capacity(1024, 0, 10)

    def test_budget_frontier(self):
        rows = batches()
        self.assertEqual([row["can_guarantee_at"] for row in rows[:5]],
                         [1025, 64, 30, 21, 17])
        self.assertEqual(rows[2]["best_rate_cost"], 29)
        self.assertAlmostEqual(rows[2]["upper_factor"], 24*1000/(29*1024))
        self.assertEqual(rows[9]["upper_factor"], 2)
        self.assertTrue(all(r["successive"] == 1024 and r["prechosen"] == 11
                            for r in tuning()))

    def test_weighted(self):
        for z in (F(1, 1013), F(1, 32), F(1, 10), F(1)):
            for w in range(1, 1101):
                a = F(capacity(1024, w, 10), 1024)
                o = F(capacity(1024, w, 1), 1024)
                lim = w*(11 + 1013*z)/12288
                self.assertLessEqual(z*a+(1-z)*o, lim)
                if w == 12:
                    self.assertEqual(z*a+(1-z)*o, lim)

    def test_all_trees_height_two(self):
        # Enumerate every possible labelling and compute all four path scores.
        p = F(11, 1024)
        pdf = [0, 0, 0]
        for a, b, c, d, e, f in product((0, 1), repeat=6):
            ones = a+b+c+d+e+f
            pdf[min(a+c, a+d, b+e, b+f)] += p**(6-ones)*(1-p)**ones
        self.assertEqual(sum(pdf), 1)
        np.testing.assert_allclose(np.cumsum(list(map(float, pdf))),
                                   list(distributions(2))[-1])

    def test_tree_bounds(self):
        for n, row in enumerate(distributions(200)):
            self.assertTrue((np.diff(row) >= -2.e-15).all())
            self.assertEqual(row[-1], 1.)
            if n:
                for k in range(n):
                    self.assertLessEqual(row[k], bound(n, k)+1.e-14)
        self.assertAlmostEqual(error_rate(11/1024, floor_score()), log(2.))
        self.assertAlmostEqual(floor_score(), .71751069656)
        self.assertAlmostEqual(bound(100, 70), .001725620096)
