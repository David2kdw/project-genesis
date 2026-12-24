"""Matched parent pools, integer power lost or shared, no change to other rules."""
import unittest

import numpy as np

from phase2.experiments.spare import S, advance, launch
from phase2.models.sweep import generation


class TestProvision(unittest.TestCase):
    def test_by_group(self):
        rng = np.random.default_rng(9234)
        for budget in (24, 27):
            for n in (1, 10, 50, 1000):
                w = rng.integers(1, 25, n, dtype=np.int16)
                copies = launch(w, budget, True, rng)
                self.assertLessEqual(copies @ w.astype(np.int64), n*budget)
                for v in np.unique(w):
                    each = copies[w == v]
                    self.assertEqual(each.sum(), len(each)*budget//v)
                    self.assertLessEqual(int(each.max())-int(each.min()), 1)

    def test_same_baseline(self):
        a = np.random.default_rng(5314)
        b = np.random.default_rng(5314)
        x = S.grid.blank(400)
        y = x
        for m in (4, 4, 4, 8, 8, 8, 16, 32, 64, 128, 256):
            x = advance(x, 24, m, False, a)
            y, _, _ = generation(y, m, S, b)
            np.testing.assert_array_equal(x, y)
