"""Can a method that never receives dates do what the path derivation predicts?"""
from fractions import Fraction
from itertools import combinations
from math import comb
from unittest import TestCase

import numpy as np

from ..models.clock import (estimate, group_histogram, groups, history, matched_moment,
                            positions)


class Clock(TestCase):
    def check(self, x, durations, rng):
        n, r = len(x), len(durations)
        perm = rng.permutation(n)
        y = x[perm]
        # Dates used only to construct input, and to check answers later.
        seq = rng.permutation(durations)
        contacts = [np.abs(y[:, None]-y)<T for T in seq]
        ids = groups(contacts)
        for j, col in enumerate(ids.T):
            col[:] = rng.permutation(n)[col]
        hist = group_histogram(ids)
        expected = np.zeros(r+1, dtype=int)
        lengths = []
        for i, j in zip(np.argsort(perm)[:-1], np.argsort(perm)[1:]):
            diff = np.array([np.count_nonzero(adj[i] ^ adj[j]) for adj in contacts])
            expected[np.count_nonzero(diff == 0)] += 1
            lengths.append(sum(diff))
        np.testing.assert_array_equal(hist, expected)
        _, bypath, oracle = next(history(x, seq, [r]))
        np.testing.assert_array_equal(bypath, expected)
        if max(np.diff(x)) < min(seq):
            c = positions(contacts)[np.argsort(perm)]
            self.assertTrue(np.all(np.diff(c) >= 0) or np.all(np.diff(c) <= 0))
            np.testing.assert_allclose(np.abs(np.diff(c))*(2*r), lengths, atol=1e-12)
            np.testing.assert_allclose(oracle*(2*r), lengths, atol=1e-12)
        else:
            with self.assertRaisesRegex(ValueError, "connect"):
                positions(contacts)
            self.assertIsNone(oracle)

    def test_scramble(self):
        rng = np.random.default_rng(708199)
        for n in (2, 3, 8, 21, 65):
            for r in (1, 2, 4, 13):
                for _ in range(6):
                    x = np.r_[0., rng.exponential(size=n-1).cumsum()]
                    self.check(x, rng.uniform(.1, n*.8, size=r), rng)
                    self.check(x, np.diff(x).max()+rng.random(r)*n*.5, rng)

    def test_ties(self):
        rng = np.random.default_rng(337)
        x = np.arange(8)
        for durations in combinations([1., 2., 4., 5., 8., 10.], 2):
            self.check(x, durations, rng)
        for T in (8, 9):
            self.check(x, [T], rng)

    def test_inconsistent(self):
        with self.assertRaises(ValueError):
            groups([np.eye(3, k=1, dtype=bool)])
        with self.assertRaisesRegex(ValueError, "consecutive"):
            group_histogram(np.eye(3, dtype=int))

    def test_moments(self):
        for R in range(1, 17):
            for r in range(R+1):
                self.assertEqual(matched_moment(R, r), Fraction(1, 2*r+1))
            m = 2*R+1
            self.assertEqual(matched_moment(R, R+1),
                             Fraction(1, m+2)+Fraction(1, comb(2*m+2, m+1)))

    def test_quantiles(self):
        # Equal mass at 0, .5 and 1 gives integrated lengths 2.25, .75, 0.
        np.testing.assert_allclose(estimate([1, 1, 0, 0, 1], [.2, .5, .85]),
                                   [0, .75, 2.25])
        self.assertEqual(estimate([18, 0], [.9])[0], 1.)
        self.assertEqual(estimate([0, 18], [.9])[0], 0.)

    def test_calendar(self):
        rng = np.random.default_rng(318)
        base = 2*np.arange(2048.)
        x = np.column_stack((base, base+rng.uniform(.4, .6, len(base)))).ravel()
        for seq, ref in [([200.75, 400.25], 0), ([200.75, 400.75], len(base))]:
            rows = list(history(x, seq, (1, 2)))
            self.assertEqual(rows[0][1][-1], len(base))
            self.assertEqual(rows[1][1][-1], ref)
