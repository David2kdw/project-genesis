"""Independent trajectory, transition and survival checks for the pulse experiment."""
from itertools import product
import unittest

import numpy as np

from phase2.models.progeny import _average, chances, transitions
from phase2.models.sweep import (BASE, OFF, Grid, Setup, generation, perturb,
                                track, success, diagnostic)


class TestSweep(unittest.TestCase):
    def test_waveforms_against_individual_flights(self):
        # No prefix sums, no averaging over polarity, including tiny grids.
        rng = np.random.default_rng(903715)
        for grid in (BASE, OFF):
            for m in (2, 8, 64, 1024):
                table = success(m, grid)
                for _ in range(9):
                    key = tuple(rng.integers(0, grid.shape))
                    score = sum(track(key, m, j, flip, grid)[1] == j
                                for j in range(m) for flip in (0, 1))
                    self.assertEqual(table[key], score/(2*m))

    def test_hands(self):
        left, right = [BASE.ideal(1, h)[:, 0] for h in [-1, 1]]
        cross = left.copy()
        cross[3] = right[3]
        for j, sign in product(range(1024), range(2)):
            obs = track(left, 1024, j, sign)
            self.assertEqual(obs, track(right, 1024, j, sign))
            self.assertEqual(obs[1], j)
            self.assertNotEqual(track(cross, 1024, j, sign)[1], j)
            self.assertEqual(obs, track(cross, 1024, j, sign, after_motor=True))

    def test_hot_types(self):
        for grid, number in [(BASE, 60), (OFF, 142)]:
            q = success(1024, grid)
            ret = q*(24//np.arange(1, 25))[:, None, None, None]
            self.assertEqual(np.count_nonzero(ret > 1.), number)
            self.assertEqual(np.unique(np.where(ret > 1.)[0]).tolist(), [11])
            self.assertFalse((ret[:, :, :, 0] > 1.).any())
        with self.assertRaises(ValueError):
            success(7)
        with self.assertRaises(ValueError):
            OFF.ideal(1)

    def test_diagnostics(self):
        g = BASE.blank(5)
        self.assertEqual(diagnostic(g)["potential"], 24/1024)
        self.assertEqual(diagnostic(BASE.ideal(7))["potential"], 2.)
        self.assertIsNone(diagnostic(BASE.blank(0)))
        with self.assertRaises(ValueError):
            Setup(local=.3, redraw=.8)
        with self.assertRaises(ValueError):
            Setup(width_redraw=1.)

    def test_assigned_power(self):
        rng = np.random.default_rng(711)
        s = Setup(capacity=19, local=0., redraw=0.)
        x = BASE.ideal(10)
        y, a, b = generation(x, 1024, s, rng)
        self.assertEqual((a, b, y.shape[1]), (20, 20, 19))
        np.testing.assert_array_equal(y, BASE.ideal(19))
        x[0] = 0
        loan, a, b = generation(x, 1024, s, rng, width=12, inherit_width=False)
        pay, aa, bb = generation(x, 1024, s, rng, width=12)
        self.assertEqual((a, b), (aa, bb))
        self.assertTrue((loan[0] == 0).all())
        self.assertTrue((pay[0] == 11).all())
        np.testing.assert_array_equal(loan[1:], pay[1:])
        self.assertTrue((x[0] == 0).all())

    def test_kernel(self):
        rng = np.random.default_rng(190102)
        s = Setup(local=.3, width_redraw=.05, redraw=.07)
        tables = transitions(s)
        for t in tables:
            np.testing.assert_allclose(t.sum(axis=1), 1., atol=1.e-13)
            np.testing.assert_allclose(t, t.T)
        for key in ([0, 16, 0, 0], [23, 0, 16, 9], [8, 7, 6, 4]):
            x = np.repeat(np.asarray(key, dtype=np.int16)[:, None], 180000, axis=1)
            y = perturb(x, s, rng)
            for d, table in enumerate(tables):
                freq = np.bincount(y[d], minlength=len(table))/len(y[d])
                np.testing.assert_allclose(freq, table[key[d]], rtol=0., atol=.006)
        small = Setup(grid=Grid(3, 2), no_reference=True)
        data = rng.random(small.grid.shape)
        mats = transitions(small)
        folded = _average(data, mats)
        # Sum over old -> new directly for a few starting states.
        for _ in range(5):
            key = tuple(rng.integers(0, small.grid.shape))
            factors = [a[k] for a, k in zip(mats, key)]
            self.assertAlmostEqual(folded[key], np.einsum("ijkl,i,j,k,l->", data, *factors))

    def test_survival(self):
        # At 1 step one loan and one write have the same marginal outcomes.
        q = chances(16, 1)
        np.testing.assert_allclose(q["loan"], q["write"], atol=1.e-14)
        # With no variation, check the entire recursion on a few known types.
        s = Setup(local=0., redraw=0.)
        p = chances(1024, 9, s)
        idx = tuple(BASE.blank(1)[:, 0])
        live = 1.
        for _ in range(9):
            live = 1. - (1.-live/1024.)**24
        self.assertAlmostEqual(p["normal"][idx], live, places=13)
        perfect = tuple(BASE.ideal(1)[:, 0])
        self.assertEqual(p["normal"][perfect], 1.)
        # For a dormant but calibrated body, a loan and a rewrite part ways.
        short = (0,) + perfect[1:]
        self.assertEqual(p["write"][short], 1.)
        self.assertLess(p["loan"][short], .001)
        with self.assertRaises(ValueError):
            chances(32, 5, Setup(break_descent=True))
