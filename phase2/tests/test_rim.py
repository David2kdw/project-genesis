from unittest import TestCase
from itertools import product

import numpy as np

from phase2.experiments.range_effect import bend
from phase2.models.ellipse import links
from phase2.models.rim import Sites
from phase2.experiments.rim import measures


class Shells(TestCase):
    def test_dense_comparison(self):
        for seed in range(14):
            rng = np.random.default_rng(seed)
            x = rng.normal(size=(120, 3))*2
            x[0] *= .01
            r = np.linalg.norm(x, axis=1)
            order = np.argsort(r)
            x, r = x[order], r[order]
            dir_tree = Sites(r, x/r[:, None])
            g = links(x, 1.)
            gain = 2**(rng.random(len(g))-.5)
            for reach, factors in product((0., 1., 3., 10., np.inf), (None, gain)):
                h = g.restrict(reach=reach)
                if factors is not None:
                    mask = g.distance <= reach*gain[g.tail]*gain[g.head]
                    h = type(g)(g.radius, g.tail[mask], g.head[mask],
                                g.slack[mask], g.distance[mask])
                expected = h.individual()
                trial = dir_tree.run(reach, factors)
                np.testing.assert_array_equal(trial.early, expected)
                np.testing.assert_array_equal(trial.heard, h.samples(expected))
                np.testing.assert_array_equal(trial.extended, g.samples(expected))
                average = measures(trial)(0, len(g))
                self.assertAlmostEqual(average["p2"], 1.-.5*expected.mean())
                self.assertGreaterEqual(average["kept8"]+1.e-13, average["p8"])

    def test_eligible_inward_report(self):
        r = np.array([10., 10.2, 10.5])
        # First reaches second but does not reach third. Third can send
        # backwards to second, whose extra report must still be counted.
        a = np.array([-.102, -.021, 0.039])
        directions = np.stack([np.cos(a), np.sin(a), np.zeros(3)], axis=1)
        v = Sites(r, directions).run(reach=1.)
        np.testing.assert_array_equal(v.early, [True, False, True])
        np.testing.assert_array_equal(v.heard, [0, 2, 0])

    def test_geometry_change(self):
        for n in range(2, 35):
            m = links(bend(n), 1.2)
            self.assertEqual(m.individual().sum(), n+1)
            self.assertEqual(m.restrict(.75).individual().sum(), 2)

    def test_input(self):
        y = np.array([[1., 0, 0], [1., 0, 0]])
        for r in ([1], [0, 1], [1, 0], [3, 2]):
            with self.assertRaises(ValueError):
                Sites(r, y)
        with self.assertRaises(ValueError):
            Sites([1, 2], y/2)
        with self.assertRaises(ValueError):
            Sites([1, 2], y).run(1., [1., 0.])
