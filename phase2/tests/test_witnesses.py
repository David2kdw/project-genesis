import unittest
from itertools import combinations

import numpy as np
from scipy.optimize import linprog
from scipy.spatial.distance import cdist

from phase2.models.witnesses import earliest, forgetting, thin


def independent_lp(x, tau):
    """Use reception ages as LP variables. Two different objective functions."""
    r = np.linalg.norm(x, axis=1)
    n = len(r)
    a, b = [], []
    for i, j in combinations(range(n), 2):
        d = np.linalg.norm(x[i]-x[j])
        v = np.zeros(n+1)
        v[i], v[j] = 1., -1.
        a.extend([v, -v])
        b.extend([d-2*tau+r[j]-r[i], d-2*tau+r[i]-r[j]])
    for i in range(n):
        row = np.zeros(n+1)
        row[i], row[n] = 1., -1.
        a.append(row)
        b.append(0.)
    total = linprog([1.]*n+[0.], A_ub=a, b_ub=b)
    span = linprog([0.]*n+[1.], A_ub=a, b_ub=b)
    assert total.success and span.success
    return total.x[:-1], span.fun


class Witnesses(unittest.TestCase):
    def test_line(self):
        rng = np.random.default_rng(22)
        for d in (np.zeros(101), rng.uniform(.1, 10., 101)):
            x = np.cumsum(2.+d)[:, None]
            s = earliest(x, 1.)
            self.assertAlmostEqual(s.span, 200.)
            self.assertAlmostEqual(s.pair_only.max(), 2.)
            self.assertAlmostEqual(s.delay.sum(), 10100.)
            self.assertEqual(s.path(), list(range(101)))
            self.assertEqual(len(s.disjoint(2)), 33)
            np.testing.assert_allclose(s.delay, 2.*np.arange(100,-1,-1))

    def test_contacts(self):
        x = np.array([[0, 3], [0, -3], [-3, 0], [3, 0], [1, .05]])
        np.testing.assert_equal(thin(x, 2., np.arange(len(x))), [0, 1, 2, 3])
        np.testing.assert_equal(thin(x, 2., np.flip(np.arange(len(x)))), [2, 4])
        self.assertEqual(earliest(x[:-1], 2.).span, 0.)
        with self.assertRaises(ValueError):
            earliest(x, 2.)
        with self.assertRaises(ValueError):
            earliest([[0.]], 2.)
        with self.assertRaises(ValueError):
            earliest(x, 0.)
        with self.assertRaises(ValueError):
            thin(x, 2., [1, 2])

    def test_lp(self):
        rng = np.random.default_rng(3)
        tested = 0
        for dim in (1, 2, 3):
            for _ in range(24):
                tau = rng.uniform(.1, 2.)
                x = rng.normal(0., 3., size=(13, dim))
                sel = thin(x, tau, rng.permutation(len(x)))
                # maximality
                self.assertTrue((cdist(x, x[sel]).min(axis=1) < 2*tau).all())
                x = x[sel]
                schedule = earliest(x, tau)
                delays, span = independent_lp(x, tau)
                np.testing.assert_allclose(schedule.delay, delays, atol=1.e-8)
                self.assertAlmostEqual(schedule.span, span)
                self.assertLessEqual(schedule.pair_only.max(), 2*tau+1.e-8)
                self.assertLessEqual(schedule.pair_only.max(), span+1.e-8)
                paths = schedule.disjoint(2*tau)
                nodes = [j for p in paths for j in p]
                self.assertEqual(len(nodes), len(set(nodes)))
                for path in paths + [schedule.path()]:
                    s = earliest(x[path], tau)
                    if path in paths:
                        self.assertGreater(s.span, 2*tau)
                        tested += 1
                    else:
                        self.assertAlmostEqual(s.span, schedule.span)
        self.assertGreater(tested, 10)

    def test_cap_packing(self):
        rng = np.random.default_rng(2983)
        x = rng.normal(0., 2., size=(200, 3))
        r = np.linalg.norm(x, axis=1)
        for t in (0, .01, .2, 1., 2.):
            a = rng.uniform(0, t, len(x)) - r
            mu = np.maximum(0., (cdist(x,x) - np.abs(a[:,None]-a))/2.)
            np.fill_diagonal(mu, np.inf)
            cap = np.maximum(0., mu.min(axis=1)-t/2)/r
            self.assertLessEqual(cap @ cap, 4.)
            unit = x/r[:, None]
            gap = cdist(unit, unit) - cap[:, None] - cap
            np.fill_diagonal(gap, np.inf)
            self.assertGreaterEqual(gap.min(), -1.e-12)

    def test_budget(self):
        tau = 1
        s = earliest(4.*np.arange(1,31)[:, None], tau)
        for beta in (0., .25, .5, .75, 1.):
            w = s.delay + beta*s.radius
            p, cost = forgetting(w, .1)
            self.assertAlmostEqual(p.mean(), .1, places=9)
            self.assertTrue(np.all(np.sign(np.diff(p)) == np.sign(2*beta - 1)))
            self.assertLess(cost, .54*w.sum())
        self.assertEqual(forgetting([4, 5], 0.)[1], 9.)
        self.assertEqual(forgetting([3, 4], .5)[1], 0.)
        p, val = forgetting([0, 3, 8], .05, [.25, .25, .5])
        self.assertAlmostEqual(p @ [.25, .25, .5], .05)
        self.assertTrue(0. == p[0] < p[1] < p[2])
        self.assertTrue(0. < val < 11.)
        with self.assertRaises(ValueError):
            forgetting([1, -1], .1)


if __name__ == "__main__":
    unittest.main()
