"""Direct order and envelope checks using different input and LP construction."""
from itertools import combinations, permutations
from unittest import TestCase

import numpy as np
from scipy.optimize import linprog

from ..models.periods import bounds, schedule


class Calendars(TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(7709)

    @staticmethod
    def dense(x, beta):
        d = np.abs(x[:, None]-x)
        return [d < 1, d < beta]

    @staticmethod
    def limits(contacts):
        return np.array([len(a)-1-a[:, ::-1].argmax(axis=1) for a in contacts])

    def test_unknown_order(self):
        x = np.array([0, .3, .4, .92, 1.26, 2.12])
        ans = self.limits(self.dense(x, 1.5))
        mirror = self.limits(self.dense(-x[::-1], 1.5))
        for ix in permutations(range(len(x))):
            y = x[list(ix)]
            names, right = schedule(self.dense(y, 1.5)[::-1])
            if y[names[0]] < y[names[-1]]:
                np.testing.assert_array_equal(right, ans)
            else:
                np.testing.assert_array_equal(right, mirror)

    def test_envelope(self):
        # LP with *all* pair constraints, compare exact per-rank extrema
        # to the much smaller LP's simultaneous inner and outer bounds.
        for _ in range(6):
            n = 11
            x = np.cumsum(np.r_[0., self.rng.uniform(.1, .85, size=n-1)])
            b = self.rng.uniform(1.1, 1.7)
            contacts = self.dense(x, b)
            env = bounds(self.limits(contacts))
            constraints = []
            rhs = []
            for i, j in combinations(range(n), 2):
                row = np.zeros(n+1)
                row[i], row[j] = -1, 1
                constraints.append(-row)
                rhs.append(0)
                for index, plate in enumerate(contacts):
                    row[-1] = -index
                    z = 1 if plate[i, j] else -1
                    constraints.append(row*z)
                    rhs.append(z*(1-index))
            intervals = [(0, 0)]+[(None, None)]*(n-1)+[(1, None)]

            def extreme(sign, j):
                c = np.zeros(n+1)
                c[j] = sign
                fit = linprog(c, A_ub=constraints, b_ub=rhs, bounds=intervals)
                self.assertTrue(fit.success)
                return sign*fit.fun

            self.assertAlmostEqual(extreme(+1, n), env.minimum)
            self.assertAlmostEqual(extreme(-1, n), env.maximum)
            self.assertLess(env.minimum, b)
            self.assertGreater(env.maximum, b)
            for j in range(n):
                lo, hi = extreme(1, j), extreme(-1, j)
                self.assertLessEqual(env.lo[j], lo+1e-7)
                self.assertLessEqual(hi, env.hi[j]+1e-7)
                self.assertLessEqual(lo, env.low[j]+1e-7)
                self.assertLessEqual(env.high[j], hi+1e-7)
            mid = (env.minimum+env.maximum)/2
            intervals[n] = (mid, mid)
            for j in range(n):
                self.assertAlmostEqual(extreme(1, j), env.low[j])
                self.assertAlmostEqual(extreme(-1, j), env.high[j])

    def test_commensurate_warp(self):
        x = 3*self.rng.random(400)
        y = x+.06*np.sin(4*np.pi*x)
        self.assertGreater(max(abs(x-y)), .055)
        np.testing.assert_array_equal(self.dense(x, 1.5), self.dense(y, 1.5))

    def test_too_short_warp(self):
        # L=2.1. Modulo 1, R adds sqrt(2)-1. An arc centered at .9
        # first returns to (2.1-sqrt(2),1) on the second step.
        x = 2.1*self.rng.random(500)
        y = x.copy()
        for k in (1, 2):
            z = (.9+k*2**.5) % 1
            y += .5*np.maximum(.02-abs((x % 1)-z), 0.)
        self.assertGreater(max(abs(y-x)), .008)
        np.testing.assert_array_equal(self.dense(x, 2**.5), self.dense(y, 2**.5))

    def test_ineligible(self):
        with self.assertRaises(ValueError):
            schedule(self.dense(np.array([0., .4, .7, 2.1]), 1.2))
        with self.assertRaises(ValueError):
            bounds(np.array([[0, 1, 2], [1, 2, 2]]))
