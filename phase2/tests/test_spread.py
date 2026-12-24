"""Independent checks of the geometry in note 28."""
import unittest
from math import cos, exp, pi, sqrt

import numpy as np
from scipy.integrate import quad

from phase2.models.front import Pair, values
from phase2.models.spread import average, check_by_points, straight, survival, union_area


class APlain(unittest.TestCase):
    def test_lenses(self):
        self.assertAlmostEqual(union_area(1, 1), 4*pi/3+sqrt(3)/2)
        self.assertAlmostEqual(union_area(-1, 1), pi)
        self.assertAlmostEqual(union_area(1, 2), 4*pi)
        self.assertAlmostEqual(union_area(.2, .8), .68*pi)
        self.assertAlmostEqual(union_area(3, 5), 25*pi)
        np.testing.assert_allclose(union_area([0, .3], [1, .5]), [pi, .34*pi])

    def test_one_day(self):
        # Disjoint disks before deadline. The two cases are independent
        # conditional on the phase. One can arrive, with or without the other.
        for d in [.02, .3, 3., 40.]:
            a = survival([d], 2, 1)
            f = lambda t: exp(-pi*d*(t/2)**2)
            self.assertAlmostEqual(a[0, 0], quad(lambda t: 2*f(t)*(1-f(t)), 0, 1)[0])
            self.assertEqual(a[1, 0], 0.)

    def test_any_score(self):
        horizon, z = 6, 27
        density = 1.
        tails = survival([density], z, horizon)[:, 0]
        self.assertTrue((tails[horizon:] == 0.).all())
        # No disk overlap within these six days. For each deadline phase,
        # compute the full capped distribution of adoption times separately.
        score = np.cos(np.arange(z+1))
        def integrand(t):
            survival_one = np.exp(-pi*density*((t+np.arange(horizon))/z)**2)
            mass = -np.diff(np.r_[1, survival_one, 0])
            ds = np.arange(horizon+1)
            return mass@score[abs(ds[:, None]-ds)]@mass
        self.assertAlmostEqual(average(score, tails), quad(integrand, 0, 1)[0])

    def test_line(self):
        for z in [1, 11, 32, 47]:
            line = straight(z)
            self.assertAlmostEqual(sum(line), 2*z/pi)
            self.assertTrue((np.diff(line) < 0).all())
            v = [float(w.informed) for w in values(z)]
            f = lambda x: np.interp(z*cos(x), np.arange(z+1), v)
            angles = np.arccos(np.arange(1, z)/z)
            self.assertAlmostEqual(average(v, line),
                                   2/pi*quad(f, 0, pi/2, points=angles, limit=z+10)[0])
        lim = survival([1.e-6], 32)[:, 0]
        self.assertLess(abs(lim-straight(32)).max(), .001)

    def test_inventor(self):
        p = Pair()
        x = 2.-1/32  # A=0, B=4, X just on A side of midpoint
        self.assertLess(abs(4-2*x), p.jitter)
        self.assertLessEqual(p.exposure(x, 4.-x, .3), 1)
        for phase in [0., .48, .9]:
            for radius in [-11/16, 11/16]:
                self.assertLessEqual(p.exposure(x+radius, 4.-x-radius, phase), 12)
            self.assertGreaterEqual(p.exposure(x-.8, 4.-x+.8, phase), 13)
            # X is also an origin. A second independent origin at A.
            self.assertGreaterEqual(p.exposure(0., 4.-x, phase), 13)

    def test_bound(self):
        ds = np.logspace(-5, 2, 18)
        for z in (8, 14, 31, 50):
            v = [float(w.informed) for w in values(z)]
            for h in (0, 10, 48, None):
                bound = average(v, straight(z))
                if h is not None:
                    bound *= 1-np.exp(-pi*ds*(h/z)**2)
                t = survival(ds, z, h)
                self.assertLessEqual(t.max(), 1.)
                self.assertGreaterEqual(t.min(), 0.)
                self.assertTrue((np.diff(t, axis=0) <= 1.e-9).all())
                self.assertTrue((average(v, t) <= bound+1.e-10).all())

    def test_points(self):
        a, m = check_by_points(.1, z=16, horizon=24, n=9000, seed=240122)
        self.assertEqual(a.sum(), 9000)
        self.assertEqual(m, 0)
        exact = survival([.1], z=16, horizon=24)[:, 0]
        self.assertLess(abs(np.cumsum(a[:0:-1])[::-1]/9000-exact).max(), .03)
        self.assertFalse(survival([.3], horizon=0).any())
        with self.assertRaises(ValueError):
            survival([0])
        with self.assertRaises(ValueError):
            survival([.1], z=2.5)


if __name__ == "__main__":
    unittest.main()
