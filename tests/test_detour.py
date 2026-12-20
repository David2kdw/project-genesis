import math
import unittest

import numpy as np
from scipy.stats import binom

from genesis.detour import (best_test, boundary_pair, confidence_interval,
                             count_accuracy, detour)
from genesis.fate import FirstPassage


class DetourTest(unittest.TestCase):
    def test_rates(self):
        for eps in [.2, .01, 1e-6, 1e-10]:
            for slow in [True, False]:
                f = FirstPassage(detour(eps, slow), ["arrived"])
                self.assertAlmostEqual(f.eventual(), .05 if slow else .5/(1+eps), places=13)
                k = f.conditioned()
                self.assertAlmostEqual(k.exit_rate("start"), 2.)
                self.assertAlmostEqual(k.Q[0,1]/(2.*eps), 1.)
                self.assertAlmostEqual(k.Q[1,2], 1+eps/9 if slow else 2.)

    def test_single_draw(self):
        for e in [.00001, .01, .5]:
            b = 1+e/9
            cut = math.log(2/b)/(2-b)
            dist = e*(math.exp(-b*cut)-math.exp(-2*cut))
            self.assertAlmostEqual(best_test(1, e).accuracy, .5*(1+dist))
        q = best_test(30_000, .000001)
        self.assertLess(q.accuracy, q.coupling_upper)
        self.assertGreater(q.risk_lower, .22)

    def test_external(self):
        for n in (1, 2, 15, 100):
            for lo, hi in [(0.,0.), (0.,.1), (.1,.9), (.05,.5), (.2,1.)]:
                pmf1 = binom.pmf(np.arange(n+1), n, lo)
                pmf2 = binom.pmf(np.arange(n+1), n, hi)
                self.assertAlmostEqual(count_accuracy(n,lo,hi),
                                       .5*np.maximum(pmf1,pmf2).sum())

    def test_bounds(self):
        lo, hi = confidence_interval(np.array([.25,1.,3.]), 0., 4., 0.)
        self.assertEqual((lo,hi), (1.,1.))
        low, high = confidence_interval(np.array([1.,1.]), .3, 0., .2)
        self.assertEqual((low, high), (.8, 1.))
        with self.assertRaises(ValueError):
            confidence_interval(np.array([]), .4, 1., 1.)
        for n in [100,10000,100000000]:
            pair = boundary_pair(n)
            self.assertGreater(pair["p1"], .5)
            self.assertGreater(pair["risk_lower"]*math.sqrt(n/math.log(n)), .01)
            self.assertLess(pair["tv_upper"], .2)


if __name__ == "__main__":
    unittest.main()
