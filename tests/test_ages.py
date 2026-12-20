from fractions import Fraction as F
from itertools import product
import unittest

import mpmath as mp
import numpy as np

from experiments import ages, pentagon, tolerance
from experiments.gaussian_bounds import integral, S, success
from genesis.relations import Relations, variance


class ConditionalAges(unittest.TestCase):

    def test_dual(self):
        for n,mask in [(2,1),(4,39),(5,220),(5,1023)]:
            g = Relations(n,ages.select(n,mask))
            ages.compute(g)
            t = np.random.default_rng(1729).exponential(size=(4,len(g.b)))
            f,v = g.tagged(t)
            h,u = ages.dual(g,g.covariance(t))
            np.testing.assert_allclose(f,h,atol=1.e-13)
            np.testing.assert_allclose(v,u,atol=1.e-13)

    def test_pentagon(self):
        g = Relations(5,[(0,3),(3,2),(2,1),(0,4),(4,1)])
        rows = list(pentagon.exact())
        self.assertEqual(sum(d["known"] for d in rows)/32,F(17261,15540))
        self.assertEqual(sum(d["fixed"] for d in rows)/32,F(5,4))
        for v in rows:
            t = np.array(list(map(int,v["old"])))
            f,x = g.tagged(t)
            self.assertAlmostEqual(f[0],float(v["long_weight"]))
            self.assertAlmostEqual(x,float(v["known"]))
        self.assertLess(pentagon.diff(F("0.3547405025")),0)
        self.assertGreater(pentagon.diff(F("0.3547405026")),0)

    def test_multilayer(self):
        g = Relations(5,[(0,3),(3,2),(2,1),(0,4),(4,1)])
        ages3 = (0,1,100)
        times = list(product(ages3,repeat=5))
        for name in ("fixed","known"):
            if name=="fixed":
                x = variance(g.static,g.covariance(times))
            else:
                _,x = g.tagged(times)
            _,law = tolerance.laws(ages3,[F(1,3)]*3,name)
            y = np.array([float(v) for v,p in law.items() for _ in range(int(p*243))])
            np.testing.assert_allclose(np.sort(x),np.sort(y),rtol=1.e-12,atol=1.e-12)

    def test_outward(self):
        with mp.workdps(270):
            for t in (F(0),F(1,7),F(3),F(10),F(19),F(20),F(21),F(1000)):
                x = mp.mpf(t.numerator)/t.denominator
                true = mp.erf(x/mp.sqrt(2))
                a,b = integral(t*t)
                j = mp.sqrt(mp.pi/2)*true
                self.assertLessEqual(a,S*j)
                self.assertGreaterEqual(b,S*j)
                u,v = success(t,1)
                self.assertLessEqual(u,S*true)
                self.assertGreaterEqual(v,S*true)
            self.assertEqual(success(0,0),(S,S))
