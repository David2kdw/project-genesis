import unittest
from fractions import Fraction as Q
from math import isclose

import numpy as np

from experiments.visit_grid import partitions
from experiments.visit_relax import slopes,trial,relief
from genesis.horizons import power,plan
from genesis.visit_risk import first_worst,return_worst,first_risk
from tools.check_visit_crossover import upper,lower,return_bracket
from tools.check_visit_relax import verify


class Relaxation(unittest.TestCase):
    def test_rounding_regression(self):
        # A tied pair is too expensive to move but moving the next one
        # alone would produce the impossible order 18,18,19.
        n = np.array([18.56548667,18.56548667,18.38514217,15.14942418,
                      12.81121036,11.07619132,9.74633698,8.69756448,7.85050805,7.15264912])
        for v in trial(n,128):
            self.assertLessEqual(sum(v),128)
            self.assertTrue(np.all(v[1:]<=v[:-1]))

    def test_convex_relaxation(self):
        q = np.array([.07,.18,.17,.1,.08,.04])
        a = q-np.r_[q[1:],0.]
        d = slopes(q)
        self.assertTrue(np.all(d[:-1]>=d[1:]))
        for b in (6,9,14):
            n = relief(d,b)
            self.assertAlmostEqual(sum(n),b)
            self.assertAlmostEqual(a@(1/n),d@(1/n))
            self.assertLessEqual(d@(1/n),min(a@(1/np.array(x)) for x in partitions(b)
                                              if len(x)==len(q))+1.e-13)

    def test_common_bounds(self):
        h = power(9,1.)
        for b in range(3,10):
            for n in partitions(b):
                self.assertTrue(isclose(float(upper(n)),first_worst(n,h).risk.mse,abs_tol=1.e-14))
                v = first_risk(n,.77,h).mse
                for j in range(1,len(n)+1):
                    self.assertLessEqual(float(lower(b,j,b,Q(77,100))),v+1.e-13)
        for b in (128,256,512,1024,2048):
            a = plan(power(b,1.))
            low,hi,k = return_bracket(b)
            actual = return_worst(a,k).risk.mse
            self.assertAlmostEqual(actual,float(hi),places=12)
            self.assertLessEqual(float(low),actual+1.e-14)
            self.assertLessEqual(float(low),min(return_worst(a,m).risk.mse
                                                for m in range(1,2*k))+1.e-13)

    def test_schedule_bounds(self):
        data = list(verify())
        self.assertEqual([r["budget"] for r in data],[1<<i for i in range(4,21)])
        self.assertLess(max(float(r["relative_gap_upper"]) for r in data),.005)
