import unittest

import numpy as np
from mpmath import mp

from experiments.residual import check, estimate, second, numerical
from genesis.exchange import Competition


class ResidualTest(unittest.TestCase):
    def test_integral(self):
        self.assertAlmostEqual(numerical(),second(),places=12)
        self.assertAlmostEqual(second(),-.05148595498,places=10)

    def test_terms(self):
        law = Competition.limit(1.)
        cases = [[y*f,y*(1-f)] for y in np.geomspace(2.e-9,1.e9,39)
                 for f in [1.,.5,.1,1.-1.e-9]]
        got = check(cases)
        with mp.workdps(58):
            c,b,v = [mp.mpf(x) for x in (law.c,law.b,law.v)]
            expected = []
            for pair in cases:
                p,n = map(mp.mpf,pair)
                y = p+n
                q = c*y*y/v
                sign = (p-n)/y
                scaled = q*mp.exp(q)*mp.e1(q)
                a = mp.sqrt(mp.pi*q)*mp.exp(q)*mp.erfc(mp.sqrt(q))
                r = 2*b/c*(a-sign**2*q*(1-scaled))-3*(1-scaled)
                expected.append([float(y*sign**2*r), float(2*b/c*y*sign**2*(1-sign**2))])
        np.testing.assert_allclose(got[:,0],np.array(expected)[:,0],rtol=1.e-6,atol=6.e-7)
        np.testing.assert_allclose(got[:,1],np.array(expected)[:,1],rtol=1.e-13,atol=1.e-14)

    def test_reference(self):
        rng = np.random.default_rng(78)
        bias = []
        for d in [.2,.1,.05,.025]:
            x,y,z,j = estimate(rng,4.,"aligned",4,d/4,d/3,.0001)
            self.assertGreater(min(j),100.)
            np.testing.assert_allclose(z-y,z[0]-y[0],atol=1.e-13)
            bias.append(abs(z[0]-y[0]))
        self.assertLess(bias[-1],bias[0]/35)
        _,y,z,_ = estimate(rng,1.,"fair",12,.01,.04,.000125)
        np.testing.assert_array_equal(y,z)
