from math import log
import unittest

import mpmath as mp
import numpy as np

from experiments import skew,skew_limit,skew_small
from genesis.epochs import finite


class Skew(unittest.TestCase):
    def test_oracle(self):
        for t in (.02,.6,2.,5.):
            for a in (-.6,.2):
                for x in (-1.5,.1,.75):
                    def ll(sign):
                        return np.logaddexp(*[log((1+a*u)/2)-.5*(x-sign*t*(u-a))**2
                                             for u in (-1,1)])
                    self.assertAlmostEqual(skew.half_log(x,t,a),.5*(ll(1)-ll(-1)),places=12)

    def test_shift_and_reversal(self):
        data = skew.sampler(np.random.default_rng(451),16,11)
        y,_,mu,r = skew.observed(data,.4,.125)
        a,b,c = skew.third_score(y,.4,.125)
        h,j,k = skew.third_score(y+3,-.4,.125)
        np.testing.assert_allclose(np.stack((a,b,c))+3,np.stack((k,j,h)),atol=1.e-12)
        p = skew.projected(y,.4,.125)
        q = skew.projected(y-2,.4,.125)
        np.testing.assert_allclose(np.array(p)-2,q,atol=1.e-12)
        out,z = skew.oracle(y,mu,r,.4,.125)
        self.assertTrue(np.all((out-mu)**2+z>0))
        np.testing.assert_allclose((out-mu)**2+z,(1.4*r)**2,atol=1.e-12)

    def test_finite(self):
        y = np.random.default_rng(7121).normal(size=(4,7))
        for a in (.2,.8,-.2,0.):
            for s in (.01,.125,2.):
                u,v,h,r,x,z = skew_small.parallel(y,a,s)
                for i in range(len(y)):
                    for t,b,c in ((a,u,v),(-a,x,z)):
                        e,j = finite(y[i],np.full(7,t),s)
                        self.assertAlmostEqual(b[i],e,places=11)
                        self.assertAlmostEqual(c[i],j,places=11)
                other = skew_small.parallel(y,-a,s)
                np.testing.assert_allclose([h,r],other[2:4])

    def test_small_gap_spectrum(self):
        with mp.workdps(52):
            for t in (mp.mpf(".0001"),mp.mpf(".001"),mp.mpf(".004")):
                phi = mp.quad(lambda u: mp.exp(-t*(1+u*u)/2)/mp.cosh(mp.pi*u/2),
                              [0,1,mp.inf])
                j = (1-(1+t)*phi)/(1-t*phi)
                est,_ = skew_limit.effective(float(t))
                self.assertLess(abs(est/float(j)-1),1.e-10)
                self.assertLess(abs(skew_limit.explicit_scores(float(t))/float(j)-1),1.e-10)
