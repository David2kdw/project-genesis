from math import log,sqrt
import unittest

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm

from experiments import extreme_oracle,extremes,outward,three,three_check


class SparsePrecision(unittest.TestCase):
    def test_extrema_sampler(self):
        rng = np.random.default_rng(64900000)
        count = np.repeat([0,1,3,2**40],65536)
        lo,hi = extremes.both(rng,count)
        self.assertTrue(np.all(np.isinf(lo[count==0])))
        self.assertTrue(np.all(lo[count==1]==hi[count==1]))
        for n in (1,3,2**40):
            a,b = lo[count==n],hi[count==n]
            self.assertTrue(np.all(b>=a))
            self.assertAlmostEqual(np.exp(n*norm.logcdf(b)).mean(),.5,delta=.006)
            self.assertAlmostEqual(np.exp(n*norm.logsf(a)).mean(),.5,delta=.006)
            if n==3:
                self.assertAlmostEqual(np.mean((b<1)&(a>-.5)),(norm.cdf(1)-norm.cdf(-.5))**n,delta=.006)

    def test_signed_oracle(self):
        for gap,p in ((.1,.03),(1.,.25),(4.,.125)):
            x,w = np.polynomial.hermite.hermgauss(120)
            a = np.sqrt(2)*x
            obs = np.r_[a,a+gap]
            wt = np.r_[w*(1-p),w*p]/np.sqrt(np.pi)
            q = log(p/(1-p))-.5*gap**2
            ell = .5*(np.logaddexp(0,q+obs*gap)-np.logaddexp(0,q-obs*gap))
            direct = wt @ (1/np.cosh(ell[:,None]+ell)**2) @ wt
            sign,lb,ub = extreme_oracle.sign(2,p,gap,32,10)
            self.assertLessEqual(lb,sign+1.e-13)
            self.assertGreaterEqual(ub,sign-1.e-13)
            self.assertAlmostEqual(direct,sign,delta=2.e-5)

    def test_change_average(self):
        for tau in (.1,2.,10.):
            for beta in (.6,.75,.9):
                high = sqrt(2*tau*extremes.boundary(beta))
                expected = quad(lambda x:x*x*norm.pdf(x,scale=sqrt(2)),-high,high)[0]
                self.assertAlmostEqual(expected,extremes.limit(beta,tau),places=12)

    def test_outward_gaussians(self):
        with mp.workdps(80):
            for a in (0,1,2,3,4,77,150,403,802,809,810,1009):
                b = 10
                x = mp.sqrt(mp.mpf(a)/b)
                phi = mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)
                q = mp.erfc(x/mp.sqrt(2))/2
                pl,ph,ql,qh = outward.gaussian(a,b)
                self.assertTrue(pl<=phi*outward.S<=ph)
                self.assertTrue(ql<=q*outward.S<=qh)
            for a,b in ((1,1),(1,1000),(18,1),(64,1)):
                lo,hi = outward.decay(a,b)
                self.assertTrue(lo<=mp.exp(-mp.mpf(a)/b)*outward.S<=hi)
            self.assertTrue(outward.PI_LOW<=outward.S*mp.pi<=outward.PI_HIGH)

    def test_ordered_risk_envelopes(self):
        self.assertEqual(len(three.CUTS),len(three.LEVELS))
        self.assertTrue(np.all(np.diff(three.LEVELS)>0))
        a,b,c = three.certificate(200)
        self.assertLess(b["numerator"],min(a["numerator"],c["numerator"]))
        rng = np.random.default_rng(64920000)
        data = rng.normal(size=(16,4096))
        estimate = three_check.step_read(data)
        np.testing.assert_allclose(estimate+3,three_check.step_read(data+3))
        np.testing.assert_allclose(-estimate,three_check.step_read(-data))
