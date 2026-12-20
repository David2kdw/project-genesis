import unittest
from dataclasses import replace
from math import exp

import numpy as np

from genesis.assembly import Scheme
from genesis.origins import transform
from genesis.passage import Window, calendar, moments


class PassageTest(unittest.TestCase):
    def test_closed_probabilities(self):
        for window in (Window(),Window(.020,8192,period=20.),Window(.04,2048,order=5)):
            s,c = window.coefficients()

            def check(laplace,truth,tol=.04):
                lower,upper = window.bounds((c@laplace).real)
                self.assertLessEqual(lower,truth)
                self.assertGreaterEqual(upper,truth)
                self.assertLess(upper-lower,tol)
            for x in (.0005,.08,.3,.5,1.,3.,30.,100.):
                check(1/(1+s/x),exp(-x))
                check(.65+.35/(1+s/x)**2,.35*exp(-x)*(1.+x))
                check((1.-np.exp(-s/x))/(s/x),max(0.,1.-x),.085)
            for x in (0.,.6,1.2,1.e5,window.period-.03,window.period+.08):
                check(np.exp(-x*s),float(x>=1.),.002)

    def test_frequency_zero_and_moments(self):
        rule = Scheme(writer=.32,reader=.36,keep=.4,linked=.15)
        # t = 1 at j = 0. The real transform recursion uses separate lag filters.
        w = Window(.03,3072)
        small = transform(rule,low=35.,high=8.,step=1)
        second,mean,raw = moments(rule)
        self.assertTrue((second>0).all())
        rho,_,h = rule.perron()
        self.assertGreater(raw,mean**2)
        pm = rule.arrival_means(1400).sum(axis=1)/rule.d
        discount = rho**(-np.arange(1,1401))
        self.assertAlmostEqual(mean,discount@pm@h)
        self.assertAlmostEqual(raw-mean**2,(discount**2)@pm@second)
        # Asymptotic moments using an entirely real evaluation.
        i = np.argmin(abs(small.axis+12.))
        t = exp(small.axis[i])
        _,v,a = small.intensity[i].sum(axis=0)
        self.assertAlmostEqual(mean,v/t,delta=.003)
        self.assertAlmostEqual(raw,small.phi[i]*(a+v*v)/t**2,delta=.06)
        # Integral of the passage-time distribution must reproduce E exp(-D).
        m = 200.
        c = calendar({"m":rule},m,370,window=w)["m"]
        unif = np.exp(-m/rho**np.arange(371))
        lo = c.lower[:-1]@np.diff(unif)
        hi = c.upper[1:]@np.diff(unif)+unif[0]+1-unif[-1]
        target = 1-small.phi[np.argmin(abs(small.axis))]
        self.assertLessEqual(lo,target)
        self.assertGreaterEqual(hi,target)
        self.assertLess(hi-lo,.07)

    def test_refinement_and_phase(self):
        rule = Scheme(local=.985,d=4,writer=.3,reader=.33)
        rho = rule.perron()[0]
        cases = dict(a=rule,b=replace(rule,loss=.4,reader_law=(0.,1.,0.,0.)),
                     c=replace(rule,writer=0.))
        w = Window(.032,4096)
        a = calendar(cases,23.,214,window=w)
        b = calendar({"q":rule},rho**7*23.,221,window=w,start=45.)["q"]
        np.testing.assert_array_equal(a["a"].midpoint(),a["b"].midpoint())
        np.testing.assert_allclose(a["a"].midpoint(),b.midpoint()[7:],atol=2.e-11)
        np.testing.assert_array_equal(a["c"].midpoint(),0.)
        f = calendar({"a":rule},23.,214,window=Window(.018,8192))["a"]
        self.assertTrue((f.lower<=a["a"].upper).all() and (f.upper>=a["a"].lower).all())
        self.assertGreater(f.lower[-1],.58)
        self.assertLess((f.upper-f.lower).max(),.02)

    def test_reject(self):
        a,b = Scheme(),Scheme(local=.7)
        self.assertRaises(ValueError,calendar,{"a":a,"b":b},5,40)
        self.assertRaises(ValueError,calendar,{"a":b},4.,30)
        self.assertRaises(ValueError,Window,.5)
        self.assertRaises(ValueError,calendar,{},4.,30)


if __name__=="__main__":
    unittest.main()
