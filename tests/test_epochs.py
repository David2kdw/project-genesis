import math
import shutil
import unittest

import mpmath as mp
import numpy as np

from genesis import epochs
from genesis.relations import Relations
from experiments import epoch_bound,epoch_check,orientation


class TwoEpochs(unittest.TestCase):

    def test_conditional_mean(self):
        y = np.array([1.,-5.,4.,1.5,7.,-1.3])
        s = .2
        g = Relations(2, [(0,1)]*len(y),noise=s)
        for h in (np.array([-1.,0.,1.,-.3,.7,.5]), np.ones_like(y),np.zeros_like(y)):
            f,r = g.binary(h)
            self.assertAlmostEqual(epochs.linear(y,h,s), f @ y)
            self.assertAlmostEqual(epochs.linear(y+10,h,s),f @ y+10)
            self.assertAlmostEqual(epochs.moments(y+10,h,s),epochs.moments(y,h,s)+10)
            self.assertAlmostEqual(epochs.orient(y,h,s,center=1.,radius=0.),1.)
            x,v = epochs.finite(y,h,s)
            u,w = epochs.finite(y[::-1]-2,h[::-1],s)
            self.assertAlmostEqual(u,x-2)
            self.assertAlmostEqual(v,w)
        for sign in (-1,1):
            x,v = epochs.finite(y,sign*np.ones_like(y),s)
            self.assertAlmostEqual(x,y.mean())
            self.assertAlmostEqual(v,s/len(y)+1+sign)
        x,v = epochs.finite([4.],[.2],1.)
        self.assertEqual(x,4.)
        self.assertAlmostEqual(v,2.2)

    def test_invalid(self):
        for x,y in [([],[]),([1.],[1.2]),([1.,2.],[.4]),([np.nan],[0.])]:
            with self.assertRaises(ValueError):
                epochs.finite(x,y,.7)
        with self.assertRaises(ValueError):
            epochs.finite(np.zeros(21),np.zeros(21),.7)

    def test_sign(self):
        for t in [0.,.01,1.,11.,89.]:
            approx = orientation.mmse(t)
            direct = epoch_check.binary(t)
            self.assertAlmostEqual(approx/direct,1.,places=10)
        g = orientation.Difference(1.)
        self.assertGreater(g.value(.125),0.)
        self.assertIsNone(g.boundary())
        g = orientation.Difference(4.)
        self.assertLess(g.value(.125),0.)
        self.assertAlmostEqual(g.boundary(),.4157096898)
        self.assertGreater(orientation.Difference(16.).value(.125),0.)
        for b in (1.,4.,16.):
            a,c = orientation.Difference(b).risks(.125)
            self.assertAlmostEqual(a,epoch_check.noisy(.125,b))
            self.assertAlmostEqual(c,epoch_check.erasure(.125,b))

    def test_exponential_enclosure(self):
        S = epoch_bound.S
        with mp.workdps(70):
            for p in (0,1,17,10**10,2**31,10**16,7290000000000000000,
                      S,30*S//7, 15*S, 60*S-1,60*S,100*S):
                q = S*mp.exp(-mp.mpf(p)/S)
                self.assertLessEqual(epoch_bound.lower(p),q)
                self.assertLessEqual(q,epoch_bound.upper(p))
            self.assertLess(epoch_bound.PI_LO,S*mp.pi)
            self.assertGreater(epoch_bound.PI_HI,S*mp.pi)
            self.assertLess(epoch_bound.LN_LO,S*mp.log(2))
            self.assertGreater(epoch_bound.LN_HI,S*mp.log(2))
        for t in (0,.1,2.,5.,10.):
            l,r = epoch_bound.psi(round(t*S),round(t*S))
            self.assertLessEqual(l/S,orientation.mmse(t)+1.e-15)
            self.assertLessEqual(orientation.mmse(t),r/S+1.e-15)

    @unittest.skipUnless(shutil.which("c++"),"a C++17 compiler is required for integration checks")
    def test_grid(self):
        from experiments.epoch_grid import compile_grid, Grid
        g = Grid(compile_grid())
        for m in (1,3,9):
            rng = np.random.default_rng(723)
            y = rng.normal(4.,1.,(8,m))
            h = rng.uniform(-1,1,(8,m))
            x,v,_ = g(y,h,1.,phase=.25)
            exact = np.array([epochs.finite(yi,hi,1.) for yi,hi in zip(y,h)]).T
            np.testing.assert_allclose(np.stack((x,v)),exact,atol=1.e-8)
        with self.assertRaises(ValueError):
            g(y[:1],h,.2)
        with self.assertRaises(ArithmeticError):
            g(y,h,-.2)
