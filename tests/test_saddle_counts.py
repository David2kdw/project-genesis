import unittest

import numpy as np

from experiments.saddle import simulate
from experiments.saddle_plan import design,scenarios
from experiments.saddle_exact import compare,path_probs
from genesis.audience import Audience
from experiments.audience_reference import tiny
from genesis.saddle import coefficients


class ExactClocks(unittest.TestCase):
    def test_marginal(self):
        cfg,cells = design()
        self.assertEqual(len(cells),126)
        self.assertEqual(sum(c.n for c in cells),172032)
        for _,p,s in scenarios(cfg):
            m = Audience(p,2,.69,service=s)
            u = tiny(m,4,np.array([2,1]),np.array([1,1]))
            v = path_probs(p,s.retry,4,.69,3,2)
            x,y = (np.zeros((7,5,5)) for _ in range(2))
            for (t,f,a,b),q in u.items():
                x[t,f,a+b] += q
            for (_,t,f,_,e),q in v.items():
                y[t,f,f+e] += q
            np.testing.assert_allclose(x,y,atol=2.e-15)

    def test_controls_cannot_change_counts(self):
        cfg,_ = design()
        for _,p,s in scenarios(cfg):
            z = coefficients(p,s)
            def sample(l,bins,cap=200000):
                return simulate(np.random.default_rng(488),p,s,z.B,1031,583,400,72,24,
                                lam=l,bins=bins,cap=cap)
            a,b,c = sample(0.,128)
            x,y,w = sample(.5,256)
            np.testing.assert_array_equal(x,a)
            np.testing.assert_array_equal(c,w)
            self.assertFalse(np.allclose(b,y))
            with self.assertRaises(TimeoutError):
                sample(0.,128,cap=1)

    def test_small_lifetimes(self):
        for name,p,s in scenarios(design()[0]):
            for entry in compare(name+"test",p,s,K=4,now=3,old=1,n=8192):
                self.assertLess(abs(entry["z"]),4.7)
                self.assertLess(entry["first_tv"],.06)

    def test_invalid(self):
        _,p,s = next(scenarios(design()[0]))
        g = np.random.default_rng(456)
        B = coefficients(p,s).B
        for bad in ((1,1,1,0,10),(3,1,1,1,10),(5,1,7,0,10),(3,2,3,1,0)):
            with self.assertRaises(ValueError):
                simulate(g,p,s,B,*bad)
