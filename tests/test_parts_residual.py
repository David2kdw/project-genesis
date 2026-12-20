import unittest
from dataclasses import replace

import numpy as np

from experiments.parts_clock import grid
from experiments.parts_plan import design
from experiments.parts_kernel import simulate
from experiments.parts_residual import backwards,scheduled
from experiments.saddle import simulate as homogeneous


class Scheduled(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg,cls.trials,cls.constants = design()

    def test_backward(self):
        for c in self.constants.values():
            for g in (.2,1,4):
                z = backwards(c,g,bins=400,freq=80,stop=24)
                y = grid(c.expense(g),200,80,stop=32)[2]
                self.assertAlmostEqual(z.initial,y["mean"],delta=.002)
                self.assertGreater(z.gradient.min(),0.)

    def test_replay(self):
        for c in (self.trials[1],self.trials[16]):
            p = backwards(self.constants[c.family],c.h/c.m,bins=160,freq=25,stop=8)
            out = simulate(np.random.default_rng(314159),c,16)
            recorded = simulate(np.random.default_rng(314159),c,16,control=p)
            for a,b in zip(out,recorded[:3],strict=True):
                np.testing.assert_array_equal(a,b)
            self.assertTrue(np.isfinite(recorded[-1]).all())

    def test_zero_schedule(self):
        for c in (self.trials[1],self.trials[16]):
            a = self.constants[c.family]
            p = backwards(a,0,bins=600,freq=8,stop=1)
            events,control,first = homogeneous(np.random.default_rng(13),c.rule,c.service,
                                               a.B,c.K,c.init,c.init,c.cut,64)
            h,cv,f = scheduled(np.random.default_rng(13),c,64,p)
            np.testing.assert_array_equal(events[:,:2],h)
            np.testing.assert_array_equal(first,f)
            # Different numerical gradients of the same expected remaining time.
            np.testing.assert_allclose(cv,control,atol=1.,rtol=.002)
            with self.assertRaises(ValueError):
                scheduled(np.random.default_rng(13),c,1,replace(p,saturation=c.K))
            with self.assertRaises(TimeoutError):
                scheduled(np.random.default_rng(13),c,1,p,cap=1)

    def test_streams_and_sign(self):
        c = next(s for s in self.trials if s.name()=="once_four_20")
        p = backwards(self.constants[c.family],4,bins=180,freq=24,stop=8)
        for schedule in (False,True):
            rng = np.random.default_rng(271828)
            if schedule:
                hits,cv,_ = scheduled(rng,c,192,p)
            else:
                hits,_,_,cv = simulate(rng,c,192,control=p)
            self.assertLess(np.std(hits[:,0]-cv),np.std(hits[:,0]))
            self.assertLess(abs(cv.mean()),4.*np.std(cv)/np.sqrt(len(cv)))
