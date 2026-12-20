from dataclasses import replace
import unittest

import numpy as np

from experiments.parts_audit import CASES,permutations_law,collapsed_law,check
from experiments.parts_clock import grid,oscillator
from experiments.parts_kernel import simulate,step
from experiments.parts_plan import design,keys
from genesis.parts import Cost
from genesis.passage_law import integral
from genesis.traffic import rates


class ManyParts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg,cls.trials,cls.constants = design()

    def test_matching(self):
        for case in CASES+[(5,(0,3,0,2,0),(1,1,1,1,1)),(6,(2,2,2),(2,2,2))]:
            self.assertEqual(permutations_law(*case),collapsed_law(*case))

    def test_transition(self):
        for c in (self.trials[0],self.trials[-1]):
            x = check(c,0,n=32768)
            self.assertLess(x["transition_tv"],.04)
            self.assertLess(x["contact_tv"],.022)

    def test_two_interfaces(self):
        # A single trajectory's first draw must exactly match the step audit.
        for a in (self.trials[0],self.trials[-1]):
            c = replace(a,m=6,h=5,init=55,cut=26,dates=(1,2,3,9,17))
            z = np.full(5,11)
            v = step(np.random.default_rng(731),c,c.K,z,z,1)[0]
            h,y,f = simulate(np.random.default_rng(731),c,1)
            np.testing.assert_array_equal(f[0,:2],v[1:3].sum(1))
            j = v[-1]
            np.testing.assert_array_equal(y[0,0],[j.sum(),55,(j>0).sum(),j@j,j@z,z@z,j.max()])
        with self.assertRaises(ValueError):
            step(np.random.default_rng(123),c,5,[1.1]*5,[0]*5,9)
        with self.assertRaises(ValueError):
            simulate(np.random.default_rng(123),replace(c,cut=c.init),2)

    def test_constants(self):
        self.assertEqual(sum(c.n for c in self.trials),20480)
        lookup,costs = keys(self.trials,self.constants)
        for c in self.trials:
            z = self.constants[c.family]
            self.assertAlmostEqual(rates(c.rule,1.-1./c.h)[1],z.B)
            q = costs[lookup[c.name(),"theory"]]
            self.assertEqual(q.at(0.),0.)
            self.assertLessEqual(q.at(.75),z.expense(np.inf).at(.75))
            self.assertLessEqual(q.at(.75),z.expense(c.h/c.m,stationary=True).at(.75))
        for z in self.constants.values():
            self.assertAlmostEqual(z.lag_cost(10**7,10**7).offset,
                                   z.expense(1.,stationary=True).offset,places=5)
        with self.assertRaises(ValueError):
            Cost(-1.)

    def test_grid_and_oscillator(self):
        a = Cost(0.)
        b = self.constants["once"].expense(1.)
        for c in (a,b):
            t,s,y = grid(c,192,128)
            self.assertLess(y["increase"],1.e-9)
            self.assertLess(y["terminal"],1.e-9)
            self.assertGreater(y["most_negative"],-1.e-8)
            if c==a:
                self.assertLess(abs(y["mean"]-integral(0.,0.)),.001)
            else:
                r = oscillator(np.random.default_rng(739),c,8192,128,32)
                self.assertTrue((r>0).all())
                self.assertLess(abs(r[:,0].mean()-y["mean"]),.025)
                self.assertLess(abs(np.diff(r,axis=1).mean()),.002)
