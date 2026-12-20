import unittest
from math import pi, sqrt
from itertools import product

import numpy as np

from experiments.occupancy_check import distribution, analytic
from experiments.convention_counts import covered
from experiments.convention_exact import delivered
from genesis.conventions import Binary, moments
from genesis.offer_time import constants, gap, unit_mean, unit_second
from genesis.offers import census_update


class CriticalTest(unittest.TestCase):
    def test_distribution(self):
        for pool, free in [(99,200),(400,5100),(81,2000),(161,144)]:
            p = distribution(pool,free)
            target,sq = analytic(pool,free)
            axis = np.arange(free+1,dtype=float)
            self.assertAlmostEqual(p@axis,target,places=9)
            self.assertAlmostEqual(p@(axis-target)**2,sq,places=9)
            draw = covered(np.random.default_rng(106),pool,free,30000)
            self.assertLess(abs(np.mean(draw)-target),4.5*sqrt(sq/len(draw)))
            self.assertLess(abs(np.var(draw)/sq-1),.075)

    def test_joint_variance(self):
        for u in (0., .003, .02):
            model = constants(u)
            law, q, freq = model.rule, model.weights, model.mix
            y = 0.
            for w,r,k in np.ndindex(law.size):
                ma = sq = 0.
                for home, spare, prob in delivered(law, r, k):
                    total = home+spare
                    for flip in product((0,1), repeat=2*total):
                        n = sum(flip)
                        p = prob*u**n*(1-u)**(len(flip)-n)
                        weight = sum(q[w^flip[2*i],r^flip[2*i+1],w if i<home else 2]
                                     for i in range(total))
                        ma += p*weight
                        sq += p*weight*weight
                self.assertAlmostEqual(ma,q[w,r,k],places=13)
                y += (sq-ma**2)*freq[w,r,k]
            self.assertAlmostEqual(y,model.variance,places=13)
            s = 1.e-4
            def slope(u):
                z = census_update(law,freq*u)
                return np.sum(q*(freq*u-z))/u**2
            self.assertAlmostEqual(2*slope(s/2)-slope(s),model.loss,places=8)

    def test_odd_decay(self):
        for e in (1.e-4,.001,.003,.02):
            model=constants(e)
            op=Binary.given(model.rule)
            b=np.linalg.eigvals(op.odd(np.zeros(8))).real.max()
            self.assertAlmostEqual(1-b,gap(model.rule),places=13)
        self.assertAlmostEqual(gap(constants(1.e-5).rule)/1.e-10,9.94277,delta=.002)

    def test_moment_equations(self):
        self.assertAlmostEqual(unit_mean(),pi**1.5/2)
        self.assertGreater(unit_mean(1.),0.)
        self.assertGreater(unit_second(),unit_mean()**2)
        for mean,source in [(unit_mean, lambda x:1.),(unit_second,lambda x:2*unit_mean(x))]:
            for x in (.1,.9,2.):
                h=2.e-4
                prev,y,after=(mean(x+v*h) for v in (-1,0,1))
                err=.5*x*(after+prev-2*y)/h**2-x**2*(after-prev)/(2*h)+source(x)
                self.assertLess(abs(err),3.e-6)
        self.assertAlmostEqual(unit_mean(25.),unit_mean()-1./25,delta=3.e-5)

    def test_timing_limits(self):
        stable=constants(0.)
        positive=constants(.003)
        self.assertAlmostEqual(stable.mean(),32.046671866,places=7)
        self.assertAlmostEqual(positive.mean(),15.152310135,places=7)
        self.assertAlmostEqual(stable.mean()/constants(1.e-8).mean(),
                               sqrt(.5/(.5-20478/51875)),places=6)
        self.assertAlmostEqual(moments(positive.mix)[4],0.)
        self.assertEqual(moments(stable.mix)[4],1.)
