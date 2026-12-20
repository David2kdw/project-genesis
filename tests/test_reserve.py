import unittest
from fractions import Fraction as Q
from itertools import product
from math import exp,log

import numpy as np

from genesis.reserve import (Cycle,certainty,distribution,divergence,ideal,innovations,
                            quench,renyi,tilt)
from genesis.reserve_exact import Ladder,ln_fraction


class TraceTests(unittest.TestCase):
    def test_permutation_and_noise(self):
        p=[.02,.63,.35]
        d=[.1,.2,.7]
        expected=np.zeros((3,3))
        for old,inc,noise in product(range(3),repeat=3):
            new=(old+inc)%3
            trace=(old+noise)%3
            y=(new-trace)%3
            self.assertEqual(trace,(new-y)%3)
            expected[new,y]+=p[inc]*d[noise]/3
        mixed=innovations(p,d)
        np.testing.assert_allclose(expected,np.tile(mixed/3,(3,1)))
        np.testing.assert_allclose(innovations(p,[0,1,0]),np.roll(p,-1))
        np.testing.assert_allclose(innovations(p,[1/3]*3),np.full(3,1/3))
        self.assertLess(renyi(mixed,1),renyi(p,1))

    def test_ratio_and_expected_gain(self):
        p=distribution([.7,.25,.05])
        q=distribution([.4,.2,.4])
        self.assertAlmostEqual(exp(0),np.exp(quench(q)).mean())
        self.assertAlmostEqual(Cycle(p,q,.1).value(),renyi(p,1)-divergence(p,q)-.1)
        self.assertAlmostEqual(renyi(p,0),0)
        self.assertAlmostEqual(renyi([.5,.5],.3),0)

    def test_tilt_and_optimality(self):
        for law in ([.32,.68],[.02,.80,.18],[.23,.42,.11,.24]):
            p=distribution(law)
            grid=[renyi(p,a) for a in np.linspace(0,1,51)]
            self.assertTrue(all(a<b for a,b in zip(grid,grid[1:])))
            h=.45*grid[-1]
            theta,attains=ideal(p,h)
            a=1/(1+theta)
            self.assertAlmostEqual(h,renyi(p,a))
            best=Cycle(p,attains,h)
            mean=Cycle(p,p,h)
            self.assertGreater(best.value(),0)
            self.assertLess(best.value(),mean.value())
            self.assertGreater(theta,mean.exponent)
            self.assertAlmostEqual(best.value(theta),0)
            self.assertAlmostEqual(theta,best.exponent)
            for v in (0.,.2,.4,.6,.8,1.):
                self.assertLessEqual(Cycle(p,tilt(p,v),h).exponent,theta+1.e-10)
            self.assertEqual(ideal(p,grid[-1])[0],0)

    def test_small_argument(self):
        w=np.array([-3.,.2,1.5])
        p=np.array([.1,.6,.3])
        sigma=p@((w-p@w)**2)
        self.assertAlmostEqual(certainty(w,p,1.e-7),p@w-.5*sigma*1.e-7,places=12)
        self.assertTrue(np.isfinite(certainty(w,p,1.e6)))

    def test_return_convolution(self):
        cycle=Cycle.finite([.9,.1],[[.74,.26],[.6,.4]],.05)
        path=list(cycle.contributions())
        result=[]
        for row in product(range(2),repeat=len(path)):
            prob=np.prod([p[i] for i,(p,w) in zip(row,path)])
            val=sum(w[i] for i,(p,w) in zip(row,path))
            result.append((prob,val))
            self.assertGreaterEqual(val-cycle.load,-cycle.cushion-1.e-12)
        for z in (.1,1.,3.):
            self.assertAlmostEqual(-log(sum(v*exp(-z*w) for v,w in result))/z-.05,cycle.value(z))
        self.assertAlmostEqual(sum(prob*exp(w)/(.9 if j<4 else .1)/2
                                   for j,(prob,w) in enumerate(result)),1.)
        self.assertLess(cycle.value(),Cycle(cycle.source,cycle.setting,cycle.load).value())
        values=cycle.sample(np.random.default_rng(82),65536)
        self.assertLess(abs(values.mean()-cycle.value()),5*np.sqrt(cycle.variance/len(values)))

    def test_invalid(self):
        for args in ([1.],[1.,0.],[.1,.2],[.3,np.nan]):
            with self.assertRaises(ValueError):
                distribution(args)
        with self.assertRaises(ValueError):
            innovations([0,1],[0,0,1])
        with self.assertRaises(ValueError):
            Cycle([.5,.5],[.1,.7,.2],1.)
        with self.assertRaises(ValueError):
            Cycle([.5,.5],[.4,.6],.2,([.4,.6],))
        with self.assertRaises(ValueError):
            ideal([.3,.7],0)


class LadderTests(unittest.TestCase):
    def test_exact(self):
        for k,n,p in product((1,2,4),(0,1,3,8),(Q(1,3),Q(3,4),Q(27,32))):
            lab=Ladder(n,p,k)
            mean,second=lab.moments()
            self.assertEqual(mean[-1],lab.full_mean())
            for i in range(n+1):
                def step(v):
                    return p*v[min(n,i+1)]+((1-p)*v[i-k] if i>=k else 0)
                self.assertEqual(mean[i],1+step(mean))
                self.assertEqual(second[i],1+2*step(mean)+step(second))
            values=[j*j+1 for j in range(n+1)]
            self.assertEqual(lab.full_reward(values),lab.reward(values)[-1])
            self.assertAlmostEqual(ln_fraction(mean[-1]),log(float(mean[-1])),places=10)

    def test_sampling_and_sparse_ladder(self):
        lab=Ladder(5,Q(3,4),3)
        m,v=lab.moments()
        life=lab.sampled(np.random.default_rng(194),8192)
        self.assertLess(abs(life.mean()-float(m[-1])),5*np.sqrt(float(v[-1]-m[-1]**2)/len(life)))
        self.assertGreater(ln_fraction(Ladder(2048,".95").full_mean()),1500)
        with self.assertRaises(ValueError):
            Ladder(5000,".95").transition()
