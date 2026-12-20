import unittest
from math import inf

import numpy as np

from genesis.audience import Audience
from genesis.conventions import Convention
from genesis.passage_law import passage,slope_table,mean,integral,slope
from genesis.saddle import coefficients,one_step,useful,physical,explicit_sites,evolution
from genesis.traffic import Blind,rates
from experiments.passage_chain import check


class Saddle(unittest.TestCase):
    rule = Convention(8,.96,.15,.97,.99,0,0)

    def test_expansion(self):
        for eta in (0,.5,1):
            service = Blind(eta)
            z = coefficients(self.rule,service)
            n,B,b = z.theta,z.B,z.beta
            self.assertAlmostEqual(evolution(self.rule,service,B,n,n),n,places=13)
            def change(x,d,fix=True,offset=0):
                u,v = n+x+b*d/(1+b),n+x-d/(1+b)
                y = z.project(u,v,corrected=fix)
                a = evolution(self.rule,service,B+offset,u,v)
                return y,z.project(a,u,corrected=fix)-y
            h = 4.e-4
            for u,v in ((0,1),(1,0),(1,1),(.5,-.5)):
                def quad(step,fix):
                    return sum(change(step*u,step*v,fix)[1] for step in (step,-step))/(2*step**2)
                for fix in (True,False):
                    expected = -z.kappa*u**2+(0 if fix else z.c*u*v+z.e*v*v)
                    self.assertAlmostEqual((4*quad(h,fix)-quad(2*h,fix))/3,expected,delta=1.e-8)
            third = (change(h,0)[1]-change(-h,0)[1])/(2*h**3)
            self.assertAlmostEqual(third,z.gamma,delta=2.e-6)
            self.assertAlmostEqual(z.alpha,(change(0,0,offset=h)[1]-
                                   change(0,0,offset=-h)[1])/(2*h),delta=1.e-8)
            self.assertAlmostEqual(z.D*z.L*z.kappa,1.)
            self.assertAlmostEqual(z.D*z.sigma2/z.L**2,1.)
            self.assertAlmostEqual(z.window(8000,0),z.B)
            self.assertAlmostEqual(z.start_log,(1-z.gamma/z.kappa**2)/3)
            np.testing.assert_allclose(z.alternate(),(z.L,z.D,z.alpha))

    def test_aggregate_equivalence(self):
        for eta in (0,.5,1):
            s = Blind(eta)
            z = coefficients(self.rule,s)
            a = useful(self.rule,z.B)
            for h in (1.,.95,.91):
                b = physical(self.rule,z.B,h)
                self.assertAlmostEqual(rates(b,h)[1],z.B)
                np.testing.assert_allclose(explicit_sites(self.rule,z.B,h),
                                           a.delivered()[0,[a.d,0]],atol=5.e-16)
                if h<1.:
                    m = Audience(b,3,h,service=s)
                    for x,y in ((z.theta,z.theta),(.36,.8),(.1,0.),(.9,1.)):
                        np.testing.assert_allclose(m.noise(x,y),one_step(a,s,z.B,x,y))
        for k in (0.,.01,1.2):
            with self.assertRaises(ValueError):
                physical(self.rule,z.B,k)

    def test_noncritical_rejection(self):
        with self.assertRaises(ValueError):
            coefficients(Convention(2,.91,.66,.96,.90,0,0),Blind())
        with self.assertRaises(ValueError):
            passage(1.01)
        with self.assertRaises(ValueError):
            passage(0,s=[-.1])

    def test_crossing(self):
        for l in (-.5,0.,.5):
            starts = (inf,0.,-.17)
            a,b,c = passage(l,starts,s=(0.,.1,.5))
            self.assertAlmostEqual(a.mean,mean(l),places=9)
            for x,p in zip(starts,[a,b,c]):
                self.assertAlmostEqual(p.mean,integral(l,x),places=9)
                self.assertEqual(p.laplace[0],1.)
                self.assertTrue(1>p.laplace[1]>p.laplace[2]>0)
                self.assertGreater(p.variance,0)
            if not l:
                self.assertAlmostEqual(2*a.mean,3*b.mean,places=9)
            for x,y in zip((a,b),check(l,R=30,mesh=140)):
                np.testing.assert_allclose([x.mean,x.variance,*x.laplace[1:]],
                                           [y.mean,y.variance,*y.laplace],rtol=.00018)

    def test_table(self):
        for l in (-1.,0.,.5):
            w = slope_table(l,8192)
            u = np.linspace(-.998,.998,30)
            v = u/(1.-abs(u))
            test = np.interp(u,np.linspace(-1,1,len(w)),w)/(1+v*v)
            np.testing.assert_allclose([slope(l,x) for x in v],test,rtol=1.e-5)
            self.assertEqual(float(w[0]),1.)
