"""Analytic and numerical controls for H1."""
import unittest
from math import exp,log

import numpy as np
from scipy.optimize import minimize_scalar

from genesis.traffic import (binary_kl,Blind,common,Convention,crossover,density_floor,
                             floor_nats,minimum,search,threshold_by_alphabet,thresholds)


class Traffic(unittest.TestCase):
    p = Convention(d=8,same=.96,setting=.15,reset=.97,success=.99,local=0.,change=0.)

    def test_cover_and_derivatives(self):
        for h in (0.,.37,1.):
            v = Blind(h)
            self.assertEqual(v.cover(0.),0.)
            self.assertEqual(v.acceptance(0.),1.)
            for z in (1.e-4,.01,.1,1.,2.,3.):
                left = exp(-z)
                first = 1-left
                expected = first+left*(1-exp(-h*(z-first)))
                self.assertAlmostEqual(v.cover(z),expected)
                self.assertAlmostEqual(v.load(expected),z)
                a,b = v.derivatives(z)
                step = 1.e-6
                self.assertAlmostEqual((v.cover(z+step)-v.cover(z-step))/(2*step),a)
                self.assertAlmostEqual((v.derivatives(z+step)[0]-v.derivatives(z-step)[0])/(2*step),b)
            dx = .0001
            ratio = (v.cost(dx)-1.-v.quadratic*dx)/dx**2
            self.assertAlmostEqual(ratio,v.inverse_cubic,delta=.0002)

    def test_tangent(self):
        for h in (0.,.4,1.):
            f = Blind(h)
            g = f.lower_delivery()
            self.assertAlmostEqual(g,f.boundary(g).slope,places=10)
            for a in (.03,.53,.94,.99,.999999):
                m = f.boundary(a)
                self.assertAlmostEqual(f.cover(m.load),m.density)
                self.assertAlmostEqual(f.derivatives(m.load)[0]*(a+2*m.slope*m.density),1.,places=9)
                z = minimize_scalar(lambda u:(f.cost(u)-a)/u,method="bounded",bounds=(0,1),
                                    options=dict(xatol=1.e-11))
                self.assertAlmostEqual(z.fun,m.slope,places=9)
                if m.slope<.999:
                    self.assertEqual(len(f.roots(a,m.slope-.000001)),0)
                    self.assertEqual(len(f.roots(a,m.slope)),1)
                    y = f.roots(a,m.slope+.000001)
                    self.assertEqual(len(y),2)
                    self.assertTrue(y[0]<m.density<y[1])
                    for n in y:
                        self.assertAlmostEqual(f.cover(n*(a+(m.slope+.000001)*n)),n)

    def test_nonzero_basin(self):
        v = Blind()
        b = thresholds(self.p,v)
        self.assertIsNotNone(b["upper"])
        for y,x,target in ((1.,1.,b["upper"]),(.5*b["lower"],.5*b["lower"],0.),
                           (.99,.88,b["upper"])):
            for j in range(1600):
                y,x = x,common(self.p,v,x,y)
            self.assertAlmostEqual(x,target,places=8)
        self.assertIsNone(thresholds(self.p,v,.5)["upper"])

    def test_information_floor(self):
        self.assertAlmostEqual(binary_kl(0.,.56),-log(.44))
        self.assertAlmostEqual(binary_kl(1.,.52),-log(.52))
        self.assertAlmostEqual(crossover(),.50608551274875)
        for h in (0.,.04,.43,.5,.76,1.):
            y,q = floor_nats(h)
            u,w = floor_nats(h,relax=True)
            c = (1.-h)/2
            self.assertLessEqual(u,y+1.e-13)
            self.assertGreaterEqual(u+1.e-14,2*c*c)
            self.assertAlmostEqual(min(binary_kl(1/d+c,1/d) for d in range(2,201)),y)
            self.assertAlmostEqual(minimize_scalar(lambda q:binary_kl(q+c,q),
                                   method="bounded",bounds=(0.,1.-c)).fun,u,places=8)
            self.assertAlmostEqual(density_floor(Blind(h),0.)[1],y)
            self.assertGreater(density_floor(Blind(h),.1)[1],y)

    def test_alphabet_branch(self):
        for v,L,g,r,k in ((Blind(),.3,.99,.97,1.),(Blind(.7),.1,.95,1.,.7),
                           (Blind(1.),.3,.999,.97,1.),(Blind(),.3,.95,1.,.5)):
            row,last,tail,t = search(v,L,g,r,k)
            direct,n,_ = minimum(v,L,g,r,k)
            self.assertEqual(direct,row)
            if direct is not None:
                self.assertLess(row["nats"],tail)
                self.assertLessEqual(t,last)
                for d in (last+1,last+71,last*5):
                    test = threshold_by_alphabet(d,v,L,g,r,k)
                    if test["nats"] is not None:
                        self.assertGreaterEqual(test["nats"],tail)
            else:
                self.assertIsNone(tail)

    def test_rejections(self):
        self.assertRaises(ValueError,Blind,1.1)
        self.assertRaises(ValueError,Blind().cover,-.1)
        self.assertRaises(ValueError,Blind().boundary,1.)
        self.assertRaises(ValueError,binary_kl,.2,0.)
        self.assertRaises(ValueError,thresholds,Convention(),Blind())
        self.assertRaises(ValueError,threshold_by_alphabet,2,Blind(),0.,.99,1.)
        self.assertRaises(ValueError,density_floor,Blind(),1.)


if __name__=="__main__":
    unittest.main()
