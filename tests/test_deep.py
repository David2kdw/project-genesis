import unittest
from decimal import Decimal,localcontext
from math import log

from experiments.common import read
from experiments.deep import context,D,covers,evaluate,inputs,paths,start
from experiments.provision_proof import SCALE
from genesis.prism import scales


class LargePowers(unittest.TestCase):
    def test_inputs_and_cover(self):
        for key in (".13",".15"):
            _,bounds = context(key)
            with localcontext() as ctx:
                ctx.prec = 120
                x = Decimal(2).ln()*SCALE
                self.assertLess(bounds.lo,x)
                self.assertLess(x,bounds.hi)
                for q in covers(key):
                    for i in range(11):
                        u = q.center*i//10
                        y = (1-(-Decimal(u)/D).exp())*D
                        self.assertLessEqual(q.get(u,False),y)
                        self.assertLessEqual(y,q.get(u,True))

    def test_finite_cut(self):
        for key in (".13",".15"):
            a = scales(float(key))
            for p in (8,16):
                r,cert = evaluate((read("configs/deep.json"),key,p))
                self.assertEqual(cert["prefix"],0)
                self.assertAlmostEqual(a.gap(4**p),r["delta"],places=12)
                n,l,_ = a.reference(r["delta"])
                self.assertEqual(n,r["N"])
                self.assertAlmostEqual(l-p*log(2.),r["offset"],places=7)
                self.assertAlmostEqual(a.cut(r["delta"],precision=46)*2**p,
                                       r["scaled_cut"],delta=1.e-7)

    def test_prefix_vs_direct(self):
        # At 2**(-90) a direct sign is still resolved on the fixed grid.
        for key in (".13",".15"):
            z = inputs(read("configs/deep.json"),key,90)
            switch,ref = paths(z)
            self.assertTrue(0<switch.step<ref.step)
            for y in (1,48):
                # Compare to a higher-precision central path at admitted B and theta.
                with localcontext() as ctx:
                    ctx.prec = 100
                    S = Decimal(D)
                    B = Decimal(z.Bmin+z.Bmax)/(2*S)
                    a = Decimal(z.a)/S
                    n = m = Decimal(z.tlo+z.thi)/(2*S)
                    s,w = Decimal(y)/(2**z.p),Decimal(0)
                    for i in range(switch.step):
                        q = B*m/(3*(a+B*m))
                        x = n*(a+B*m*(1+s*w/3))
                        n,m = 1-(1-2*x-(-x).exp()).exp(),n
                        s,w = (s+q*w)/(1+q*s*w),s
                    left = start(z,switch,y*z.precision,False)
                    right = start(z,switch,y*z.precision,True)
                    for lo,v,hi in zip(left,(n,m,s,w),right):
                        self.assertLessEqual(lo,v*S)
                        self.assertLessEqual(v*S,hi)
