from math import exp
import unittest

import numpy as np

from genesis.assembly import Scheme
from genesis.origins import weights, transform
from genesis.passage import calendar, Window, moments
from genesis.recovery import Retention


class RecoveryTest(unittest.TestCase):
    def test_retained(self):
        for p in (Scheme(),Scheme(local=.92,writer=.33,reader=.33,linked=.04),
                  Scheme(d=4,local=.99,simultaneous=0.,keep=.5)):
            a = Retention(p,1.)
            np.testing.assert_allclose(a.survival(),p.survival())
            np.testing.assert_allclose(a.means(),p.means())
            self.assertAlmostEqual(a.contact_constant(),p.contact_constant())
            self.assertAlmostEqual(a.rate(),p.summary()["rate"])
            self.assertAlmostEqual(a.agreement(2.)["offset_low"],p.summary()["one_offset"])
            np.testing.assert_array_equal(a.recovered(),0.)

    def test_thinning(self):
        p = Scheme(local=.91,writer=.35,reader=.29)
        for w in (0.,.5,.98,.99,.997,1.):
            a = Retention(p,w)
            k = 1.-a.pair*a.survival()
            mix = (1-p.local)*k[0]+p.local*k[1]
            z = p.tickets(True)[:2]@np.array([1.,mix,k[0]*mix])
            np.testing.assert_allclose(z,1.-a.survival())
            self.assertEqual(a.root>1.,a.rate()>0.)
            if a.root<=1.:
                self.assertRaises(ValueError,a.perron)
                continue
            b = weights(p,retain=w,step=1)
            self.assertAlmostEqual(1.-exp(-a.rate()),b["share_total"],places=9)
            self.assertAlmostEqual(b["partition_gap"],0.,places=9)
            tr = transform(p,retain=w,step=1,center=-14.)
            i = np.argmin(abs(tr.axis+14.))
            _,m,m2 = moments(p,w)
            _,v,s = tr.intensity[i].sum(axis=0)
            self.assertAlmostEqual(v*exp(14.)/m,1.,delta=.001)
            self.assertAlmostEqual(tr.phi[i]*(s+v*v)*exp(28.)/m2,1.,delta=.002)

    def test_alive_sums(self):
        p = Scheme(writer=.33,reader=.33,reader_law=(.95,.05))
        a = Retention(p,.99)
        np.testing.assert_allclose(a.survive_sum(length=1),np.full((2,2),1./a.root))
        double = p.tickets(True)[[0,1,0,2]]@np.array([0.,a.pair,1-(1-a.pair)**2])
        np.testing.assert_allclose(a.survive_sum(length=2),
            1./a.root+double.reshape(2,2)/a.root**2)
        k = a.recovered()
        self.assertGreater(k[0,0],k[1,0])
        self.assertLess(k[0,1],k[1,1])
        self.assertTrue(np.all(a.recovered(length=10)<k))
        self.assertTrue(np.all(a.singles()>0))
        for z in (1.,4.):
            opened = a.agreement(z)
            closed = a.agreement(z,enabled=False)
            for key in ("origin","offset","matched"):
                self.assertLess(opened[key+"_high"],closed[key+"_high"])
                self.assertLess(opened[key+"_low"],opened[key+"_high"])

    def test_cdf_integral(self):
        p = Scheme(local=.95,writer=.33,reader=.33)
        a = Retention(p,.994)
        c = calendar({"test":p},400.,400,window=Window(.025,4096),retain=a.keep)["test"]
        self.assertAlmostEqual(c.probability,1.-exp(-a.rate()))
        y = np.exp(-400./a.root**np.arange(401))
        tr = transform(p,step=1,retain=a.keep)
        expect = 1.-tr.phi[np.argmin(abs(tr.axis))]
        self.assertLess(c.lower[:-1]@np.diff(y),expect)
        self.assertGreater(c.upper[1:]@np.diff(y)+y[0]+1.-y[-1],expect)
