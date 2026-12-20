import unittest
from dataclasses import replace

import numpy as np

from genesis.assembly import Scheme
from genesis.origins import transform, weights


class OriginsTest(unittest.TestCase):
    def test_positive_law(self):
        for p in (Scheme(),Scheme(d=4,local=.995,keep=.17,linked=.33),
                  Scheme(writer=.31,reader=.38,simultaneous=0.),
                  Scheme(local=.79),Scheme(writer=0.,linked=1.)):
            a,b = weights(p,step=1),weights(p,step=3,low=40.,high=85.)
            self.assertAlmostEqual(a["share_total"],p.summary()["establish"],places=9)
            self.assertAlmostEqual(a["one_pair"]+a["distinct"],a["share_total"],places=10)
            self.assertGreater(a["repeated"],0.)
            self.assertLessEqual(a["repeated"],a["distinct"]/4)
            for key in ("distinct","one_pair","repeated","share_reader","share_simultaneous",
                        "share_writer"):
                self.assertAlmostEqual(a[key],b[key],places=9)
            if p.writer==0.:
                self.assertEqual(a["share_reader"]+a["share_writer"],0.)
            if p.simultaneous==0.:
                self.assertEqual(a["share_simultaneous"],0.)

    def test_symmetry_and_empty(self):
        p = Scheme()
        self.assertEqual(weights(p),weights(replace(p,reader_law=(.86,.14),loss=.27)))
        q = weights(replace(p,writer=0.))
        self.assertEqual(q["share_total"]+q["distinct"]+q["one_pair"],0.)
        self.assertRaises(ValueError,weights,Scheme(local=.4))
        self.assertRaises(ValueError,transform,p,step=0)

    def test_convolution_and_derivatives(self):
        p = Scheme(local=.91,writer=.45,keep=.4,linked=.07)
        step = 8
        data = transform(p,step=step,low=27.,high=10.)
        for x in (-3.,0.,3.):
            i = int(np.argmin(abs(data.axis-x)))
            n = i//step
            direct = np.einsum("jri,jik->rk",p.arrival_means(n),
                                data.lineage[i-step*np.arange(1,n+1)])/p.d
            np.testing.assert_allclose(data.intensity[i],direct,atol=1.e-12)
            for props in (data.lineage,data.intensity):
                # d u / dz = v and d v / dz = v - w, z = log t.
                h = data.axis[1]-data.axis[0]
                deriv = (props[i-2]-8*props[i-1]+8*props[i+1]-props[i+2])/(12*h)
                v,w = props[i,:,1],props[i,:,2]
                np.testing.assert_allclose(deriv[:,:2].T,[v,v-w],atol=1.e-8)


if __name__=="__main__":
    unittest.main()
