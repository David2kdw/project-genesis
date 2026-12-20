import unittest
from dataclasses import replace

import numpy as np

from genesis.assembly import Scheme
from genesis.crowding import clearance_survival,services
from genesis.crowdclock import Band,clocks,vertical
from genesis.origins import weights
from genesis.passage import Window,moments,calendar
from genesis.recovery import Retention
from experiments.crowd_vertical import verticals


class RetainedOffers(unittest.TestCase):
    p = Scheme(local=.95,setting=.56,reader=.37,writer=.21,keep=.46,linked=.25)
    keep = .97

    def test_simultaneous_retention(self):
        p = self.p
        w = self.keep
        f = services(p,850,retain=w)["matched"]
        law = Retention(p,w)
        np.testing.assert_allclose(f.arrivals.arrivals.sum(0),law.means())
        np.testing.assert_allclose(clearance_survival(p,1.,w),law.survival())
        np.testing.assert_allclose(f.rates()[0].sum(),law.rate())
        _,m,r = moments(p,w)
        np.testing.assert_allclose(f.amplitudes().sum(axis=1),[m,r-m*m])
        base = weights(p,retain=w)
        for k,x in f.shares().items():
            self.assertAlmostEqual(x,base.get(k,base["share_total"]),places=9)

    def test_pgf_nested(self):
        f = services(self.p,730,retain=self.keep)["collision"]
        p,b = self.p,self.keep**2
        s = f.survival_bounds()[0]
        first = 1.-b*(p.local*s[1:,1]+(1.-p.local)*s[1:,0]*f.q)
        extra = 1.-b*f.q*s[1:,0]
        both = np.column_stack([np.ones(f.T),first,first*extra])
        np.testing.assert_allclose(1.-s[:-1],both@p.tickets(True)[:2].T)
        m,v = f.amplitudes().sum(1)
        z = np.array([-18.])
        _,d1,d2 = f.transforms(z).sum(0)
        np.testing.assert_allclose(m,d1/np.exp(z),rtol=2.e-6)
        np.testing.assert_allclose(v,d2/np.exp(2*z),rtol=2.e-6)
        free = services(p,730)["collision"]
        self.assertLess(f.rates()[1].sum(),free.rates()[0].sum())

    def test_native_multiple_axes(self):
        p,w = self.p,self.keep
        a = services(p,690,retain=w)
        grid = Window(.026,4159)
        s = Band(2.,grid).s
        native = verticals(a,2.,s)
        for k,val in native.items():
            np.testing.assert_allclose(vertical(a[k],2.,s)[0],val[0],atol=5.e-13)
        root = a["matched"].law.perron()[0]
        x = clocks(p,[75],depth=690,retain=w,window=grid,lowest=-4,highest=8,
                   time_roots=dict(ideal=p.perron()[0],actual=root),joint=verticals)
        y = x["matched",(75,"actual")]
        q = calendar({"p":p},75,len(y["lower"])-1,retain=w,window=grid)["p"]
        self.assertTrue(np.all((q.lower<=y["upper"])&(y["lower"]<=q.upper)))
        for k in native:
            slow,fast = x[k,(75,"actual")],x[k,(75,"ideal")]
            self.assertGreater(len(slow["upper"]),len(fast["upper"]))
            self.assertTrue(np.all(slow["lower"][:len(fast["upper"])]<=fast["upper"]))

    def test_nonpositive_growth_rejected(self):
        self.assertRaises(ValueError,services,self.p,retain=.75)
        np.testing.assert_array_equal(clearance_survival(self.p,.9,.75),0.)
        self.assertRaises(ValueError,clocks,self.p,[45],time_roots={"q":1.})
        self.assertRaises(ValueError,services,replace(self.p,local=.1))


if __name__=="__main__":
    unittest.main()
