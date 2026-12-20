"""Check service-dependent forecasts against independent identities and implementations."""
import unittest
from dataclasses import replace
from math import exp,log

import numpy as np

from genesis.assembly import Scheme
from genesis.crowding import Forecast,background,clearance_survival,services
from genesis.crowdclock import Band,clocks,vertical
from genesis.origins import weights
from genesis.passage import Window,calendar,moments
from experiments.crowd_vertical import verticals


class Crowding(unittest.TestCase):
    p = Scheme(writer=.23,reader=.34,linked=.08,simultaneous=.5,keep=.82)

    def test_stationary_service_and_pgf(self):
        for p in [self.p,replace(self.p,local=1.),replace(self.p,d=3,local=.96)]:
            law = p.tickets(True)
            np.testing.assert_allclose(clearance_survival(p,1.),p.survival(),atol=3e-15)
            for c in (0.,.3,.75,.95,.99,1.):
                x = clearance_survival(p,c)
                M = p.growth()*[c,1.]
                self.assertEqual(bool(x.min()>0.),bool(np.linalg.eigvals(M).real.max()>1))
                # A first ticket sees home or pool. A second ticket sees only pool.
                free_no = 1-c*x[0]
                first_no = (1-p.local)*free_no+p.local*(1-x[1])
                child = [1.,first_no,first_no*free_no]
                np.testing.assert_allclose(law[:2]@child,1.-x,atol=1.e-13)

    def test_matched_formulas(self):
        p = self.p
        f = services(p,920)["matched"]
        np.testing.assert_allclose(f.arrivals.arrivals[1:],p.arrival_means(f.T),atol=1.e-15)
        np.testing.assert_allclose(f.rates()[0],p.means()@p.survival()/p.d)
        _,mean,raw = moments(p)
        np.testing.assert_allclose(f.amplitudes().sum(axis=1),[mean,raw-mean*mean])
        w = weights(p)
        for k,x in f.shares().items():
            self.assertAlmostEqual(x,w.get(k,w["share_total"]),places=9)

    def test_empty_initial_pool(self):
        p = replace(self.p,local=1.)
        a = services(p,520)
        for f in a.values():
            np.testing.assert_array_equal(f.q,1.)
            np.testing.assert_array_equal(f.rates(),a["matched"].rates())
            np.testing.assert_array_equal(f.amplitudes(),a["matched"].amplitudes())

    def test_bounds_and_time_direction(self):
        p = self.p
        a = services(p,740)
        for name,f in a.items():
            s = f.survival_bounds()
            self.assertTrue((np.diff(s,axis=1)>=-5.e-14).all())
            self.assertTrue((np.diff(f.q)>=-1.e-14).all())
            self.assertTrue((s[0]<=s[1]+1.e-15).all())
            y = s[0,1:]
            law = p.tickets(True)
            free = 1.-f.q[:,None]*y[:,:1]
            primary = (1-p.local)*free+p.local*(1.-y[:,1:])
            child = np.column_stack([np.ones(f.T),primary,primary*free])
            np.testing.assert_allclose(child@law[:2].T,1.-s[0,:-1])
            early = services(p,24)[name]
            self.assertTrue((early.rates()[1]>=f.rates()[1]-1.e-14).all())
            self.assertTrue((early.rates()[0]<=f.rates()[0]+1.e-14).all())
            self.assertLess(abs(early.amplitudes()[0].sum()-f.amplitudes()[0].sum()),early.budget())
            if name!="matched":
                self.assertTrue((a["matched"].rates()[0]>f.rates()[0]).all())
            if name!="collision":
                self.assertTrue((a["collision"].rates()[1]<f.rates()[0]).all())

    def test_derivatives_and_shares(self):
        p = self.p
        f = services(p,850)["collision"]
        z = np.array([-4.,-2.,0.,1.,4.])
        dz = .0002
        u,v,w = f.transforms(z).sum(axis=0)
        dif = (f.transforms(z+dz)-f.transforms(z-dz)).sum(axis=0)/(2*dz)
        np.testing.assert_allclose(dif[0],v,atol=2e-8)
        np.testing.assert_allclose(dif[1],v-w,atol=2e-8)
        mean,var = f.amplitudes().sum(axis=1)
        t = 1.e-7
        _,der,second = f.transforms(np.array([log(t)])).sum(axis=0)
        self.assertAlmostEqual(der[0]/t,mean,delta=2.e-5)
        self.assertAlmostEqual(second[0]/t**2,var,delta=1.e-4)
        w = f.shares()
        self.assertAlmostEqual(w["route_total"],w["partition_total"],places=9)
        self.assertAlmostEqual(w["route_total"],1.-exp(-f.rates()[0].sum()),places=9)

    def test_vertical_and_batch(self):
        for p in (self.p,replace(self.p,setting=.53,local=.7,reset=1.)):
            specs = services(p,781)
            for h in (1.e-3,2.,100.):
                s = Band(h,Window(.04,769)).s
                out = verticals(specs,h,s)
                for k,f in specs.items():
                    x,r,a = vertical(f,h,s)
                    np.testing.assert_allclose(x,out[k][0],atol=1e-13,rtol=1e-12)
                    self.assertEqual((r,a),out[k][1:])
                    direct = f.transforms(np.array([-log(h)]))[:,0,0].sum()
                    self.assertAlmostEqual(x[0],exp(-direct),places=11)

    def test_bounds_simple_laws(self):
        b = Band(2.,Window(.01,12288))
        x = np.array([.5,.85,1.,1.9,2.])
        laws = [1/(1+b.s/b.h),.8+.2/(1+b.s/b.h)**2,np.exp(-b.s*.73/b.h)]
        a,c,_,_ = b.evaluate(x,[(v,0.,0.) for v in laws])
        truth = np.array([np.exp(-x),.2*np.exp(-x)*(1+x),x<=.73])
        self.assertTrue(np.all((a<=truth)&(truth<=c)))
        self.assertLess(np.max(c-a),.03)

    def test_independent_calendar(self):
        p = self.p
        w = Window(.03,4096)
        x = clocks(p,[35,110],depth=720,window=w,lowest=-4,highest=8,joint=verticals)
        for m in (35,110):
            a = x["matched",m]
            y = calendar({"p":p},m,len(a["lower"])-1,window=w)["p"]
            self.assertTrue(np.all((y.lower<=a["upper"])&(a["lower"]<=y.upper)))
            self.assertTrue((x["collision",m]["lower"]<=a["upper"]).all())

    def test_invalid(self):
        self.assertRaises(ValueError,background,self.p,0)
        self.assertRaises(ValueError,clearance_survival,self.p,-.1)
        self.assertRaises(ValueError,Forecast,background(self.p),background(self.p,8))
        f = services(self.p)["collision"]
        self.assertRaises(ValueError,f.transforms,np.array([np.nan]))
        self.assertRaises(ValueError,clocks,self.p,[3])
        self.assertRaises(ValueError,vertical,f,1.,np.array([2.+0j]))


if __name__=="__main__":
    unittest.main()
