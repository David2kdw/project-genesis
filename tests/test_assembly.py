import json
from dataclasses import replace
from itertools import product
import unittest

import numpy as np

from genesis.assembly import Scheme
from genesis.assembly_trace import history


class AssemblyTest(unittest.TestCase):
    def test_pgf(self):
        for d,h,k in product([2,4,8],[0.,.6,.9,1.],[0.,.04,.1]):
            rule = Scheme(d=d,local=h,penalty=k)
            death = 1-rule.survival()
            y = h*death[1]+(1-h)*death[0]
            expect = rule.tickets(True)[:2] @ np.array([1.,y,y*death[0]])
            np.testing.assert_allclose(death,expect,atol=1.e-14)
            rho = np.linalg.eigvals(rule.growth()).real.max()
            self.assertEqual(h>rule.threshold(),rho>1.)
            if rho>1:
                root,a,v = rule.perron()
                np.testing.assert_allclose(a@rule.growth(),a*root)
                np.testing.assert_allclose(rule.growth()@v,v*root)
                self.assertAlmostEqual(a@v,1.)
                self.assertGreater(rule.summary()["establish"],0.)
            else:
                self.assertEqual(rule.summary()["establish"],0.)

    def test_arrivals(self):
        for p in (Scheme(),Scheme(simultaneous=0.,loss=.2,keep=0.),
                  Scheme(d=4,local=.97,reader_law=(0.,0.,0.,1.)),
                  Scheme(writer=0.,linked=1.)):
            np.testing.assert_allclose(p.arrival_means(1200).sum(axis=0),p.means(),atol=1.e-13)
            self.assertAlmostEqual(p.trials(4096)[2],p.means()[0,0]*(1-p.success)/p.success/4096)
        base = Scheme()
        stranger = replace(base,reader_law=(.95,.05))
        self.assertEqual(base.summary()["establish"],stranger.summary()["establish"])
        self.assertLess(base.summary()["one_offset"],stranger.summary()["one_offset"])
        self.assertGreater(stranger.gain,base.gain)
        self.assertLess(replace(base,keep=0.).summary()["establish"],base.summary()["establish"])
        self.assertRaises(ValueError,replace,base,reader_law=(.1,.8))
        self.assertRaises(ValueError,replace(base,writer=2.).trials,1)

    def test_contact_variance(self):
        d = 3
        m = Scheme(d=d,local=.98)
        w = [.3,.25,.78]
        q = m.base
        x = m.contact_summary(w)
        means,second = [],[]
        for labels in product(range(d),repeat=3):
            a = v = 0.
            for i,j in product(range(3),repeat=2):
                if i==j:
                    continue
                rate = m.contact_constant()*w[i]*w[j]
                match = m.high[1 if labels[i]==labels[j] else 2]
                a += rate*m.reset*(match-q)
                v += rate*m.reset*(match*(1-q)+q*(1-match))
            means.append(a)
            second.append(a*a+v)
        self.assertAlmostEqual(np.mean(means),x["net"])
        self.assertAlmostEqual(np.mean(second),x["variance"])
        self.assertAlmostEqual(x["mean"],m.contact_constant()*(sum(w)**2-sum(y*y for y in w)))

    def test_direct_records(self):
        for service in ("matching","collision"):
            rule = Scheme(writer=.4,reader=.4,loss=.1)
            z = history(rule,128,27,100,placement_rule=service,detail=True,events=True,site=5)
            json.dumps(z,allow_nan=False)
            before = None
            events = []
            for q in z["census"]:
                self.assertEqual(q["active"],q["bare"]+q["writer"]+q["reader"]+q["complete"])
                self.assertEqual(q["active"]+q["work"],q["attempts"])
                self.assertLessEqual(q["placed"],q["viable"])
                if service=="matching":
                    self.assertEqual(q["placed"],min(128,q["viable"]))
                a = {name:np.array(u) for name,u in q["detail"].items()}
                r,src = a["reader"],a["successor_source"]
                tag,k = a["origin"],a["mark_origin"]
                both = (a["writer"]>=0)&(r>=0)
                np.testing.assert_array_equal(both,tag>0)
                high = (r>=0)&((a["input"]-a["mark"]+r)%rule.d==0)
                np.testing.assert_array_equal(high,a["high"])
                np.testing.assert_array_equal(a["public"],both&(k>0)&(k!=tag))
                if before is not None:
                    np.testing.assert_array_equal(before["writer"],a["mark_offset"])
                    np.testing.assert_array_equal(before["origin"],k)
                    np.testing.assert_array_equal(before["successor_source"]>=0,a["active"])
                    here = a["mark_offset"]>=0
                    np.testing.assert_array_equal(a["mark"][here],
                        (before["input"][here]+before["writer"][here])%rule.d)
                for i in np.flatnonzero(a["public"]):
                    events.append((tag[i],k[i],a["work"][i]-a["blank_work"][i]))
                self.assertEqual(q["total_cross"],len(events))
                self.assertEqual(q["positive"]-q["negative"],sum(ev[2] for ev in events))
                for i in np.flatnonzero(a["reserved"]):
                    self.assertEqual(src[i],i)
                before = a
            self.assertGreater(len(events),0)
            self.assertEqual(events,[(r["receiver"],r["sender"],r["work"]-r["blank_work"])
                                     for r in z["public_reads"]])

    def test_no_creation(self):
        z = history(Scheme(writer=0.,reader=0.),100,6,800)
        self.assertEqual(z["stop"],"empty")
        self.assertFalse(z["origins"])
        self.assertTrue(all(not x["work"] for x in z["census"]))
        y = history(Scheme(),2,2,6,initial=[[0,0],[0,1]],target=2)
        self.assertEqual(y["stop"],"target")
        self.assertEqual(y["census"][0]["origins"],2)
        self.assertEqual(y["census"][0]["aligned"],1)
