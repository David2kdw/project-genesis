import json
import unittest

import numpy as np

from experiments.convention_counts import histories, transition
from genesis.conventions import Convention
from genesis.marks import MarkHistory, SiteRule, record


class ExplicitTest(unittest.TestCase):
    def test_all_payments(self):
        for mode in ("normal","shift","random","bypass"):
            for placement in ("matching","collision"):
                for d in (2,3,6):
                    model = MarkHistory(SiteRule(Convention(d=d),127,mode=mode,placement=placement),239)
                    for _ in range(12):
                        frame = model.step()
                        a,b = frame.before,frame.after
                        summary = frame.summary()
                        yes = a.w>=0
                        use = b.w>=0
                        known = a.k<d
                        np.testing.assert_array_equal(a.m[known],(a.x[known]+a.k[known])%d)
                        np.testing.assert_array_equal(b.m[yes],(b.x[yes]+a.w[yes])%d)
                        np.testing.assert_array_equal((b.x[yes]+a.r[yes]-frame.working[yes])%d,
                                                      frame.read[yes])
                        np.testing.assert_array_equal(frame.issued,frame.work+yes)
                        self.assertTrue(np.all((frame.issued>=0)&(frame.issued<=2)))
                        self.assertTrue(np.all(frame.delivered<=frame.issued))
                        self.assertEqual(int(frame.sent.sum()+b.reserved.sum()),int(frame.delivered.sum()))
                        self.assertTrue(np.all(a.w[b.parent[use]]>=0))
                        np.testing.assert_array_equal(b.origin[use],a.origin[b.parent[use]])
                        child_counts = np.bincount(b.parent[use],minlength=len(a.w))
                        self.assertTrue(np.all(child_counts<=frame.delivered))
                        self.assertEqual(summary["wasted"],(frame.delivered-child_counts).sum())
                        self.assertEqual(summary["after"],int(use.sum()))
                        self.assertEqual(summary["own"]+summary["other"],summary["valid"])
                        if placement=="matching":
                            self.assertEqual(summary["after"],min(127,summary["delivered"]))
                        if mode=="bypass":
                            self.assertTrue((frame.work==0).all())
                        if model.t==1:
                            json.dumps(frame.detail(),allow_nan=False)
                            self.assertIsNone(summary["public"])

    def test_fork(self):
        a = MarkHistory(SiteRule(Convention(),103),907)
        for _ in range(8):
            a.step()
        b,c = a.fork(),a.fork(mode="shift",local=0.)
        for _ in range(5):
            sa,sb,sc = a.step(),b.step(),c.step()
            self.assertEqual(sa.detail(),sb.detail())
            np.testing.assert_array_equal(sa.after.x,sc.after.x)
        self.assertEqual(a.habitat.mode,"normal")
        with self.assertRaises(ValueError):
            a.fork(d=3)
        with self.assertRaises(ValueError):
            a.fork(capacity=32)

    def test_record_branch(self):
        args = [SiteRule(Convention(local=.57),256),5,140]
        x=record(*args,site=13,fork=120,duration=10,changes={"mode":"shift"})
        a=x["baseline"]
        b=x["intervention"]["continuation"]
        json.dumps(x,allow_nan=False)
        self.assertEqual(a,record(*args,site=13)["baseline"])
        self.assertEqual([r["site"]["input"] for r in a[120:]],
                         [r["site"]["input"] for r in b])
        self.assertEqual(a[120]["distinct"],77)
        self.assertEqual(a[120]["other"],122)
        self.assertEqual(a[120]["compatible_after_filter"],253)
        self.assertEqual(b[0]["compatible_after_filter"],3)
        self.assertEqual(b[10]["mode"],"normal")
        self.assertEqual(b[13]["after"],0)
        with self.assertRaises(ValueError):
            record(*args,site=256)
        with self.assertRaises(ValueError):
            record(*args,fork=122)

    def test_absorption(self):
        for opening in ("balanced","zero","random","aligned"):
            a=MarkHistory(SiteRule(Convention(success=0.),101,37,opening),103)
            old=a.step()
            self.assertEqual(old.summary()["before"],37)
            self.assertEqual(old.summary()["after"],0)
            self.assertEqual((a.sites.k<2).sum(),37)
            self.assertEqual(a.step().summary()["before"],0)
            self.assertEqual((a.sites.k<2).sum(),0)


class CensusKernel(unittest.TestCase):
    cuts = [[1,.9],[.75,.7],[1,.97]]

    def test_deterministic(self):
        r = Convention(reset=0.,success=1.,change=1.,local=1.)
        x = np.arange(24).reshape(2,2,2,3)
        nx = transition(np.random.default_rng(8),r,300,x)
        for w,r in np.ndindex(2,2):
            np.testing.assert_array_equal(nx[:,1-w,1-r,w],x[:,w,r].sum(axis=1))
        self.assertEqual(nx.sum(),x.sum())

    def test_checkpoint(self):
        n,t=32,64
        s,x = histories(np.random.default_rng(901),Convention(),64,n,t,self.cuts,range(1,t+1),
                        stop=False,after=15)
        z = x[:,:t,:12]
        sizes = z.sum(axis=2)
        agrees = (np.maximum(z[:,:,0],z[:,:,10])>=.9*64)&(sizes==64)
        np.testing.assert_array_equal(s[:,2],(agrees.argmax(axis=1)+1)*agrees.any(axis=1))
        has = (s[:,2]>0)&(s[:,2]<=t-15)
        self.assertTrue(np.any(has))
        np.testing.assert_array_equal(x[has,-1,:],x[has,s[has,2]+14,:])
        np.testing.assert_array_equal(s[:,1],sizes[:,-1])
        np.testing.assert_array_equal(s[:,10],agrees[:,-1])

    def test_contract(self):
        rng = np.random.default_rng(4)
        with self.assertRaises(ValueError):
            transition(rng,Convention(d=3),20,np.ones((10,2,2,3),int))
        with self.assertRaises(ArithmeticError):
            transition(rng,Convention(),1,np.ones((10,2,2,3),int))
        with self.assertRaises(ArithmeticError):
            histories(rng,Convention(),3,3,4,self.cuts,[1,2],stop=True)
        with self.assertRaises(ValueError):
            histories(rng,Convention(),3,3,4,[],stop=True)
