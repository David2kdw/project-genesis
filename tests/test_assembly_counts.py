import unittest
from dataclasses import replace

import numpy as np

from experiments.assembly import as_dict, simulate
from genesis.assembly import Scheme


class LabelCountsTest(unittest.TestCase):
    def test_pure_loss(self):
        rule = Scheme(writer=0.,reader=0.)
        z = as_dict(simulate(np.random.default_rng(475),rule,256,2048,20,times=[1,10,20]))
        for j,t in enumerate((1,10,20)):
            p = rule.success**t
            y = z["active"][:,j]
            self.assertLess(abs(y.mean()-256*p),4*np.sqrt(256*p*(1-p)/len(y)))
            np.testing.assert_array_equal(y,z["bare"][:,j])
        self.assertEqual(z["origins"].max(),0.)

    def test_one_use_erasure(self):
        k = 256
        base = Scheme(local=1.,reader_law=(1.,0.),reader=16.)
        first = [0,-1,0,k]
        for keep in (0.,1.):
            rule = replace(base,keep=keep)
            a = as_dict(simulate(np.random.default_rng(83),rule,k,1024,1,initial=[first])[:,-1])
            n = a["complete"]
            np.testing.assert_array_equal(n,a["active"])
            np.testing.assert_array_equal(n,a["n_writer"])
            np.testing.assert_array_equal(keep*n,a["valid_j"])
            np.testing.assert_array_equal(keep*n,a["other_valid"])
            self.assertEqual(a["cross"].sum(),0.)
            self.assertLess(abs(n.mean()-k*rule.g),.7)
            m = rule.tickets(True)[int(keep)]@np.arange(3)
            self.assertAlmostEqual(a["viable"].mean()/n.mean(),m,delta=.005)

    def test_public_label_and_reward(self):
        for d in (2,3):
            rule = Scheme(d=d,local=0.,reader=0.,writer=0.)
            for tag in (0,1):
                z = simulate(np.random.default_rng(602+d+tag),rule,256,3072,1,
                             initial=[[0,0,1,128],[tag,tag,1,128]])
                a = as_dict(z[:,-1])
                n = a["complete"].sum()
                seen = a["cross"].sum()
                self.assertAlmostEqual(seen/n,.5,delta=.004)
                self.assertEqual(a["valid_j"].sum(),n)
                self.assertEqual(a["same_origin"].sum(),n-seen)
                self.assertEqual(a["compatible"].sum(),seen*(1-tag))
                self.assertEqual(a["other_valid"].sum(),0.)
                gain = (a["positive"]-a["negative"]).sum()/seen
                self.assertAlmostEqual(gain,rule.reset*(rule.high[1+tag]-rule.base),delta=.005)
                self.assertEqual(a["one_offset"].mean(),1.-tag)

    def test_origin_moments(self):
        z = as_dict(simulate(np.random.default_rng(68),Scheme(),128,1,0,
                    initial=[[0,1,0,6],[0,0,0,3],[1,1,0,4],[0,0,0,7],[-1,0,0,8]]))
        self.assertEqual(z["origins"][0,0],4)
        self.assertEqual(z["compatible_mass"][0,0],(3+7+6)*(3+7)+4*(6+4)-(3**2+4**2+7**2))
        for x,power in [("square",2),("fourth",4)]:
            good = sum(n**power for n in (3,4,7))
            self.assertEqual(z["common_"+x][0,0],good)
            self.assertEqual(z["all_"+x][0,0],good+6**power)

    def test_stopping(self):
        rng = np.random.default_rng(65)
        for service in ("matching","collision"):
            z = simulate(rng,Scheme(writer=.28,reader=.36,loss=.01),512,512,170,
                         thresholds=[2,8,24],times=[5,30,60],placement=service)
            a = as_dict(z)
            t,n = a["time"],a["complete"]
            for j,q in enumerate([2,8,24]):
                ok = t[:,j]>=0
                self.assertTrue(np.all(t[ok,j]<=t[ok,-1]))
                self.assertTrue(np.all(n[ok,j]>=q))
                self.assertTrue(np.all(n[~ok,-1]<q))
            self.assertTrue(np.array_equal(t[:,2]>=0,n[:,-1]>=24))
            for j,s in enumerate([5,30,60]):
                self.assertTrue(np.all(t[:,j+3]==np.where(t[:,-1]>=s,s,-1)))
            self.assertTrue(np.array_equal(a["origins"],
                sum(a["n_"+key] for key in ("reader","writer","simultaneous"))))
            self.assertTrue(np.array_equal(n,
                sum(a["mass_"+key] for key in ("reader","writer","simultaneous"))))
            self.assertTrue(np.all(a["occupied"]<=np.minimum(512,a["viable"])))
            self.assertTrue(np.all(a["largest"]**2<=a["complete"]**2))
            for key,power in (("square",2),("fourth",4)):
                self.assertTrue(np.all(a["common_"+key]<=a["all_"+key]))
                self.assertTrue(np.all(a["all_"+key]<=n**power))
                self.assertTrue(np.all(a["all_"+key]>=a["largest"]**power))
            self.assertTrue(np.all(a["cross"]>=a["compatible"]))
            self.assertTrue(np.all(a["matched_j"]<=a["valid_j"]))

    def test_fixed_visit_after_hit(self):
        initial = [[0,0,1,240]]
        for wait in (False,True):
            z = as_dict(simulate(np.random.default_rng(350),Scheme(),256,16,32,
                          initial=initial,times=[3],thresholds=[10],wait_for_times=wait))
            np.testing.assert_array_equal(z["time"][:,0],0)
            np.testing.assert_array_equal(z["time"][:,1],3 if wait else -1)
            np.testing.assert_array_equal(z["time"][:,2],3 if wait else 0)

    def test_invalid(self):
        args = (np.random.default_rng(5),Scheme(),128,4,3)
        for kw in (dict(times=[1,0]),dict(times=[5]),dict(initial=[[0,0,0,129]]),
                   dict(initial=[[-1,-1,2,1]]),dict(initial=[[0,1,3,1]]),
                   dict(initial=[[2,1,2,1]]),dict(thresholds=[0]),dict(placement="unknown")):
            self.assertRaises(ValueError,simulate,*args,**kw)
