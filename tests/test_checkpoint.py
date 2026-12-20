import unittest
from dataclasses import replace
import numpy as np

from experiments import assembly,checkpoint,provision
from genesis.assembly import Scheme


class Checkpoint(unittest.TestCase):
    def test_exact_replay(self):
        m = Scheme(8,.96,.15,.97,.99,0.,.8,.45,.45,linked=4.)
        K=1024
        for seed in range(7):
            rng = lambda: np.random.default_rng(seed)
            T = 38
            sims = assembly.simulate(rng(),m,K,1,T,thresholds=[1],times=list(range(T+1)),
                                     halt=False,freeze=True,extra=True)
            data = assembly.as_dict(sims)
            F = int(data["time"][0,0])
            self.assertTrue(0<F<T)
            recs,track = checkpoint.collect(rng(),m,K,F,T,1,list(range(T)))
            for key in assembly.columns():
                np.testing.assert_array_equal(track[key][0],data[key][0,1:T+1])
            a = recs[0]
            prev,x = a[:,4:].T
            j = a[:,2]>=0
            self.assertEqual(x.sum(),data["active"][0,-1])
            self.assertEqual(x[j].sum(),data["complete"][0,-1])
            self.assertEqual(prev.sum(),data["active"][0,-3])
            self.assertEqual((x[j]>0).sum(),data["origins"][0,-1])
            self.assertTrue(((T-1-a[j,3])<=F).all())
            for q,name in enumerate(("simultaneous","reader","writer")):
                self.assertEqual(x[j&(a[:,2]==q)].sum(),data["mass_"+name][0,-1])
            users,v,w = checkpoint.transfer(m,a)
            self.assertEqual(users.rule.local,0.)
            self.assertEqual(users.rule.success,m.g)
            self.assertEqual(users.plain,m.success)
            self.assertTrue((x==v).all() and (w==prev).all())

    def test_no_beginnings(self):
        m = Scheme(4,.96,.3,.95,.9,.03,.9,.3,.3,linked=0.)
        x,path = checkpoint.collect(np.random.default_rng(4),m,16,0,10,96,[0,1,2,9])
        self.assertFalse(path["complete"].any())
        for a in x:
            self.assertTrue((a[:,:4]==-1).all())
        y,_ = checkpoint.collect(np.random.default_rng(1),m,8,0,1000,1)
        self.assertEqual(y[0].shape,(0,6))
        u,v,w = checkpoint.transfer(m,y[0])
        a,z = provision.simulate(np.random.default_rng(4),u,48,1,[2,25],v,w,u.policy("open"))
        self.assertFalse(z.any())

    def test_many_entrants(self):
        m = Scheme(8,.96,.15,.97,.99,0.,.8,.14,.14,linked=21.)
        rows,_ = checkpoint.collect(np.random.default_rng(1),m,4096,15,27,3,[1,15,26])
        for a in rows:
            j = a[:,2]>=0
            self.assertGreater(j.sum(),10)
            self.assertTrue((a[:,5]<=2*a[:,4]).all())
            self.assertGreater(a[~j,4].sum(),0)
        with self.assertRaises(ArithmeticError):
            checkpoint.collect(np.random.default_rng(1),m,4096,15,27,1,maxrows=2)

    def test_validation(self):
        m = Scheme()
        for rule,f,t in ((m,5,5),(replace(m,loss=.01),2,5),(m,-1,8)):
            with self.assertRaises(ValueError):
                checkpoint.collect(np.random.default_rng(2),rule,64,f,t,1)
