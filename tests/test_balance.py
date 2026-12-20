from collections import defaultdict
import unittest

import numpy as np

from genesis.provision import Users
from experiments.balance import margins,State
from experiments.balance_sample import inputs
from experiments.across import step,follow,with_equal_shares
from experiments.diversity_sample import design
from experiments.provision_reference import exhaust


class Balance(unittest.TestCase):
    def test_integer(self):
        self.assertTrue(all(r["lower"]>0 for r in margins()))

    def test_swapped(self):
        p = design()["rule"]
        users = Users(p,((0,0),)*3)
        x,y = [2,1,1],[3,1,0]
        def pairs(a,b):
            d = exhaust(users,5,a,b,users.policy("across"),False)
            z = defaultdict(float)
            for (tickets,*label),v in d.items():
                z[tickets,sum(label)] += v
            return z
        a,b = pairs(x,y),pairs(y,x)
        self.assertEqual(set(a),set(b))
        self.assertAlmostEqual(sum(a.values()),1.)
        for key in a:
            self.assertAlmostEqual(a[key],b[key])

    def test_preserve(self):
        z = State("dummy",4,np.array([[7,6,3,1,3,11],[7,12,8,1,2,1]]))
        cfg = dict(seed=567,n=72,base=31)
        a,b,c,d,e = inputs(cfg,z)
        for x in (a,b,c,d,e):
            np.testing.assert_array_equal(x.sum(-1),31)
        for x in (b[:,1],c[:,0],d[:,0],d[:,1],e[:,0]):
            self.assertTrue((np.ptp(x,axis=1)==1).all())
        np.testing.assert_array_equal(b[:,::-1],e)

    def test_full_path(self):
        rng = np.random.default_rng(13738)
        old = rng.dirichlet([.16]*24,6)/6
        now = rng.dirichlet([.52]*24,6)/6
        v = np.stack([now,old],1)
        p = design()["rule"]
        users = Users(p,((0,0),)*24)
        for arm in ("current","previous","both","unaltered"):
            w = with_equal_shares(v,arm)
            a = step(w[:,0],w[:,1])
            for (x,y),z in zip(w,a):
                np.testing.assert_allclose(z,users.step(x,y,users.policy("across")))
            z,h,t,m = follow(w,[0,1,15,1024])
            if arm in ("current","both"):
                self.assertTrue((h==4).all())
                self.assertTrue((t<=1).all())
                self.assertTrue((z[:,-1,0]>.35).all())
            if arm!="unaltered":
                np.testing.assert_allclose(z[:,0,1],23/24)
