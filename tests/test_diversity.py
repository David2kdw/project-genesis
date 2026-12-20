import unittest
import numpy as np

from genesis.diversity import ARMS,correct,minimum,equilibria
from genesis.provision import Users
from experiments.diversity import simulate,library,FIELDS
from experiments.diversity_proof import margins
from experiments.diversity_sample import design,sample
from experiments.provision import simulate as fixed


class Diversity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = design()
        cls.p = cls.cfg["rule"]

    def test_minimum(self):
        self.assertEqual(minimum(self.p),13)
        self.assertFalse(equilibria(12,self.p))
        self.assertEqual(len(equilibria(13,self.p)),2)
        self.assertGreater(len(list(margins())),7)

    def test_bad_support(self):
        with self.assertRaises(ValueError):
            correct([1,0],[0,1],"uneven")
        with self.assertRaises(ValueError):
            simulate(np.random.default_rng(53),self.p,32,[[[1,1],[1,0]]],"open",0,[0,3])

    def test_native_corrections(self):
        rng = np.random.default_rng(555681)
        out = np.empty(4)
        negative,clipped = False,False
        for _ in range(75):
            k = 10
            w = rng.integers(1,36,k)*(rng.random(k)<.4)
            x = rng.integers(0,36,k)*(w>0)*(rng.random(k)<.7)
            if not x.any():
                continue
            for i,arm in enumerate(ARMS):
                m = correct(x,w,arm)
                err = library().diversity_filter(i,k,np.count_nonzero(w),x.sum()*w.sum(),x@w,out)
                self.assertEqual(err,0)
                np.testing.assert_allclose(out[:2],[m.same,m.other],atol=1.e-14)
                self.assertAlmostEqual(m.c-.1,m.richness+m.uneven)
                negative |= bool(out[3])
                clipped |= bool(out[2])
                if arm in ("both","uniform"):
                    self.assertAlmostEqual(m.visibility,.9)
                if arm=="uneven":
                    self.assertAlmostEqual(m.visibility,1.-1./np.count_nonzero(w))
        self.assertTrue(negative and clipped)

    def test_kernel_identity(self):
        users = Users(self.p,((0,0),)*4)
        x = np.array([7,25,0,14])
        w = np.array([15,31,4,11])
        t = np.arange(1,55)
        for arm in ("across","open","uniform","both","uneven","richness"):
            rng = np.random.default_rng(981)
            raw,hit,z = simulate(rng,self.p,99,[[x,w]],arm,0,t)
            v = dict(zip(FIELDS,raw[0].T))
            if arm in ("across","open","uniform"):
                gate = np.full((4,4),.75) if arm=="uniform" else users.policy(arm)
                r,ids = fixed(np.random.default_rng(981),users,99,1,t,x,w,gate)
                np.testing.assert_array_equal(v["active"],r["active"][0])
                np.testing.assert_array_equal(z[0,0],ids[0,-1])
                np.testing.assert_array_equal(z[0,1],ids[0,-2])
                np.testing.assert_array_equal(v["visible"],r["sum_visible"][0])
            a = np.r_[x.sum(),v["active"]]
            np.testing.assert_array_equal(v["area"],np.cumsum(a[1:]))
            self.assertEqual(hit[0,0],0)
            if arm=="both":
                np.testing.assert_allclose(v["expected"],.75*np.cumsum(a[:-1]*np.r_[w.sum(),a[:-2]])/99)

    def test_empty_remainder(self):
        x = np.array([1,0,0])
        rng = np.random.default_rng(514)
        for arm in ARMS:
            raw,hit,z = simulate(rng,self.p,90,[[x*0,x]],arm,50,[50,51,54])
            np.testing.assert_array_equal(hit,50)
            self.assertFalse(z.any())
            self.assertFalse(raw[...,1:].any())

    def test_branch(self):
        cfg = dict(self.cfg,seed=763,block=2,times=[0,60,61,67,75])
        v,x,w,y,z = sample((cfg,1520,32))
        np.testing.assert_array_equal(v[:,-1,1],x[:,0].sum(-1))
        np.testing.assert_array_equal(w[:,:,-1,1],z[:,:,0].sum(-1))
        for row in z[:,ARMS.index("redistribute"),0]:
            a = row[row>0]
            if len(a):
                self.assertLessEqual(np.ptp(a),1)
        self.assertTrue(((y>=-1)&(y<=75)).all())
