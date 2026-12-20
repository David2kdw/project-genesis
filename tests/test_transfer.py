import unittest

import numpy as np

from experiments.transfer import design,witness,summary,gates,mechanism
from experiments.transfer_sample import form,branches
from experiments.transfer_score import contrast


class Transfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cfg,cells = design()
        cls.cfg = dict(cfg,seed=98319,checks=[1,7,30])
        cls.cell = cells[4]
        cls.m = mechanism(cfg["laws"],cls.cell.scenario)

    def test_bracket(self):
        K = 4096
        z = np.array([[3,3,0,250,550,553],[3,3,1,231,103,1]],np.int32)
        self.assertTrue(witness(z,K,1))
        z[1,5] -= 1
        self.assertFalse(witness(z,K,1))
        z[1,5] += 2
        z[0,4] = 554
        self.assertFalse(witness(z,K,1))
        z[0,4] = 553
        self.assertTrue(witness(z,K,1))
        self.assertFalse(witness(z,K,4))
        z[1,1] = -1
        self.assertFalse(witness(z,K,1))
        z[1,:2] = 4
        self.assertFalse(witness(z,K,1))

    def test_empty(self):
        z = np.empty((0,6),np.int64)
        self.assertFalse(witness(z,4096,6))
        self.assertEqual(summary(z,4096)["active"],0)
        a,r = branches(self.cfg,self.cell,37,z)
        self.assertEqual(len(set(r)),2)
        self.assertFalse(a[...,1:].any())

    def test_old_labels(self):
        z = np.array([[1,1,2,228,205,100],[1,1,2,238,9,0]])
        arms = self.cfg["arms"]
        u,x,w,V,r = gates(self.m,z,arms)
        self.assertNotEqual(r[arms.index("own")],r[0])
        self.assertEqual(r[arms.index("route")],r[0])
        self.assertEqual(r[arms.index("compatible")],r[0])
        self.assertEqual(r[arms.index("reading")],r[0])
        self.assertEqual(w[1],9)
        self.assertEqual(x[1],0)
        x0,y0 = x/4096,w/4096
        self.assertGreater(u.loads(x0,y0,V[0][0]).sum(),u.loads(x0,y0,V[1][0]).sum())
        z[1,:2] = 2
        r = gates(self.m,z,arms)[-1]
        self.assertEqual(r[arms.index("compatible")],r[arms.index("own")])
        self.assertEqual(r[arms.index("reading")],r[arms.index("own")])

    def test_replay(self):
        z,p = form(self.cfg,self.cell,4)
        a,r = branches(self.cfg,self.cell,4,z)
        b,_ = branches(self.cfg,self.cell,4,z.astype(np.int32))
        np.testing.assert_array_equal(a,b)
        np.testing.assert_array_equal(a,a[:,r])
        self.assertTrue((p[:,0]==self.cfg["dates"]).all())
        self.assertEqual(p[-1,1],z[:,4].sum())
        self.assertEqual(a[0,0,0,2],z[:,5].sum())

    def test_pairs(self):
        a = np.array([[90,55],[80,0],[0,90],[90,0]])
        x = np.array([[1,1],[2,0],[0,1],[1,0]])
        r = np.array([[0,1],[0,1],[0,1],[0,1]])
        mask = np.ones(4,bool)
        v = contrast({},mask,100,a>=15,a,x,r,1)
        self.assertEqual(v["positive"],2)
        self.assertEqual(v["negative"],1)
        self.assertEqual(v["difference"],.25)
        self.assertAlmostEqual(v["mcse"],np.std([0,1,-1,1],ddof=1)/2)
        v = contrast({},np.array([True,False,False,False]),100,a>=15,a,x,r,1)
        self.assertIsNone(v["mcse"])
