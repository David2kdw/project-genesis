import unittest

import numpy as np

from experiments.regular import ARMS,simulate,reassign
from experiments.regular_plan import Cell
from experiments.relabel import design


class Reassign(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(7573)

    def test_rules(self):
        x = self.rng.integers(0,4,(2500,36))
        x[:10,:] = 0
        x[10,:] = 2**21
        for a in ARMS:
            y = reassign(self.rng,a,x)
            p,q = (v.reshape(-1,9,2,2) for v in (x,y))
            self.assertTrue(np.all(y>=0))
            np.testing.assert_array_equal(x.sum(1),y.sum(1))
            u,v = p.sum(-1),q.sum(-1)
            if a=="natural":
                np.testing.assert_array_equal(x,y)
            if a in ("natural","floor","members"):
                np.testing.assert_array_equal(u,v)
            else:
                g,b = u.sum(-1),v.sum(-1)
                np.testing.assert_array_equal(g>0,b>0)
                self.assertTrue((np.where(g>0,b,b.max(1)[:,None]).min(1)>=b.max(1)-1).all())
            if a in ("blocks","natural"):
                self.assertFalse(((x==0)&(y>0)).any())
            if a=="floor":
                self.assertLessEqual(abs(y-x).max(),1)
                self.assertFalse(((u>=2)&(q.min(-1)==0)).any())
            if a in ("members","balanced","flat"):
                self.assertLessEqual(abs(q[...,0]-q[...,1]).max(),1)
            if a=="flat":
                self.assertLessEqual(abs(v[...,0]-v[...,1]).max(),1)
            else:
                self.assertFalse(((u==0)&(v>0)).any())

    def test_conditional_ratios(self):
        case = np.array([5,9,1,8,0,0,2,0,3,0,6,0]+[0]*24)
        x = np.tile(case,(32768,1))
        y = reassign(self.rng,"blocks",x)
        v = case[:12].reshape(3,4)
        expected = (v/v.sum(1,keepdims=True)*case.sum()/3).ravel()
        np.testing.assert_allclose(y[:,:12].mean(0),expected,atol=.012)

    def test_synchronous_single_update(self):
        v = design()
        K = 2880
        x = Cell("squares",K,"zero",1).initial()
        for i in range(32):
            for a in ARMS:
                raw,y,_,m = simulate(np.random.default_rng(8834+i),v["rule"],K,"squares",
                                     x,1,[1],arm=a,audit=True)
                if a=="natural":
                    counts,base = raw,y[0,0,0]
                np.testing.assert_array_equal(counts,raw)
                np.testing.assert_array_equal(y[0,0,1],x[0])
                self.assertEqual(m[0,0,0],abs(y[0,0,0]-base).sum()//2)
                self.assertEqual(m[0,0,1],base.sum())

    def test_empty_timelines(self):
        for a in ARMS:
            raw,y,events,m = simulate(self.rng,design()["rule"],50,"squares",np.zeros((2,36),int),
                                      12,[1,2,10,50],arm=a,audit=True)
            for d in (raw[...,1:],y,events,m):
                np.testing.assert_array_equal(d,0)
        with self.assertRaises(ValueError):
            reassign(self.rng,"floor",np.array([[0,0,0]]))
