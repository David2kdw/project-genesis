import unittest
from collections import Counter
from dataclasses import replace
from math import exp
import numpy as np

from genesis.traffic import Blind
from genesis.provision import Users,potential
from genesis.conventions import Convention
from experiments.provision import simulate
from experiments.provision_plan import design
from experiments.provision_reference import exhaust
from experiments.provision_proof import num,cover,SCALE,witnesses


def example():
    p = Convention(8,.96,.15,.97,.99,0.,0.)
    return Users(p,((0,0),(0,0),(1,0),(1,1),(-1,0),(0,-1),(-1,-1)),.96,Blind(.6))


class Provision(unittest.TestCase):
    def test_invalid(self):
        u = example()
        for roles in ((),((8,1),),((-2,3),)):
            with self.assertRaises(ValueError):
                replace(u,roles=roles)
        with self.assertRaises(ValueError):
            u.policy("group")
        with self.assertRaises(ValueError):
            potential([[0.,1.],[.2,0.]],[.5,.5],[.5,.5])
        for old in ([-1]*7,[40]*7,[2]*4):
            with self.assertRaises(ValueError):
                simulate(np.random.default_rng(1),u,120,3,[1,3],[1]*7,old,u.policy("open"))

    def test_filters(self):
        u = example()
        self.assertEqual(u.policy("own")[0,1],0.)
        self.assertEqual(u.policy("own")[0,5],1.)
        self.assertEqual(u.policy("across")[0,0],0.)
        self.assertEqual(u.policy("compatible")[0,2],0.)
        self.assertEqual(u.policy("compatible")[0,5],1.)
        self.assertEqual(u.policy("masked")[2,1],0.)
        self.assertEqual(u.policy("group",[0,0,1,1,1,1,1])[1,0],1.)
        x = np.array([.3,.1,.04,.01,.18,.06,.04])
        w = np.array([.23,.08,.22,.11,.12,.01,.01])
        for key in ("open","own","across","compatible","masked","blank"):
            v = u.policy(key)
            z,y = [u.loads(x,w,v,h) for h in (True,False)]
            self.assertAlmostEqual(z.sum(),y.sum())
            self.assertAlmostEqual(z[5]/x[5],u.rule.success)
            self.assertAlmostEqual(z[6]/x[6],u.plain)
            np.testing.assert_allclose(z[:3]/x[:3],z[0]/x[0])
            self.assertEqual(z[4],y[4])
        self.assertAlmostEqual(u.effective(u.policy("open"))[0,2],-1/7)

    def test_integer_proof(self):
        r = list(witnesses())
        self.assertEqual(len(r),28)
        self.assertTrue(all(a["lower"]>0 and a["upper"]-a["lower"]<=1 for a in r))
        for t in ("0","1/250","1/3","1/2","1","7/4","2"):
            z = num(t)
            y = cover(z)
            self.assertAlmostEqual(y.lo/SCALE,1-exp(-z.lo/SCALE))
            self.assertLess(y.hi-y.lo,10**5)

    def test_lyapunov(self):
        r = np.random.default_rng(444)
        rule = example().rule
        for k in (2,3,9):
            m = Users(rule,((0,0),)*k)
            for _ in range(5):
                v = r.random((k,k))
                V = (v+v.T)/2
                p = r.dirichlet(np.ones(k))
                x,w = p*r.uniform(.1,1.),p*r.uniform(.1,1.)
                q = m.path(x,w,V,90)
                a = m.path(x,w,V,90,True)
                self.assertTrue(np.all(q.sum(1)>=a.sum(1)-1.e-13))
                s = q/q.sum(1)[:,None]
                e,Q,G = np.array([potential(V,u,t) for u,t in zip(s[1:],s)]).T
                self.assertGreaterEqual(np.diff(G).min(),-1.e-13)
                self.assertGreaterEqual(e.min(),e[0]-1.e-13)

    def test_exhaust(self):
        u = example()
        # Mixed origins including a missing reader and a distinct blank reliability.
        x = [2,1,0,0,0,1,0]
        w = [2,0,2,0,0,1,0]
        v = u.policy("own")
        v[1,2] = .42
        n = 100000
        mass = []
        for j,h in enumerate((False,True)):
            law = exhaust(u,5,x,w,v,h)
            self.assertAlmostEqual(sum(law.values()),1.)
            p = np.zeros((9,6))
            for y,value in law.items():
                p[y[0],sum(y[1:])] += value
            mass.append(p)
            a,z = simulate(np.random.default_rng(17+j),u,5,n,[1],x,w,v,shuffle=h)
            tab = Counter(zip(a["viable"][:,0],*z[:,0].T))
            self.assertFalse(set(tab)-law.keys())
            tv = sum(abs(tab.get(k,0)/n-p) for k,p in law.items())/2
            self.assertLess(tv,.025)
            if j==0:
                first = (z[:,0,0].mean(),law)
            else:
                self.assertGreater(abs(first[0]-z[:,0,0].mean()),.05)
        np.testing.assert_allclose(*mass,atol=1.e-14)

    def test_zero_and_time(self):
        u = example()
        a,z = simulate(np.random.default_rng(12),u,60,3,[1,2,6,99],[0]*u.k,[3]*u.k,
                       u.policy("open"),shuffle=True)
        np.testing.assert_array_equal(a["previous"][0],[21,0,0,0])
        self.assertFalse(z.any())
        self.assertFalse(a["sum_work"].any())
        x,w = [1,2,3,4,5,6,7],[7,6,5,4,3,2,1]
        a,z = simulate(np.random.default_rng(1),u,48,128,range(1,21),x,w,
                       u.policy("across"),shuffle=True)
        np.testing.assert_array_equal(a["current"][:,1:],a["active"][:,:-1])
        np.testing.assert_array_equal(a["previous"][:,1:],a["current"][:,:-1])
        np.testing.assert_array_equal(a["sum_visits"],(a["viable"]+a["retries"]).cumsum(axis=1))
        np.testing.assert_array_equal(a["sum_visible"],(a["matched"]+a["incompatible"]).cumsum(axis=1))
        np.testing.assert_array_equal(z[:,:,:4].sum(-1),a["complete"])

    def test_planned(self):
        cfg,cells = design()
        self.assertEqual(sum(c.n for c in cells),110592)
        for c in cells:
            self.assertEqual(len(c.initial),c.users.k)
            self.assertEqual(c.n%cfg["block"],0)
            if c.K<10000:
                x = np.array(c.initial)/c.K
                for h in (False,True):
                    u = c.users
                    V = c.matrix
                    y = u.step(x,x,V,h)
                    np.testing.assert_allclose(y.sum(),u.step(x,x,V,False).sum())
