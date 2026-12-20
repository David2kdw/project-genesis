from collections import Counter
import unittest

import numpy as np

from genesis.provision import Users
from genesis.regular import adjacency,factor,groups,contribution,reduce,effective,noise,KAPPA,GRAPHS
from experiments.provision_reference import exhaust
from experiments.diversity_sample import design
from experiments.regular import simulate,FIELDS


class Regular(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = design()["rule"]

    def test_graphs(self):
        for g,mult in [("triples",{-3:11,0:24,33:1}),("squares",{-3:8,-1:18,1:9,33:1})]:
            v = adjacency(g)
            np.testing.assert_array_equal(v.sum(1),33)
            np.testing.assert_array_equal(v.diagonal(),0)
            np.testing.assert_array_equal(v,v.T)
            self.assertTrue((v@v>0).all())
            self.assertEqual(Counter(np.linalg.eigvalsh(v).round()),mult)
            self.assertAlmostEqual(groups(g)@v@groups(g)/36**2,factor(g))

    def test_decomposition(self):
        r = np.random.default_rng(164)
        p,q = r.dirichlet(np.ones(36),size=(2,84))
        for g in GRAPHS:
            e = KAPPA+sum(contribution(g,p,q))
            np.testing.assert_allclose(e,((p@adjacency(g))*q).sum(1),atol=2.e-15)
            for i in range(3):
                f = KAPPA+sum(contribution(g,q[i],p[i]))
                self.assertAlmostEqual(e[i],f)

    def test_recursion(self):
        m = Users(self.p,((0,0),)*36)
        for g in GRAPHS:
            k = groups(g)
            n,s,w = .35,.034,-.008
            x = n*(1+k*s)/36
            y = n*(1+k*w)/36
            a = m.path(x,y,adjacency(g),320)
            for t,n,u,z,l,e,G in reduce(self.p,g,320,s,w):
                self.assertAlmostEqual(a[t+1].sum(),n)
                self.assertAlmostEqual((a[t+1]@k)/n,z)
                self.assertAlmostEqual(a[t]@adjacency(g)@a[t+1]/(u*n),e)

    def test_innovation(self):
        x = list(effective(self.p,3))
        d,u = noise(self.p,.35,.35,1)
        self.assertAlmostEqual(d,x[1].variance)
        self.assertAlmostEqual(x[1].amplitude,1.)
        self.assertGreater(x[3].amplitude,x[2].amplitude)
        self.assertGreater(u,0)

    def test_exhaust(self):
        selected = np.array([0,1,2,4])
        m = Users(self.p,((0,0),)*len(selected))
        x,y = np.array([1,1,1,1]),np.array([1,2,0,1])
        v = np.zeros((2,36),int)
        v[:,selected] = x,y
        for graph in GRAPHS:
            p = adjacency(graph)[np.ix_(selected,selected)]
            exact = exhaust(m,5,x,y,p,False)
            n = 65536
            raw,ids,_ = simulate(np.random.default_rng(6352),self.p,5,graph,v,n,[1])
            q = Counter(map(tuple,np.column_stack([raw[:,0,FIELDS.index("viable")],
                                                   ids[:,0,0][:,selected]])))
            self.assertFalse(set(q)-set(exact))
            tv = sum(abs(prob-q[k]/n) for k,prob in exact.items())/2
            self.assertLess(tv,.028)

    def test_invalid_empty(self):
        for v in (np.zeros((2,36),int),np.eye(2,36,dtype=int)):
            d,z,y = simulate(np.random.default_rng(9183),self.p,11,"squares",v,8,[1,50,500])
            np.testing.assert_array_equal(d[...,0],np.tile([1,50,500],(8,1)))
            if not v.any():
                np.testing.assert_array_equal(z,0)
                np.testing.assert_array_equal(y,0)
            with self.assertRaises(ValueError):
                simulate(np.random.default_rng(7),self.p,11,"squares",v,8,[10,10])
