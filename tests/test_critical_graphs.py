"""H4b. Spectral, lumping and microscopic checks."""
from collections import Counter
from dataclasses import replace
import unittest

import numpy as np

from genesis.provision import Users
from genesis.regular_clock import graph,PROPERTIES,stats,contrast
from experiments.critical_graphs import simulate
from experiments.critical_plan import design
from experiments.passage_chain import check,cdf,transform
from experiments.provision_reference import exhaust


class GraphChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cfg,cells = design()
        cls.cases = [next(c for c in cells if c.model.name==g) for g in cfg["graphs"]]

    def test_spectra(self):
        rng = np.random.default_rng(641862)
        for name,(k,d,omega,m) in PROPERTIES.items():
            p = rng.dirichlet(np.ones(k),10)
            a = graph(name)
            np.testing.assert_array_equal(a,a.T)
            np.testing.assert_array_equal(a.sum(0),d)
            np.testing.assert_array_equal(a.diagonal(),0.)
            ev,H = np.linalg.eigh(a)
            self.assertAlmostEqual(ev[-1],d)
            self.assertEqual(sum(ev[:-1]>.1),m)
            if m:
                self.assertAlmostEqual(ev[-2],1.)
                r = H[:,abs(ev-1.)<1.e-8]
                np.testing.assert_allclose(np.sqrt(k)*np.linalg.norm(p@r,axis=1),
                                           contrast(name,p))
            else:
                block = 3
                self.assertEqual(k//block,omega)
                x = p.reshape(len(p),omega,block).sum(-1)
                np.testing.assert_allclose(((p@a)*p).sum(-1),1-(x*x).sum(-1))

    def test_lumping(self):
        # Numerically compare deterministic block means also away from the uniform point.
        rng = np.random.default_rng(1457)
        for c in self.cases[::2]:
            g,k = c.model,c.model.k
            m = Users(g.rule,((0,0),)*k,service=g.service)
            reduced = Users(g.rule,((0,0),)*(k//3),service=g.service)
            x,y = .42*rng.dirichlet(np.ones(k),2)
            X,Y = (u.reshape(-1,3).sum(-1) for u in (x,y))
            p = m.path(x,y,graph(g.name),20)
            q = reduced.path(X,Y,1.-np.eye(k//3),20)
            np.testing.assert_allclose(p.reshape(len(p),-1,3).sum(-1),q,atol=3.e-15)

    def test_tiny_graphs(self):
        a = np.array([0,1,3,4])
        x,y = np.array([1,1,1,1]),np.array([1,2,0,1])
        for c in self.cases:
            g = c.model
            m = Users(g.rule,((0,0),)*4,service=g.service)
            p = graph(g.name)[np.ix_(a,a)]
            expected = exhaust(m,5,x,y,p,False)
            z = np.zeros((2,g.k),np.int64)
            z[:,a] = x,y
            tiny = replace(c,K=5,low=1,hurdle=2)
            n = 32768
            w,hits,snap,first = simulate(np.random.default_rng(9234),tiny,n,init=z,times=[1])
            empirical = Counter(map(tuple,np.column_stack([first[:,1],w[:,0,0][:,a]])))
            self.assertFalse(set(empirical)-set(expected))
            tv = sum(abs(q-empirical[k]/n) for k,q in expected.items())/2
            self.assertLess(tv,.038)
            self.assertTrue(np.all(w[:,0,0].sum(-1)==first[:,2]+first[:,4]))

    def test_first_passages(self):
        for c in self.cases[1::2]:
            m = c.model
            v = replace(c,K=500,per=round(190/m.k),hurdle=150,low=65,level=m.rho+.001)
            out,hits,snap,_ = simulate(np.random.default_rng(8723),v,32,times=np.arange(1,181))
            A = out.sum(-1)
            p = out/np.maximum(1,A[...,None])
            e,G,s = stats(m.name,p[:,:,0],p[:,:,1])
            live = A[:,:,0]>0
            conditions = [A[:,:,0]<=65,~live,*[(s>=a)&live for a in v.crossing],
                          (G>=v.level)&(e>=v.level)&(A>=150).all(2)]
            for j,cond in enumerate(conditions):
                expected = np.where(cond.any(1),1+cond.argmax(1),-1)
                np.testing.assert_array_equal(expected,hits[:,j])
                i = np.where(expected>=1)[0]
                np.testing.assert_array_equal(snap[i,j],out[i,expected[i]-1])

    def test_inversion(self):
        p = transform(np.array([.1,.5,0.]),0.,20,80)
        for q,z in zip(p,check(0.,20,80)):
            np.testing.assert_allclose(q,[*z.laplace,1.],atol=2.e-12)
        a,b,tail = cdf(0.,[1,2,4,8],mesh=60,R=16,terms=320)
        self.assertTrue((np.diff(a)>0).all() and (np.diff(b)>0).all())
        self.assertTrue((b>a).all())
        self.assertLess(abs(1.-b[-1]-.12146),.0003)
        self.assertLess(tail.max(),.001)
