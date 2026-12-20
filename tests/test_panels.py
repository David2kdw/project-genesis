import unittest
from dataclasses import replace
from itertools import permutations
from math import comb,factorial

import numpy as np

from experiments.audience_reference import tiny
from experiments.panels import systems
from experiments.panels_joint import joint,pool_law,seating,viable,scores
from experiments.panels_three import three
from experiments.panels_moments import factorials,projected
from genesis.panels import (coefficients,design,information,match_rooks,
                            ticket_parts,seated_parts,tv_constant,weights)


class PanelTests(unittest.TestCase):
    def test_matching(self):
        # Number of compatible matchings of labelled positions, via permutations.
        for k,d in ((2,3),(3,2),(4,1)):
            w = match_rooks(d,k)
            total = d*k
            for j,y in enumerate(w):
                count = sum(comb(sum(i//d==v//d for i,v in enumerate(p)),j)
                            for p in permutations(range(total)))
                self.assertEqual(y*factorial(total-j),count)
            a = weights(12,total,k)
            self.assertEqual(a[0],1.)
            self.assertEqual(a[1],0.)
            self.assertAlmostEqual(a[2]/4,(k-1)*total**2/(2*k*k*12*11))
            if k==2:
                self.assertFalse(a[1::2].any())

    def test_polynomial(self):
        for m in systems():
            K = 6
            a = m.k
            v = ticket_parts(m,K,a)
            q = seated_parts(v,K,m.service.retry)
            np.testing.assert_allclose(q,v@seating(K,m.service.retry)[:len(v.T)],atol=5.e-15)
            for d,expected in ((0.,v[0]),(m.delta,v.sum(0)),(-m.delta,v[0]+v[1]-v[2])):
                model = replace(m,delta=d)
                x = (1,)*m.k
                y = viable(model,K,x,x)
                np.testing.assert_allclose(y,expected,atol=4.e-16)
                if m.k<=3:
                    law = tiny(model,K,x,x)
                    z = np.zeros(len(y))
                    for key,p in law.items():
                        z[key[0]] += p
                    np.testing.assert_allclose(z,y,atol=5.e-15)
            design(m,True,"ticket",2)
            if m.k==2:
                self.assertEqual(information(q,True)["quad"],0.)

    def test_unbalanced(self):
        m = systems()[1]
        for a,b in (((3,1,0),(0,2,1)),((1,0,0),(0,0,0)),((2,2,1),(1,2,2)),
                    ((0,0,0),(1,1,1))):
            pool = pool_law(m,5,a,b)
            x = np.zeros(2*sum(a)+1)
            for i in np.ndindex(pool.shape):
                x[sum(i)] += pool[i]
            np.testing.assert_allclose(x,viable(m,5,a,b),atol=1.e-15)

    def test_moment_audit(self):
        for m in systems()[:3]:
            K = 12
            a = tuple(m.initial(K))
            arr = pool_law(m,K,a,a)
            idx = np.indices(arr.shape)
            Z = idx.sum(axis=0)
            k = m.k
            C = idx-Z/k
            norm = (C*C).sum(axis=0)
            M = (k-1)*(k-2)/k**3
            u = norm-(1-1/k)*Z
            v = (C**3).sum(axis=0)/k-3*(k-2)/k**2*norm+2*M*Z
            t = u*(Z-(Z*arr).sum())
            calc = [float((arr*x).sum()) for x in (u,t,v)]
            np.testing.assert_allclose(calc,list(map(float,factorials(m,K))),atol=1.e-13)
            pred = coefficients(m)
            check = projected(m,1<<24)
            for key in ("B1","H1","H12"):
                np.testing.assert_allclose(check[key],pred[key],rtol=1.e-6)

    def test_projection(self):
        m = systems()[0]
        z = replace(m,delta=-m.delta)
        for obs in ("ticket","people"):
            self.assertEqual(tv_constant(m,True,obs),0.)
            self.assertEqual(design(m,True,obs,2)[1],0.)
            self.assertGreater(design(m,True,obs,3)[1],0.)
        x,y,u = three(m,6)
        p,q,w = three(z,6)
        a,b = joint(m,6)
        np.testing.assert_allclose(x.sum((-1,-2)),a,atol=2.e-15)
        np.testing.assert_allclose(y.sum(-1),b,atol=2.e-15)
        self.assertAlmostEqual(u,-w)
        self.assertGreater(scores(x,p)[0],scores(y,q)[0])
        self.assertGreater(scores(y,q)[0],0.)
        np.testing.assert_allclose(x.sum((-1,-2)),p.sum((-1,-2)),atol=5.e-17)
        np.testing.assert_allclose(y.sum(-1),q.sum(-1),atol=5.e-17)

    def test_large_single(self):
        for m in systems():
            v = ticket_parts(m,384)
            for opposite in (True,False):
                q = information(v,opposite)
                p,c = design(m,opposite,"ticket",1)
                np.testing.assert_allclose(q["quad"]*384**p,c,rtol=.05)
                np.testing.assert_allclose(q["tv"]*384**(p/2),
                                           tv_constant(m,opposite,"ticket"),rtol=.05)

    def test_validation(self):
        m = systems()[0]
        with self.assertRaises(ValueError):
            design(m,True,"ticket",4)
        with self.assertRaises(ValueError):
            design(m,True,"other",2)
        with self.assertRaises(ValueError):
            weights(12,5,2)
        with self.assertRaises(ValueError):
            seated_parts([[1,2,3,4]],1,.4)
