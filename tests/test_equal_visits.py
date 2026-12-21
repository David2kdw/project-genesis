from fractions import Fraction as Q
from math import comb
import unittest

import numpy as np

from genesis.equal_visits import (ambiguity,polynomial,ever,estimate,pair_tv,
                                   raw_variance_lower,scores)
from experiments.visit_equal import benchmark,decimal


def cheb(k,u):
    a,b = 1,u
    for _ in range(k):
        a,b = b,2*u*b-a
    return a


def law(m,x):
    return [comb(m,j)*x**j*(1-x)**(m-j) for j in range(m+1)]


def mean(g,p):
    return sum(a*b for a,b in zip(g,p))


class EqualVisits(unittest.TestCase):
    def test_ambiguity(self):
        for k in range(1,9):
            for e,b in ((Q(1,1000),Q(1,2)),(Q(1,8),Q(1)),(Q(2,5),Q(3,5))):
                d = ambiguity(k,e,b)
                self.assertEqual(d,2/(1+cheb(k,(b+e)/(b-e))))
                self.assertAlmostEqual(float(d),1/np.cosh(k*np.arctanh(np.sqrt(float(e/b))))**2)

    def test_score(self):
        e = Q(1,8)
        for m in (4,14,37):
            for k,b in ((1,1),(2,Q(1,2)),(m//2,Q(3,5)),(m,1)):
                rule = polynomial(m,k,e,b)
                g = scores(m,k,e,b)
                self.assertEqual((max(g)-min(g))**2/4,rule.variance)
                self.assertEqual(rule.bias,ambiguity(k,e,b)/2)
                for j in [0,*range(4,33)]:
                    x = Q(j,32)
                    p = law(m,x)
                    y = mean(g,p)
                    self.assertEqual(y,rule.bias*(1-x)**(m-k)*cheb(k,(b+e-2*x)/(b-e)))
                    self.assertLessEqual(abs(y-int(x==0)),rule.bias)
            g = scores(m,m,e)
            p = law(m,Q(1,2))
            v = mean([x*x for x in g],p)-mean(g,p)**2
            self.assertLessEqual(raw_variance_lower(m,e),v)

    def test_tail_peak(self):
        for m,k,e,b,u in (
                (128,2,Q(1,100),Q(1,64),Q(5783,204800)),
                (256,3,Q(1,100),Q(3,256),Q(73567,3276800)),
                (512,6,Q(1,100),Q(3,256),Q(73567,3276800)),
                (2048,3,Q(1,1000),Q(3,2048),Q(565279,209715200)),
                (4096,5,Q(1,1000),Q(5,4096),Q(9771467,4194304000))):
            rule = polynomial(m,k,e,b)
            g = scores(m,k,e,b)
            x = sum(t*comb(m,j)*u**j*(1-u)**(m-j) for j,t in enumerate(g))
            self.assertGreater(abs(x),ambiguity(k,e,b)/2)
            self.assertLessEqual(abs(x),rule.bias)
            self.assertLessEqual(rule.bias,1)
            for i in range(51):
                v = b+(1-b)*i/50
                y = (1-v)**(m-k)*cheb(k,(2*v-b-e)/(b-e))
                self.assertLessEqual(y*ambiguity(k,e,b)/2,rule.bias)

    def test_two_nodes(self):
        # Pair for k=1. Mix at {0,b} to equal the mean e.
        e = Q(1,200)
        b = Q(1,100)
        for m in range(1,11):
            a = [v*e/b+(1-e/b)*int(j==0) for j,v in enumerate(law(m,b))]
            tv = sum(abs(u-v) for u,v in zip(a,law(m,e)))/2
            self.assertLessEqual(tv,pair_tv(m,1,b))
            self.assertEqual(ambiguity(1,e,b),1-e/b)

    def test_project(self):
        e = Q(1,5)
        for r in (ever(8,e),polynomial(8,3,e,Q(1,2)),polynomial(8,8,e)):
            for j in range(9):
                x = [700*int(i==j) for i in range(9)]
                self.assertTrue(0<=estimate(x,e,r)<=1)
        with self.assertRaises(ValueError):
            polynomial(8,4,e,Q(1,3))
        with self.assertRaises(ValueError):
            estimate([2,3],e,r)
        for value in (0,1,Q(2)):
            with self.assertRaises(ValueError):
                ambiguity(3,value)

    def test_summary(self):
        for r in benchmark(32,Q(1,100)):
            self.assertTrue(0<Q(r["lower"])<=Q(r["upper"])<=Q(1,4))
        x = Q(10**50,3**81)
        self.assertLessEqual(Q(decimal(x)),x)
        self.assertGreaterEqual(Q(decimal(x,True)),x)


if __name__=="__main__":
    unittest.main()
