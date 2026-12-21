from fractions import Fraction as Q
from itertools import product
import unittest

import numpy as np

from genesis.assignment import layers,sample,ratio
from genesis.randomness import stream
from experiments.visit_layers import (sample as native,SEED,SETTINGS,FAMILIES,P,name)
from .test_visit_sharp import direct


def greedy(a,x):
    m = a.cap
    # Offline assignment with negative as well as nonnegative slots.
    taken = set()
    for t in range(m):
        if not x[t]:
            continue
        k = next((j for j in range(1,m) if x[t+j]),m)
        z = t
        for _ in range(a.demand[k]):
            while z in taken:
                z-=1
            if z==0:
                return (a.demand[k],k)
            taken.add(z)
    return (0,0)


def evaluate(a,x):
    d,k = greedy(a,x)
    base = int(x[0] and x[1])
    mean = Q(0)
    for i,L in enumerate(a.limits):
        p = Q(1,L)-(Q(1,a.limits[i+1]) if i+1<len(a.limits) else 0)
        y = a.credit(L,iter(x).__next__)
        if y!=base+k*(L>=d):
            raise ArithmeticError((a,x,L,d,k,y))
        mean += p*y
    return mean


class Assignment(unittest.TestCase):
    def test_all_words(self):
        # No stationarity assumption in the bound or online/offline match.
        for m in range(2,8):
            for q in (2,3,4,8):
                a = layers(m,q)
                for x in product((0,1),repeat=2*m):
                    self.assertLessEqual(evaluate(a,x),1+2*q)

    def test_cycles(self):
        # Summing over all starting phases checks the mass transport
        # and short-window truncation for each individual binary cycle.
        for n in range(1,8):
            for x in product((0,1),repeat=n):
                for m in (3,4,6,14):
                    v = x*(2*m//n+3)
                    t = [j for j in range(n) if x[j]]
                    target = sum(min(gap,m) for gap in np.diff(t+[n+t[0]])) if t else 0
                    for q in (2,4,m):
                        a = layers(m,q)
                        agg = sum(evaluate(a,v[j:]) for j in range(n))
                        self.assertEqual(agg,target)

    def test_once(self):
        for m in (5,13,32,73,181):
            for q in range(2,17):
                a = layers(m,q)
                v = Q()
                for t in range(m):
                    x = [0]*t+[1]+[0]*2*m
                    v+=evaluate(a,x)*Q(1,(t+1)*(t+2))
                self.assertEqual(v,Q(m,a.demand[m]+1))

    def test_native(self):
        for b in (128,2048):
            for f in FAMILIES:
                for r in SETTINGS:
                    a = stream(SEED,name(f,b,r),"design")
                    z = stream(SEED,name(f,b,r),"signals")
                    data,l = native(f,b,r,4)
                    for row in data:
                        v = sample(b,l.q,direct(f,z,P),a)
                        self.assertEqual((v.raw,v.visits,v.completed,v.discarded_visits),tuple(row))

    def test_inputs(self):
        self.assertEqual(ratio(2048,0),45)
        self.assertEqual(ratio(128,1),2)
        for args in ((0,2),(2,1),(1,2),(2,3.1)):
            with self.assertRaises(ValueError):
                layers(*args)
        with self.assertRaises(ValueError):
            layers(32,2).credit(3,None)


if __name__=="__main__":
    unittest.main()
