from collections import Counter
from itertools import product
import unittest

import numpy as np
from scipy.integrate import quad

from genesis.centered import (periodic_record, center_score, sizes, completed, fixed_credit,
                              layout, Window, C, Z2, METHODS, FIXED)


class Centered(unittest.TestCase):
    def test_reduction(self):
        # Uniform rotations of each binary cycle. The mixture weights
        # k*g_k are obtained independently from the adjacent gaps.
        for n in range(1,9):
            for bits in product((0,1),repeat=n):
                h = [j for j,x in enumerate(bits) if x]
                gaps = np.diff(h+[n+h[0]]) if h else []
                for m in range(1,11):
                    direct = Counter()
                    for j in range(n):
                        v = [bits[(j+i)%n] for i in range(m)]
                        w = periodic_record(v)
                        direct[w] += 1
                        self.assertEqual(periodic_record(w),w)
                    expected = Counter()
                    if not h:
                        expected[(0,)*m] = n
                    for k in gaps:
                        for phase in range(k):
                            z = tuple(int(i%k==phase) for i in range(m))
                            expected[z] += 1
                            self.assertEqual(periodic_record(z),z)
                    self.assertEqual(direct,expected)
        self.assertEqual(periodic_record([1,1,0]),(1,1,1))
        self.assertEqual(periodic_record([1,1,0,0]),(0,1,0,0))

    def test_center_integrals(self):
        # Integrate over r first, using t/r on the singleton interval
        # and (k-t)/r on the two-sided interval, both in (0,1].
        for k in (1,3,17):
            for p in (1,2):
                def avg(x):
                    u,v = k*x,k*(1-x)
                    def term(t):
                        return center_score(u/t,u,None)**p/(2*u)
                    y = quad(term,u/v,1.,epsrel=1.e-10)[0]
                    return y+center_score(v+1.,u,v)**p/(2*v)
                val = 2*quad(avg,0.,.5)[0]
                self.assertAlmostEqual(val,C*(k/2)**(p-1))
            self.assertEqual(center_score(2.,None,None),0.)
            self.assertEqual(center_score(2.,None,1.5),3.5)

    def test_credits(self):
        s = sizes(128)
        y = [1,0,1,0,0,0]
        w = Window(6,3.,-2.5)
        self.assertEqual(fixed_credit(s,"fixed",w,y),1)
        self.assertAlmostEqual(fixed_credit(s,"center",w,y),
            ((1-.5/s.radius)*3.5+.75)/C)
        z = [0,1,1,0,0,1]
        self.assertAlmostEqual(fixed_credit(s,"center",w,z),(1-.5/s.radius)*1.5/C)
        self.assertAlmostEqual(fixed_credit(s,"count",w,y),s.longest/(s.longest+1)*7/(2*Z2))

    def test_cost(self):
        for mode in METHODS:
            for b in (1,2,31,128,512):
                s = sizes(b)
                for seq in ([0],[1],[0,1,0],[1,1,0,1]):
                    calls = []
                    def probe(i,j):
                        calls.append((i,j))
                        return seq[(j-1)%len(seq)]
                    r = completed(b,mode,probe,np.random.default_rng(17))
                    self.assertEqual(r.visits,len(calls))
                    self.assertLessEqual(r.visits,b)
                    self.assertGreaterEqual(r.visits,r.completed)
                    self.assertTrue(0<=r.estimate<=1.)
                    if mode in FIXED:
                        designs = layout(s,mode,np.random.default_rng(17))
                        self.assertEqual(sum(w.length for w in designs),r.visits)
                        self.assertEqual(r.completed,len(designs))
                        self.assertEqual(r.discarded_visits,0)
                    else:
                        self.assertEqual(b,r.visits)
                    self.assertEqual(sum(i>=r.completed for i,j in calls),r.discarded_visits)
                    self.assertEqual(len(set(calls)),len(calls))
                    if seq==[0] and r.completed:
                        self.assertEqual(r.estimate,0.)
                    if seq==[1] and mode not in ("count","center") and r.completed:
                        self.assertEqual(r.estimate,1.)

    def test_block_telescope(self):
        # Explicitly follow every start, including those that overlap
        # with the initial block, then check the boundary of the budget.
        for mode in ("block","wait"):
            b = 49
            s = sizes(b,3,3)
            for p in product((0,1),repeat=6):
                def at(j):
                    return p[(j-1)%len(p)]
                hits = [j for j in range(1,4) if at(j)]
                v = 0.
                cost = 3
                if hits and mode=="block":
                    for j in hits:
                        wait = next((i for i in range(1,s.cap+1) if at(j+i)),s.cap)
                        v += wait/3
                        cost = max(cost,j+wait)
                elif hits:
                    cost = hits[0]
                    for i in range(3):
                        w = next((j for j in range(1,7) if at(j+cost)),6)
                        cost += w
                        v += ((w+2)//3)/3
                a = completed(b,mode,lambda i,j:at(j),np.random.default_rng(43),starts=3,waits=3)
                self.assertEqual((a.completed,a.discarded_visits),divmod(b,cost))
                self.assertAlmostEqual(a.raw,v)

    def test_input(self):
        for value in ([],[-1],[2,0]):
            with self.assertRaises(ValueError):
                periodic_record(value)
        for kw in (dict(starts=5),dict(waits=0)):
            with self.assertRaises(ValueError):
                sizes(16,**kw)
        with self.assertRaises(ValueError):
            completed(5,"unknown",lambda i,j:1,None)


if __name__=="__main__":
    unittest.main()
