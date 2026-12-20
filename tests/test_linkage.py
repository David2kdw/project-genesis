import itertools
from math import comb,pi
import unittest

import numpy as np

from experiments.linkage import PAIRS,calibrated,closest,first,mismatch,risk,robust


class LinkageTests(unittest.TestCase):
    def test_sign_angle(self):
        self.assertAlmostEqual(mismatch(1,2,"half"),.25)
        self.assertEqual(mismatch(1,2,"half"),mismatch(1,2,"reflected"))
        self.assertAlmostEqual(mismatch(99,100,"half"),1/3)
        self.assertAlmostEqual(mismatch(99,100,"reflected")*4**99,3*np.sqrt(3)/pi)

    def test_binomial(self):
        for n,a,b in itertools.product(range(12),[0.,.2,.25,.5,.9,1.],[0.,.1,.25,.7,.9,1.]):
            def mass(k,p):
                return comb(n,k)*p**k*(1-p)**(n-k)
            exact = sum(min(mass(k,a),mass(k,b)) for k in range(n+1))/2
            self.assertAlmostEqual(exact,risk(n,a,b))
        for r in calibrated():
            if r["target_n"]=="":
                self.assertEqual(r["one"],.5)
                continue
            self.assertGreater(r["previous"],.1)
            self.assertLessEqual(r["achieved"],.1)
        self.assertEqual(first(.1,0.,1.),1)

    def test_robust(self):
        self.assertIsNone(closest([1,1],[.9,.9]))
        self.assertEqual(len(robust()),len(PAIRS)*(len(PAIRS)-1)//2)
        for d in robust():
            self.assertGreater(d["gap"],0)
            u = np.array([d["normal1"],d["normal2"]])
            self.assertAlmostEqual(np.linalg.norm(u),1.)
            a,b = (np.array([d[k+"1"],d[k+"2"]]) for k in ("a","b"))
            mid = d["threshold"]
            for scale in np.linspace(d["low"],1.,23):
                self.assertGreaterEqual(mid-u@(a*scale)+1.e-12,d["gap"]/2)
                self.assertGreaterEqual(u@(b*scale)-mid+1.e-12,d["gap"]/2)
            self.assertLessEqual(np.exp(-d["per_design"]*d["gap"]**2/8),.1)

class AllocationChecks(unittest.TestCase):
    def test_bound(self):
        from experiments.allocation import bound,directions,optimize
        for horizon in (3,5,7):
            pairs,a,b,tail = directions(horizon)
            for i,(s,t) in enumerate(pairs):
                self.assertAlmostEqual(a[i],1-2*mismatch(s,t,"half"))
                self.assertAlmostEqual(b[i],1-2*mismatch(s,t,"reflected"))
            for low in (.1,.5,1.):
                for common in (True,False):
                    i,gap,w,h = bound(a,b,low,common,tail)
                    self.assertAlmostEqual(gap,optimize(a,b,low,common))
                    if gap==0:
                        continue
                    for l,r in itertools.product((low,1.),repeat=2):
                        if common and l!=r:
                            continue
                        self.assertLessEqual(r*(1-w)*a[i]-w*l*.5,h-gap/2+1.e-13)
                        self.assertGreaterEqual(r*(1-w)*b[i]-w*l*.5,h+gap/2-1.e-13)

    def test_sum(self):
        from experiments.allocation import sumrisk
        m,n = 6,10
        w,h = .27,.0532
        p,q = .53,.61
        for alt in (True,False):
            check = 0
            for i,j in itertools.product(range(m+1),range(n+1)):
                test = (1-w)*(2*j/n-1)-w*(2*i/m-1)>h
                if alt!=test:
                    check += (comb(m,i)*p**i*(1-p)**(m-i)*
                              comb(n,j)*q**j*(1-q)**(n-j))
            seen,exponent = sumrisk(m,n,w,h,p,q,alt,return_log=True)
            self.assertAlmostEqual(seen,check)
            self.assertAlmostEqual(10**exponent,check)
