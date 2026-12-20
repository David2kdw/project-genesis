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
