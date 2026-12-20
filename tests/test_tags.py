from fractions import Fraction as F
from itertools import product
import unittest

import numpy as np

from genesis.relations import Relations
from experiments import tags, tag_exact, tag_budget, budget_proof


class Tags(unittest.TestCase):

    def test_condition(self):
        g = Relations(3, [(0,1),(1,2),(2,0)])
        prior = np.array([.4,.8,.1])
        k = np.zeros((3,3))
        for mask in product([0,1],repeat=3):
            x = np.asarray(mask)
            k += np.prod(np.where(x,prior,1-prior))*g.covariance(x)
        np.testing.assert_allclose(k,g.binary_covariance(2*prior-1))
        for invalid in ([0,1], [0,1,2], [0,-2,0], [1,np.nan,0]):
            with self.assertRaises(ValueError):
                g.binary(invalid)

    def test_weak_coefficients(self):
        for d in tag_exact.summary():
            edges = tag_exact.EXAMPLES[d["graph"]][0]
            g = Relations(len(edges),edges)
            law = tags.Spectrum(g)
            self.assertAlmostEqual(law.gain(1.),float(d["exact_gain"]))
            self.assertAlmostEqual(law.gain(.25),float(d["noisy_gain"]))
            self.assertAlmostEqual(law.naive(.5),float(d["trust_gain"]))
            self.assertAlmostEqual(law.x.sum()/(.5+g.noise),float(d["bsc_weak2"]))
            r = .5+g.noise
            self.assertAlmostEqual(np.sum(law.y/r-law.x*law.lam/r**2),float(d["bsc_weak4"]))
            for num in (1,3,7):
                a = F(num,10)
                opt,bad = tag_exact.noisy(d["graph"],a)
                self.assertAlmostEqual(law.gain(float(a*a)),float(opt))
                self.assertAlmostEqual(law.naive(float(a)),float(bad))

    def test_geometric(self):
        for n,mask,expected in [(2,1,0),(4,39,2),(5,914,4),(5,220,2)]:
            edges = tags.select(n,mask)
            self.assertEqual(tags.topological(n,edges),expected)
            self.assertEqual(tags.evaluate(n,mask)["power"], expected)
        # A disjoint circuit reached from the endpoint through a bridge.
        edges = [(0,1),(0,2),(2,3),(3,4),(4,2)]
        self.assertEqual(tags.topological(5,edges),0)
        self.assertAlmostEqual(tags.Spectrum(Relations(5,edges)).gain(1.),0.)

    def test_parallel(self):
        for r in budget_proof.checks():
            m = r["m"]
            x = tag_budget.constant(m,.125,.5)
            y = tag_budget.erasure(m,.125,tag_budget.information(.5))
            self.assertAlmostEqual(x,r["noisy"])
            self.assertLess(r["erased_lo"],y)
            self.assertLess(y,r["erased_hi"])
        for m in (2,3,5):
            g = Relations(2,[(0,1)]*m)
            for d in (0.,.42,1.):
                opt = g.binary(d*(2*tags.all_times(m)-1))[1].mean()
                self.assertAlmostEqual(tag_budget.constant(m,.125,d),opt)
            for u,v in tags.erased(g).items():
                self.assertAlmostEqual(tag_budget.erasure(m,.125,u),v)

    def test_limits(self):
        for d in (0.,.02,.7,.995,1.):
            self.assertAlmostEqual(d,tag_budget.magnitude(tag_budget.information(d)))
        for s in tag_budget.VARIANCES:
            b = tag_budget.critical(s)
            if s>=tag_budget.S_CRIT:
                self.assertIsNone(b)
            else:
                x,y = tag_budget.limits(s,b)
                self.assertAlmostEqual(x,y)
                self.assertAlmostEqual(x,tag_budget.direct(s,b))
