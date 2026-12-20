import csv
import unittest

import numpy as np
from scipy.special import ndtr

from genesis.induction import Approx
from experiments.induction import fast
from experiments.induction_plan import OUT,cases


class Induction(unittest.TestCase):
    def test_against_dense(self):
        for c in cases()[1][::3]:
            for T in (1,2,c.checks[-1]):
                q = Approx.start(c.model,T,c.K,"ticket")
                ev = q.spectrum()
                mu,var = q.moments()
                self.assertAlmostEqual(mu,q.df*ev.sum(),places=11)
                self.assertAlmostEqual(var,1.+2*q.df*(ev@ev),places=10)
                t = np.array([-2.,0.,.001,.1,2.,7.])
                expected = np.exp(-q.df/2*np.log(1.-2j*t[:,None]*ev).sum(1))
                for v in (q.cf(t),fast(q,t)):
                    np.testing.assert_allclose(v,expected,atol=1.e-11,rtol=1.e-11)
                if T<=2:
                    self.assertAlmostEqual(q.at_cut(.75),ndtr(.75),places=11)
            s = Approx.start(c.model,3,c.K,"people")
            d = s.D*s.weight
            self.assertAlmostEqual(s.moments()[0],s.df*d)
            self.assertAlmostEqual(s.moments()[1],1.+3*s.df*d*d)

    def test_stable_recursion(self):
        m = next(c.model for c in cases()[1] if c.direction<0)
        q = Approx.start(m,4096,4096,"ticket")
        t = np.array([0.,.01,.07,.6,4.])
        np.testing.assert_allclose(q.cf(t),fast(q,t),atol=1.e-11)
        z = Approx.start(m,65536,65536,"ticket")
        self.assertLess(abs(z.moments()[0]-m.strength(65536,65536)),.001)

    def test_correct_bits(self):
        if not (OUT/"correct.npz").exists():
            self.skipTest("run finite-time comparison first")
        with np.load(OUT/"correct.npz") as data:
            ok = np.unpackbits(data["bits"],bitorder="little",axis=1)
        with (OUT/"scores.csv").open(encoding="utf8") as f:
            q = list(csv.DictReader(f))
        self.assertEqual(len(q),len(ok))
        for bits,r in zip(ok,q):
            self.assertAlmostEqual(bits.mean(),float(r["value"]),places=9)
