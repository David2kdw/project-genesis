"""Independent numerical checks for ordering and date errors."""
from decimal import Decimal as D, localcontext
from math import exp
import unittest

import numpy as np

from phase2.models.jitter import near_edge, paired
from phase2.models.pulses import Store


class TestJitter(unittest.TestCase):
    def test_mirror(self):
        f, r = [0, 10, 16], [0, 6, 16]
        differences = lambda x: sorted((i - j) % 45 for i in x for j in x)
        self.assertEqual(differences(f), differences(r))
        self.assertEqual(sum(1 for u in f if (u+10)%45 in f and (u+16)%45 in f), 1)
        self.assertEqual(sum(1 for u in r if (u+10)%45 in r and (u+16)%45 in r), 0)
        s = Store()
        self.assertTrue(s.calendar((2.9, 1, .6)).starts)
        self.assertFalse(s.calendar((2.9, .6, 1)).starts)
        self.assertGreater(s.G, 2.9)

    def test_analytic_bound_at_high_precision(self):
        # Fresh formulation using 70 decimal digits, not binary near-edge ratios.
        with localcontext() as c:
            c.prec = 70
            p, a = D(2), D(".6")
            full_edge = ((1-a) * (p.exp()-1) / a).ln()
            decay = (-p).exp()
            for delta in (D(".2"), D(".0002"), D(".000001")):
                width = full_edge + delta
                upper = delta/width
                weight = 1 - decay
                for i in range(64):
                    r = 1 - (1-(-delta).exp()) / weight
                    if r > 0:
                        upper *= min(D(1), -r.ln()/width)
                    weight *= decay
                ref = near_edge(Store(), 2., float(delta))
                self.assertAlmostEqual(ref.single_upper / float(upper), 1., 12)

    def test_sufficient_block(self):
        s = Store()
        p = 2.
        for delta in (.2, .1, .005, 1.e-5, 1.e-8):
            b = near_edge(s, p, delta)
            n = b.sufficient_past
            weights = (1 - exp(-p)) * np.exp(-np.arange(n)*p)
            past = b.J - np.minimum(2*b.J, delta/(8*n*weights))
            deviations = np.r_[past[::-1], -b.J + delta/4]
            dates = p * np.arange(1, n+2) + deviations
            self.assertGreater(.6 * np.exp(dates-dates[-1]).sum(), 1.)
            self.assertIn(s.B, s.trace(dates))
            self.assertTrue(0 < b.block_lower <= b.single_upper <= 1)
            self.assertEqual(b.by(0), (0., 0.))
            self.assertLess(b.log10_min_mean, b.log10_max_mean)

    def test_same_marginals_different_restarts(self):
        r = np.random.default_rng(884)
        for mode in ["date", "gap"]:
            z = paired(Store(), 2., .65, mode, 1024, 2400, r)
            self.assertEqual(z.first_miss, z.trials)
            self.assertEqual(z.first_start > 0, mode == "gap")

    def test_finite_interruption_law(self):
        g = np.random.default_rng(111)
        j = .95
        prob = (2*j - (Store().G-2.))**2/(8*j*j)
        for mode in ("date", "gap"):
            z = paired(Store(), 2., j, mode, 1, 20000, g, tail=1)
            self.assertLess(abs(z.first_miss/z.trials - prob), .01)
            self.assertEqual(z.first_start, 0)

    def test_parameters(self):
        for d in (0., -1., 2., .6):
            with self.assertRaises(ValueError):
                near_edge(Store(), 2., d)
        with self.assertRaises(ValueError):
            paired(Store(), 2., 1, "date", 128, 5, np.random.default_rng(1))


if __name__ == "__main__":
    unittest.main()
