import math
import unittest
from pathlib import Path

import numpy as np
from scipy.stats import gamma

from experiments.audit import posterior_below
from genesis.chain import Chain, Edge
from genesis.fate import FirstPassage
from genesis.randomness import stream
from genesis.selection import ClosureFamily, classification_bound, equal_rates, selected_mixture

CONFIG = Path(__file__).resolve().parents[1] / "configs/world.json"


class TestSelection(unittest.TestCase):
    def setUp(self):
        c = Chain.load(CONFIG)
        self.f = FirstPassage(c, c.marks["conjunction"])
        self.family = ClosureFamily(self.f, "closed")

    def test_recovery(self):
        fam = self.family
        np.testing.assert_allclose(fam.restore(.08).Q, self.f.chain.Q, atol=1e-13)
        for d in [0., .03, .08, .11, .12]:
            g = FirstPassage(fam.restore(d), self.f.target)
            np.testing.assert_allclose(g.prob[fam.idx], 1./fam.moments(d))
            np.testing.assert_allclose(g.conditioned().Q, fam.K.Q, atol=2e-13)
        with self.assertRaises(ValueError):
            fam.restore(fam.alpha)
        with self.assertRaises(ValueError):
            ClosureFamily(self.f, "joint")

    def test_one_clock(self):
        f = FirstPassage(Chain({"s": [], "a": [], "f": []},
                         [Edge("s","a",.5,"hit"),Edge("s","f",.2,"loss")],"s"), ["a"])
        model = ClosureFamily(f, "f")
        self.assertAlmostEqual(model.alpha, .7)
        self.assertAlmostEqual(model.moments(.2)[0], .7/.5)
        np.testing.assert_allclose(model.fit_time_scale(np.array([1.,2.,6.]), .2)[0], [.8,.6,0.])
        self.assertEqual(len(model.tick_law()[1]), 1)

    def test_erlang_mixture(self):
        fam = self.family
        rate, cdf, tail = fam.tick_law()
        self.assertLess(tail, 1e-15)
        self.assertTrue(np.all(np.diff(cdf) >= 0))
        # Check the whole sampling algorithm against the matrix exponential.
        w = np.diff(cdf, prepend=0.)
        for t in [0., .1, 1., 5., 12., 35., 60.]:
            est = w @ gamma.cdf(t, np.arange(1, len(cdf)+1), scale=1/rate)
            self.assertAlmostEqual(est, self.f.by(t)/self.f.eventual(), places=12)
        samples = fam.times(stream(467), 75_000)
        self.assertLess(abs((samples <= 12.).mean()-self.f.by(12.)/self.f.eventual()), .008)
        with self.assertRaises(ArithmeticError):
            fam.tick_law(max_terms=1)

    def test_ordered_law(self):
        for n in [1, 3, 8]:
            self.assertEqual(equal_rates(n, 0.).kl, 0.)
            for z in [.001, .1, 1., 4., 10.]:
                x = equal_rates(n, z)
                self.assertAlmostEqual(x.completion/gamma.cdf(z, n), 1., places=11)
                self.assertLessEqual((1+x.total_variation)/2, classification_bound(x.kl))
                self.assertLess(x.mean_last, n/(n+1))
            # leading quadratic term n/((n+2)(n+1)^2) times z^2/2
            ref = n/((n+2)*(n+1)**2)
            self.assertAlmostEqual(2*equal_rates(n,.0001).kl/1e-8, ref, places=5)

    def test_mixture(self):
        mix = {"empty": .5, "cycle": .5}
        p = selected_mixture(self.f, mix, 12)
        self.assertAlmostEqual(sum(p.values()), 1.)
        self.assertNotAlmostEqual(p["empty"], selected_mixture(
            FirstPassage(self.f.tilt(12), self.f.target), mix, 12)["empty"])
        with self.assertRaises(ValueError):
            selected_mixture(self.f, {"empty": .9}, 12)

    def test_audit(self):
        a,b = posterior_below(.2,3.,.001,1000.,1.)
        self.assertAlmostEqual(a, b, places=9)
        self.assertAlmostEqual(a, .091238510049, places=11)


if __name__ == "__main__":
    unittest.main()
