"""Independent checks for phase2.models.gates. No external files required."""
import unittest
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc

from phase2.models.gates import Gate, deadline, gamma_survival, linear_survival, replay, spectral_survival


class TestEvents(unittest.TestCase):
    def test_domain(self):
        for a, d in [(0, 0), (1, -0.1), (-1, 1), (np.inf, 0), (1, np.nan)]:
            with self.assertRaises(ValueError):
                Gate(a, d)
        with self.assertRaises(ValueError):
            Gate.corridor(-1, 0.4, 0.5)

    def test_count_by_spatial_integration(self):
        for length in (0.1, 3., 100.):
            for speed_gap in (0, 0.01, 4.):
                gate = Gate.corridor(length, 1.5, speed_gap)
                for w in (0.01, 0.15, 1.38, 2.728, 44.8):
                    edge = min(length, w / speed_gap) if speed_gap else length
                    direct = 1.5 * quad(lambda r: w - r * speed_gap, 0, edge)[0]
                    self.assertAlmostEqual(direct, gate.count(w), 10)

    def test_inverse_on_both_strips(self):
        rng = np.random.default_rng(1027)
        z = np.exp(rng.uniform(-6, 6, 50_000))
        z[:4] = 0.0
        u = rng.exponential(size=len(z))
        u[:2] = 0.0
        for rate, spread in [(1., 0.), (7., 0.002), (0.015, 0.3), (2., 2.), (3., 400.)]:
            g = Gate(rate, spread)
            self.assertAlmostEqual(g.count(g.scale), 1.)
            np.testing.assert_allclose(g.count(g.waiting(u)), u, atol=1.e-12)
            s = g.strip(z, u)
            j = np.isfinite(s)
            np.testing.assert_array_equal(j, u / rate < z)
            v = s[j]
            np.testing.assert_allclose(g.count(v) - g.count(v - z[j]), u[j],
                                       rtol=1.e-11, atol=1.e-11)

    def test_absorption(self):
        for d in (0., 0.1, 10.):
            y, e, f = Gate(1., d).step(np.zeros(1000), np.random.default_rng(7006))
            np.testing.assert_array_equal(e, f)
            self.assertEqual(y.sum(), 0.)

    def test_explicit_timeline(self):
        # Generate actual opportunities and select first feasible completion
        # twice. With spread d we can stop once the next r exceeds both winners.
        g = Gate(rate=1.4, spread=1.9)
        z = 0.7
        draws = 40_000
        rng = np.random.default_rng(230768)
        event = np.zeros(draws)
        e = np.full(draws, np.inf)
        f = e.copy()
        pending = np.arange(draws)
        while pending.size:
            event[pending] += rng.exponential(1. / g.rate, pending.size)
            finish = event[pending] + rng.uniform(0., g.spread, pending.size)
            e[pending] = np.minimum(finish, e[pending])
            f[pending] = np.where(event[pending] >= z,
                                  np.minimum(finish, f[pending]), f[pending])
            pending = pending[event[pending] < f[pending]]

        joint = np.vstack((f - e, e, f - z))
        direct = np.vstack(g.step(np.full(draws, z), rng))
        # Compare distributions, including mass at merger and joint moments.
        for cutoff in (0.0, 0.5, 1, 1.5, 3):
            np.testing.assert_allclose((joint <= cutoff).mean(axis=1),
                                       (direct <= cutoff).mean(axis=1), atol=.015)
        np.testing.assert_allclose(np.cov(joint), np.cov(direct), atol=.04)
        self.assertLess(abs(direct[0].mean() - z), 0.015)


class TestChains(unittest.TestCase):
    def test_checkpoints(self):
        it = replay([Gate(1.), Gate(2.)], 1., 100, np.random.default_rng(1), [1, 2])
        p, q = list(it)
        self.assertEqual(p.R, 1.)
        self.assertEqual(q.R, sqrt(1.25))
        self.assertGreaterEqual(p.surviving, q.surviving)
        self.assertAlmostEqual(q.mean, np.mean(np.pad(q.gaps, (0, 100 - q.gaps.size))))
        with self.assertRaises(ValueError):
            list(replay([Gate(1.)], 1., 100, np.random.default_rng(1), [2]))

    def test_threshold(self):
        for n in (1, 2, 16, 256, 4096):
            x = 2.3
            rate = 0.7
            h, d = deadline(n, x, rate)
            for w in (h - 0.1, h + 0.01, 0., h + 4.):
                other = gammainc(n, rate * w) - gammainc(n, rate * max(0., w - x))
                self.assertLess(other, d)
            self.assertLessEqual(d, gamma_survival(n, x, rate) + 1e-11)

    def test_reflection_two_gates(self):
        # Equal rates give density (1+|y|) exp(-|y|) / 4. For 1,2 use
        # partial fractions 4/3 times Laplace(1) minus 1/3 times Laplace(2).
        for x in (0.001, 0.4, 1., 1.8, 6.):
            a = np.exp(-x)
            self.assertAlmostEqual(gamma_survival(2, x), 1. - (1. + x / 2.) * a, 11)
            self.assertAlmostEqual(linear_survival(2, x), 1. - 4. / 3. * a + a*a/3., 11)
            self.assertAlmostEqual(linear_survival(1, x), gamma_survival(1, x), 11)

    def test_spectral_against_other_representations(self):
        for n in (1, 2, 3, 4, 16, 64, 256, 1024):
            for rates, f in [(np.arange(1., n + 1), linear_survival),
                             (np.ones(n), gamma_survival)]:
                self.assertAlmostEqual(spectral_survival(rates, 1.), f(n, 1.), 9)
                self.assertAlmostEqual(spectral_survival(rates[::-1], .85), f(n, .85), 9)
        self.assertAlmostEqual(spectral_survival([2., 2. + 1.e-13], 1.),
                               gamma_survival(2, 1., 2.), 10)

    def test_long_paths(self):
        n = 65536
        self.assertLess(abs(gamma_survival(n, 1) * sqrt(pi * n) - 1), 2.e-5)
        self.assertLess(abs(linear_survival(n, 1) - np.tanh(.5)), 2.e-5)

    def test_shared_draws_against_quadrature(self):
        for ramp in (False, True):
            n = 18
            gates = [Gate(i if ramp else 1.) for i in range(1, n+1)]
            exact = (linear_survival if ramp else gamma_survival)(n, 1.)
            for sequence in [gates, gates[::-1]]:
                p, = replay(sequence, 1., 50_000, np.random.default_rng(919), [n])
                self.assertLess(abs(p.survival - exact),
                                5.0 * sqrt(exact * (1 - exact) / p.trials))
                self.assertLess(abs(p.mean - 1), 5.0 * p.mean_se)


if __name__ == "__main__":
    unittest.main()
