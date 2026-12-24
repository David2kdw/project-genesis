"""Prior mandates, underflow-safe sky allocation and survival in cyclic environments."""
from __future__ import annotations

import unittest
from fractions import Fraction as F
from itertools import product
from math import comb, exp, fsum, isclose, log, log2

import numpy as np

from phase2.models.wills import (B, M, W, LAMBDA, budget, chance, cost_gap, cover,
                                 finite_comparison, finite_weather, inverse_success, private_chances, sky)


def partitions(n, largest):
    if n == 0:
        yield ()
        return
    for i in range(1, min(n, largest)+1):
        for rest in partitions(n-i, i):
            yield (i, *rest)


class TestWills(unittest.TestCase):
    def test_chord_and_evenly_spread_wealth(self):
        for w in range(1, 100):
            gap = cost_gap(w)
            self.assertGreaterEqual(gap, -1.e-15)
            self.assertEqual(abs(gap) < 1.e-14, w in (1, W))
            # Flat forecast supported on exactly C(w) successful outcomes.
            c = cover(M, w)
            self.assertAlmostEqual(c/M * (M/c)**LAMBDA * 2**gap, w/W)

    def test_all_partitions(self):
        allocations = list(partitions(B, B))
        self.assertEqual(len(allocations), 1575)
        for m, correct in ((1, 24), (469, 940), (511, 1024), (512, 1026),
                           (513, 1026), (1003, 2006), (1004, 2008), (1024, 2048)):
            total, alloc, best, size = budget(m)
            enum = max(sum(min(m, 2**max(0, w-2)) for w in a) for a in allocations)
            self.assertEqual((total, sum(alloc), total), (enum, 24, correct))
            self.assertEqual(best, F(24*cover(m, size), size))
        self.assertLess(budget(469)[2], 1024)
        self.assertGreater(budget(470)[2], 1024)
        self.assertLess(budget(1003)[2]*F(51, 100), 1024)
        self.assertGreater(budget(1004)[0]*F(51, 100), 1024)
        with self.assertRaises(ValueError):
            budget(M+1)

    def test_sky_growth(self):
        for p in (.501, .51, .55, .75, .9):
            points = [sky(p, n) for n in (1, 2, 3, 50, 100, 1000, 4096, None)]
            self.assertAlmostEqual(points[0].growth,
                                   1+p*log2(p)+(1-p)*log2(1-p))
            self.assertAlmostEqual(exp(points[0].log_late), 1.-p)
            self.assertTrue(all(x.growth < y.growth for x, y in zip(points, points[1:])))
            # Eq. 68 checked by enumerating the joint weather vector.
            for n, pt in enumerate(points[:3], 1):
                l = exp(pt.log_late)
                odds = np.zeros((n, 2))
                avg = 0.
                for weather in product((0, 1), repeat=n):
                    first = sum(weather)
                    mass = p**first*(1-p)**(n-first)
                    z = (first*(1-l)+(n-first)*l)/n
                    avg += mass*log2(2*z)
                    for k, day in enumerate(weather):
                        odds[k, day] += mass/z
                self.assertAlmostEqual(avg, pt.growth)
                np.testing.assert_allclose(odds, 1., rtol=0., atol=2.e-14)
        self.assertEqual(sky(.5, 15).growth, 0.)
        self.assertEqual(sky(1., 5).growth, 1.)
        with self.assertRaises(ValueError):
            sky(.45, 0)

    def test_sky_tail_underflows(self):
        point = sky(.51, 4096)
        self.assertEqual(.49**4096, 0.)
        self.assertTrue(-2920 < point.log_late < -2910)
        # One term of the all-late derivative is still finite and positive.
        term = exp(4096*log(.49)-point.log_late)
        self.assertTrue(.03 < term < .05)
        for j in (25, 50, 100, 500):
            ref = {25: .25, 50: .5, 100: .75, 500: .95}[j]
            self.assertLess(abs(sky(.51, j).growth/log2(1.02)-ref), .01)

    def test_fractional_finite_weather(self):
        # Directly expand binomial children and convolve success indicators.
        def expand(probs, u):
            return sum(prob*(1-(1-u)**i) for i, prob in enumerate(probs))

        def offspring(n, y):
            return [comb(n, i)*y**i*(1-y)**(n-i) for i in range(n+1)]

        for p in (F(1, 2), F(51, 100), F(3, 4)):
            for h in (p, 1-p):
                for strict in (False, True):
                    probs = offspring(B, h/M) if strict else offspring(2, h)
                    for u in (F(0), F(1, 30), F(1)):
                        self.assertAlmostEqual(float(expand(probs, u)),
                                               inverse_success(float(u), float(h), strict))
        vals = finite_weather(.5, 2, 2, samples=12, seed=147)
        rhs = expand(offspring(24, F(1, 2*M)), expand(offspring(2, F(1, 2)), F(1)))
        np.testing.assert_allclose(vals, float(rhs), rtol=2.e-15)
        with self.assertRaises(ValueError):
            finite_weather(.5, 0, 10)

    def test_periodic_limiting_probs(self):
        self.assertEqual(max(private_chances(.51, 224)), 0.)
        for x in ('.501', '.51', '.55', '.75', '.9'):
            p = float(x)
            for shared in (True, False):
                res = chance(x, shared)
                g = sky(p, 1 if shared else None).growth
                self.assertLess((res.period-1)*g, log2(M/W))
                self.assertGreater(res.period*g, log2(M/W))
                self.assertTrue(0 < res.lower < res.upper <= 1)
                with self.assertRaises(ValueError):
                    chance(x, shared, res.period-1)
                if not shared:
                    values = private_chances(p, res.period)
                    for j, value in enumerate(values):
                        v = inverse_success(values[(j+1) % len(values)], p, j == 0)
                        self.assertTrue(isclose(v, value, rel_tol=1.e-12))
                    self.assertTrue(res.lower < fsum(values)/res.period < res.upper)
        self.assertEqual(chance('.51', False).period, 225)
        common = chance('.51', True)
        self.assertEqual(common.period, 22232)
        self.assertTrue(2.315e-8 < common.lower < common.upper < 2.363e-8)

    def test_finite_comparison(self):
        # Walk the whole schedule forwards, rather than use the series formulas.
        c = finite_comparison()
        v, ceiling, factor, moment = 0., 0., 1., (10**6)**.9
        p = .51
        u = p**10/(p**10+(1.-p)**10)
        for j in range(2250):
            b, q, rate = (24, p/M, 24/M) if j % 225 == 0 else (2, p, 2)
            v = (b*q)**2*v + factor*b*q*(1.-q)
            factor *= b*q
            ceiling = max(ceiling, factor)
            moment *= p*(rate*u)**.9 + (1-p)*(rate*(1.-u))**.9
        self.assertTrue(isclose(factor, float(c.max_factor), rel_tol=1.e-12))
        self.assertEqual(factor, ceiling)
        self.assertTrue(isclose(v/factor**2, float(c.normalized_variance), rel_tol=1.e-12))
        self.assertTrue(isclose(moment, float(c.shared_tenth_power)**.1, rel_tol=1.e-12))
        self.assertTrue(c.shared_tenth_power < F(6, 10**11)**10)
        self.assertTrue(1-c.cap_hit_upper-c.no_cap_extinction_upper > F(9996, 10000))
