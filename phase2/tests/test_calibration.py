"""Jointly possible predictions, relayed readings and finite clocks."""
from dataclasses import replace
from itertools import combinations, product
import unittest

import numpy as np

from phase2.experiments.calibration import Setup, replicate
from phase2.models.calibration import (choose, conflicts, couples, flashes,
                                       initial, learn, limit, separation,
                                       shortcuts, stats, without)


class Calibration(unittest.TestCase):
    def test_pairs(self):
        rng = np.random.default_rng(91)
        for n in (2, 8, 105):
            complete = set(combinations(range(n), 2))
            pairs = couples(rng, n, n)
            self.assertEqual(complete, set(map(tuple, pairs)))
            self.assertEqual(couples(rng, n, 0.).shape, (0, 2))
            some = couples(rng, n, 1.8)
            self.assertFalse(len(without(some, pairs, n)))
            unseen = without(pairs, some, n)
            self.assertEqual(len(unseen)+len(some), len(complete))
            self.assertFalse(set(map(tuple, unseen)).intersection(map(tuple, some)))

    def test_calibrate_actual_readings(self):
        r = np.random.default_rng(213445)
        for n in (2, 20, 201):
            for d in (0, 1, 2, min(n, 4)):
                for q in (2, 3, 8, 10):
                    old = couples(r, n, d)
                    t = r.integers(q, size=n)
                    x = flashes(t, old, r.integers(q, size=len(old)), q)
                    direct = learn(n, q, old, x)
                    quick = shortcuts(t, q, old)
                    np.testing.assert_array_equal(direct.root, quick.root)
                    np.testing.assert_array_equal(direct.relative, quick.relative)
                    for h in (0, 1, 4, 8):
                        s = learn(n, q, old, x, hops=h)
                        np.testing.assert_array_equal(s.relative, (t-t[s.root]) % q)
                        self.assertLessEqual(stats(s.root)[2], stats(quick.root)[2])
        # A new test, never calibrated directly.
        r = np.array([7, 3, 5, 0])
        e = initial(4, 4)
        x = flashes(r, e, np.array([2, 4, 5]), 8)
        for h, can in enumerate([False, False, False, True]):
            s = learn(4, 8, e, x, h)
            proposal = choose(s, np.array([[0, 3]]), 8, "safe", None)
            self.assertEqual(bool(proposal.attempted[0]), can)
            if can:
                self.assertEqual(proposal.prediction[0], 1)

    def test_posterior_by_enumeration(self):
        # Enumerate not just roots but also the unknown reference flashes.
        q, n = 3, 4
        old = np.array([[0, 1], [1, 2]])
        obs = np.array([[2, 1], [0, 2]])
        new = np.array([[0, 2], [0, 3], [2, 3]])
        worlds = []
        for w in product(range(q), repeat=n+len(old)):
            theta = np.array(w[:n])
            if np.array_equal(flashes(theta, old, np.array(w[n:]), q), obs):
                worlds.append(separation(theta, new, q))
        self.assertEqual(len(worlds), q**2)
        state = learn(n, q, old, obs)
        live = choose(state, new, q, "common", None)
        self.assertTrue(live.certified[0])
        np.testing.assert_array_equal(live.certified, [True, False, False])
        self.assertEqual(conflicts(state, new, live, q), 0)
        split = choose(state, new, q, "local", np.array([1, 0, 0]))
        self.assertEqual(conflicts(state, new, split, q), 1)
        a = worlds == live.prediction
        b = worlds == split.prediction
        for mask in (a, b):
            np.testing.assert_array_equal(mask.sum(0), [9, 3, 3])
        self.assertEqual(a.all(1).sum(), 3)
        self.assertFalse(b.all(1).any())
        self.assertEqual((~b).sum(1).min(), 1)
        self.assertEqual(b[:, 1:].any(1).sum(), 6)

    def test_acceleration_leaves_histories_unchanged(self):
        cfg = Setup("audit", 96, 18, .7, 4., 8,
                    ("common", "local", "safe", "archive", "none"), True)
        for run in range(3):
            fast = replicate((cfg, run))
            slow = replicate((replace(cfg, direct=True), run))
            self.assertEqual(fast, slow)
            for r in slow:
                self.assertLessEqual(r["miss_floor"], r["tried"]-r["hits"])

    def test_stratified_crossing(self):
        # Choosing a prediction separately for a singleton never changes
        # within-group relations. All common policies coincide on day zero.
        cfg = Setup("merge", 100, 10, policies=(
            "common", "switch-1", "switch-2", "islands"), align=False)
        for correct in (True, False):
            for unique in (True, False):
                s = replace(cfg, align=correct, never=unique)
                data = replicate((s, 3))
                self.assertEqual(data, replicate((replace(s, direct=True), 3)))
                self.assertEqual(len({r["hits"] for r in data[:3]}), 1)
                self.assertEqual(len({r["hits"] for r in data[4:7:2]}), 1)
                self.assertEqual(len({r["certain"] for r in data[:4]}), 1)
                self.assertTrue(all(r["largest"] == r["second"] == 25
                                    for r in data[:4]))
        old = initial(5, 3)
        st = shortcuts(np.array([3, 2, 1, 4, 2]), 8, old)
        pairs = np.array([[0, 2], [1, 4], [2, 3], [3, 4]])
        pred = choose(st, pairs, 8, "islands", np.array([7, 3, 2, 5]))
        np.testing.assert_array_equal(pred.prediction, [6, 3, 2, 5])

    def test_crossing_bounds(self):
        from phase2.experiments.bounds import Q, exp_neg, rows
        from decimal import Decimal, localcontext
        for j in (0, 1, 22, 39, 40):
            with localcontext(prec=128):
                mid = Q((-Decimal(j)/10).exp())
            self.assertLessEqual(exp_neg(Q(j, 10), False), mid)
            self.assertGreaterEqual(exp_neg(Q(j, 10), True), mid)
        report = rows()
        self.assertEqual(report[-1]["route"], "islands-together")
        self.assertGreater(Q(report[-1]["giant_low"]), Q(9, 10))
        self.assertLess(Q(report[-1]["giant_high"]), Q(91, 100))

    def test_limit(self):
        from math import exp
        for x in np.linspace(0, 1, 51):
            z = limit(x)
            b = (1-x)*(1-exp(-z/2))
            a = x*(1-exp(-4*(z-b)-b/2))
            self.assertAlmostEqual(a+b, z, places=12)
            y = limit(x, policy="common")
            self.assertAlmostEqual(y, (x+(1-x)/8)*(1-exp(-4*y)), places=12)
            self.assertLess(y, x if x else 1e-9)
            if x >= .5:
                self.assertLessEqual(y, z+1e-12)
            if x >= .9:
                self.assertGreater(z, .9)
        # Counterexample to the original assertion that x_local >= x_common.
        self.assertGreater(limit(.2, policy="common"), .09)
        self.assertEqual(limit(.2), 0.)
        for policy, stop in (("common", 52), ("safe", 17)):
            y = 1.
            for _ in range(stop):
                self.assertGreater(y, 0.)
                y = limit(y, policy=policy)
            self.assertEqual(y, 0.)
        self.assertAlmostEqual(limit(.93537116683768), .93537116683768)
        self.assertEqual(limit(0), 0.)
        self.assertGreater(limit(.9, degree=5., policy="common"), .9)
        self.assertEqual(limit(1, degree=0.), 0.)
        with self.assertRaises(ValueError):
            limit(1, degree=8.)
