import csv
from fractions import Fraction
from math import hypot
import unittest

import numpy as np
from scipy.optimize import brentq

from phase2.experiments.visitors import OUT, SCALE, comparisons, integer_schedule
from phase2.models.visitors import (correct, leg, needed, reach, reply, stop_for, trace,
                                    width)


class VisitTests(unittest.TestCase):
    def test_assisted_thresholds(self):
        self.assertEqual(needed(96, 120), 63)
        self.assertEqual(correct(96, 120, 32), 4**8 * 5**24/2**96)
        self.assertEqual(correct(96, 120, 36), 4**24 * 5**12/2**96)
        self.assertLess(correct(96, 120, 62), 1)
        self.assertEqual(correct(96, 120, 63), 1)
        # Force all 2**d leaves to be distinguishable with d probes.
        for d in range(1, 26):
            self.assertEqual(needed(d, d), d)
            self.assertLess(correct(d, d, d-1), 1.)

    def test_one_flyby(self):
        rng = np.random.default_rng(5267)
        for _ in range(500):
            v, b, s, wait, dwell = rng.uniform([0, 0, -30, 0, 0], [.9, 2., 30, .2, 15])
            def cone(t):
                return t-s-hypot(b, v*max(0, abs(t)-dwell/2))
            t = brentq(cone, s, 500)
            self.assertAlmostEqual(reply(s, v, b, wait, dwell), max(s+wait, 2*t-s),
                                   places=10)

    def test_symmetric_duration(self):
        rng = np.random.default_rng(52185)
        for _ in range(200):
            v, b, wait, dwell = rng.uniform([0, 0, 0, 0], [.32, 1., .2, 3.])
            r = int(rng.integers(1, 16))
            T = width(r, v, b, wait, dwell)
            for shift in (0., -.1, .1):
                s = -T/2+shift
                u = s
                for _ in range(r):
                    u = reply(u, v, b, wait, dwell)
                self.assertGreaterEqual(u-s, T-1e-7)
                if not shift:
                    self.assertAlmostEqual((u-s)/T, 1., places=8)
            self.assertAlmostEqual(reach(r, v, width(r, v, b, 0.)), b, places=11)

    def test_fraction_boundary(self):
        for rounds in (36, 37, 63, 96):
            u = Fraction(1, 1000) if rounds % 2 else 0
            for _ in range(rounds//2):
                u = max(Fraction(5, 3)*u, u+Fraction(1, 500))
            self.assertAlmostEqual(float(2*u)/width(rounds, .25, 0., .002), 1.)
            self.assertEqual(rounds <= 36, 2*u <= 32)
        stop = stop_for(63, .25, 0., .002, 32.)
        for delta in (-1e-7, 1e-7):
            traveled = lambda t: .25*max(abs(t)-(stop+delta)/2, 0)
            count = len(list(trace(traveled, -16, 16, .002)))
            self.assertEqual(count, 62 if delta < 0 else 63)

    def test_whole_cube(self):
        with (OUT/"brake.csv").open() as f:
            rows = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]
        self.assertEqual(rows, list(integer_schedule()))
        self.assertEqual(len(rows), 65)
        self.assertEqual(leg(.25, .5), 4.5)
        self.assertEqual(7*leg(.25, .5)+2*.25, 32.)
        path = np.asarray([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                           [0, 1, 1], [1, 1, 1], [1, 0, 1], [0, 0, 1]])
        self.assertEqual(len(np.unique(path, axis=0)), 8)
        np.testing.assert_array_equal(np.linalg.norm(np.diff(path, axis=0), axis=1), 1.)
        start = -SCALE//4
        for row in rows:
            self.assertEqual(start, row["send"])
            t = Fraction(row["turn"], SCALE)
            d = t*t/4+Fraction(1, 2000)
            self.assertGreaterEqual(t-Fraction(row["send"], SCALE), d)
            self.assertGreaterEqual(Fraction(row["home"], SCALE)-t, d)
            self.assertEqual(Fraction(row["act"]-row["home"], SCALE), Fraction(1, 500))
            start = row["act"]
        self.assertLessEqual(start, SCALE//4)
        self.assertEqual(rows[62]["act"], 1835196)

    def test_more_questions(self):
        for p, answers in ((1, [23, 19]), (2, [118, 91]), (3, [210, 168])):
            for mode, n in zip(("overlap", "after"), answers):
                times = list(trace(lambda t: .125/p*abs(2*t)**p, -.5, .5, .002, mode=mode))
                self.assertEqual(len(times), n)
                for s, t, light, u in times:
                    self.assertAlmostEqual(t-s, light-t)
                    self.assertLessEqual(.002, u-s+1e-12)

    def test_constructions_in_bounds(self):
        for r in comparisons():
            self.assertLessEqual(r["fixed_block"], r["fixed_bound"])
            self.assertLessEqual(max(r["fixed_block"], r["sweep"]), r["mobile_bound"])
            if r["sweep"]:
                self.assertLessEqual(r["sweep"]*r["r"]*r["delay"]+(r["sweep"]-1)/r["speed"],
                                     r["T"]+1e-10)
