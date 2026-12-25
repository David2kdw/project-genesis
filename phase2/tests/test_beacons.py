from fractions import Fraction as Q
from itertools import product
from unittest import TestCase

from phase2.models.beacons import (
    Coast, OPEN, WAIT, DARK, BRIGHT, THRESHOLD, accuracy, equilibria, payoffs,
)


class BeaconTests(TestCase):
    def setUp(self):
        self.no_false = Coast(64, Q(9, 10), Q(), Q(1, 20))
        self.middle = Coast(64, Q(9, 10), Q(1, 25), Q(1, 20))
        self.high = Coast(64, Q(9, 10), Q(2, 25), Q(1, 20))

    def test_both_delays(self):
        self.assertEqual([accuracy(key) for key in ((), (0,), (1,), (0, 1))],
                         [Q(1, 16), Q(1, 8), Q(1, 8), 1])

    def test_at_indifference(self):
        c = Coast(2, Q(1, 3), Q(), Q(1, 7))
        self.assertEqual(c.with_relay(Q(1)), THRESHOLD)
        self.assertEqual(set(equilibria(c)), {(WAIT, BRIGHT), (OPEN, OPEN)})
        self.assertEqual(payoffs(c, (OPEN, BRIGHT))[0], 0)
        c = Coast(2, Q(9, 10), Q(6, 95), Q(1, 20))
        self.assertEqual(c.evidence(c.short)[1], THRESHOLD)
        self.assertEqual(set(equilibria(c)), {(WAIT, WAIT), (OPEN, OPEN)})

    def test_census(self):
        for r, f, s, h in ((5, 0, 1, 0), (9, 2, 1, 0), (6, 1, 2, 1)):
            c = Coast(4, Q(r, 10), Q(f, 10), Q(s, 10), Q(h, 10))
            brute = set(equilibria(c))
            stable = {p for p in product((WAIT, OPEN), *([range(4)]*3))
                      if c.update(p) == p}
            self.assertTrue(stable <= brute)
            self.assertIn(c.prediction(), stable)
            self.assertTrue(all(DARK not in p for p in brute))
            self.assertEqual(c.prediction(), c.least()[0])

    def test_costly_lessons(self):
        a, b = (OPEN,)*3, (WAIT, OPEN, OPEN)
        c = Coast(3, Q(9, 10), Q(2, 25), Q(1, 20))
        self.assertEqual(payoffs(c, a), (c.cautious,)*3)
        self.assertEqual(payoffs(c, b),
                         (0, c.cautious*(7*c.short-3)/4, c.cautious))

    def test_first_intervention(self):
        c = Coast(10, Q(9, 10), Q(), Q(1, 20))
        relay = (WAIT,)+(BRIGHT,)*9
        self.assertLess(c.rates(relay)[-1], THRESHOLD)
        self.assertGreater(c.rates(relay, True)[-1], THRESHOLD)
        self.assertEqual(c.least(True)[0], relay)
        self.assertEqual(c.least()[0], (OPEN,)*10)

    def test_garbling_and_reversal(self):
        for lo, hi in ((self.no_false, self.middle), (self.middle, self.high)):
            mix = (hi.false-lo.false)/(lo.hit-lo.false)
            self.assertTrue(0 < mix < 1)
            self.assertEqual(tuple((1-mix)*p+mix*lo.hit for p in (lo.false, lo.hit)),
                             (hi.false, hi.hit))
        for h in (Q(), Q(1, 100)):
            for c, pred in ((self.no_false, (WAIT,)+(BRIGHT,)*63),
                            (self.middle, (OPEN,)*64), (self.high, (WAIT,)*64)):
                case = Coast(c.n, c.hit, c.false, c.short, h)
                self.assertEqual(case.least()[0], pred)
                self.assertEqual(case.prediction(), pred)
                self.assertEqual(case.update((OPEN,)*64), (OPEN,)*64)
        self.assertEqual(self.middle.least()[1], 34)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            Coast(10, Q(1, 2), Q(3, 4), Q(1, 20))
        with self.assertRaises(ValueError):
            Coast(10, Q(1, 2), Q(), Q())
        with self.assertRaises(ValueError):
            Coast(10, Q(9, 10), Q(), Q(1, 20), Q(1, 2)).prediction()
        with self.assertRaises(ValueError):
            self.middle.rates((OPEN,)*10)
