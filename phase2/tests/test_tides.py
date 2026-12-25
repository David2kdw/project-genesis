from fractions import Fraction as Q
from unittest import TestCase

from phase2.models.tides import advance, theory, weather, Season


class Tides(TestCase):
    def test_day_before_recovery(self):
        state = (0, 0)
        # Both release. One hand sent to the second bay.
        y, state = advance(state, 2, (0, 1), 1, (0, 1))
        self.assertEqual((y, state), (4, (2, 0)))
        for seen, expect in (((), 2), ((0,), 1), ((1,), 1), ((0,), 0)):
            y, state = advance(state, 2, (), -1, seen)
            self.assertEqual((y, state), (1, (expect, 0)))
        self.assertEqual(advance(state, 2, (), -1, ())[0], 2)

    def test_comparing_the_same_annual_chances(self):
        for law in ("single", "common", "early"):
            for p in (Q(1, 5), Q(1, 10), Q(1, 10**6)):
                cases = weather(5, p, 3, law)
                self.assertEqual(sum(s.prob for s in cases), 1)
                for i in range(5):
                    self.assertEqual(sum(s.prob for s in cases if i in s.flooded), p)

    def test_exact_optima(self):
        p = Q(1, 7)
        for d in (Q(1, 2), Q(1, 1000)):
            for kind, m in (("single", 0), ("single", 1), ("single", 2),
                            ("single", 3), ("common", 1), ("early", 0)):
                cases = weather(3, p, max(m, 1), kind)
                system = Season(3, 2, d, cases, bool(m))
                values, _ = system.optimum()
                expected = theory(3, 2, p, d, m, kind == "early")[1]
                self.assertEqual(values[0], expected)
                # Each site's remaining inactive time counts the next
                # k occurrences at that site even if others see the same tides.
                self.assertLess(values[-1], values[0])
                for menus in system.choices:
                    for menu in menus:
                        self.assertEqual(len({sum(p for i, p in a.next_states)
                                              for a in menu}), 1)

    def test_single_bay_competes_with_never_guarding(self):
        # Disjoint conditions with no help, n=1. Value of an active
        # term when always releasing is a discounted renewal sum.
        for p in (Q(1), Q(1, 2), Q(1, 80)):
            d = Q(1, 5)
            # Wait 2 tides after a miss. Conditional continuation from
            # inactive uses two geometric waiting times.
            u = (1-d)*p/(1-(1-d)*(1-p))
            release = 2*d/(1-(1-d)*(1-p+p*u**2))
            v, _ = Season(1, 2, d, weather(1, p, 1, "single"), False).optimum()
            self.assertEqual(v, (max(1, release), u*max(1, release), u*u*max(1, release)))

    def test_information_timing_and_shared_tides(self):
        n, k, p, d = 3, 2, Q(1, 8), Q(1, 64)

        def solve(kind, m):
            return Season(n, k, d, weather(n, p, max(1, m), kind), bool(m)).optimum()[0][0]
        self.assertEqual(solve("single", 3), 6)
        self.assertEqual(solve("common", 3), 4)
        self.assertEqual(solve("single", 1), 4)
        self.assertEqual(solve("early", 0), Q(39, 8))
        self.assertEqual(solve("single", 0), 3)

    def test_long_and_short(self):
        for d in (Q(), Q(1, 10**8), Q(1, 1700)):
            p, n = Q(1, 10**6), 64
            k, raw = theory(n, 2, p, d, 0)
            protected = theory(n, 2, p, d, n)[1]
            self.assertEqual(protected, 128)
            if d == Q(1, 1700):
                self.assertGreater(raw, 127)
                # (490) for the final warm season.
                self.assertLessEqual((protected-raw)/128,
                                     n*p/(d+(1-d)*n*p))
            else:
                self.assertEqual(raw, 64)
                self.assertGreater(k, 1)

    def test_argument_ranges(self):
        with self.assertRaises(ValueError):
            weather(2, Q(3, 5), 1, "early")
        with self.assertRaises(ValueError):
            Season(2, 2, Q(), weather(2, Q(1, 3), 1, "common"), True)
