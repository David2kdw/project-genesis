"""Algebra, replay and feedback tests independent of archived outputs."""
import unittest
from math import exp

import numpy as np

from phase2.models.pulses import Store, adjust, pending_cycle, soft_clock


class TestPulses(unittest.TestCase):
    def setUp(self):
        self.s = Store()

    def test_parameter_domain(self):
        for a, B in [(0., 3.), (1., 3.), (.33, .9), (.33, np.inf)]:
            with self.assertRaises(ValueError):
                Store(a, B)
        for g in (-1., 0., np.inf):
            with self.assertRaises(ValueError):
                self.s.pulse(0., g)
        with self.assertRaises(ValueError):
            self.s.calendar((.2, 0., 2.))
        with self.assertRaises(ValueError):
            adjust(self.s, [0., 1.], 1., 2, .4)
        with self.assertRaises(ValueError):
            adjust(self.s, [0., .2], 1., 2, .4, rule="unknown")

    def test_quantities_and_two_implementations(self):
        s = self.s
        r = np.random.default_rng(831)
        times = r.uniform(.02, 5., 2000)
        qs = r.uniform(0., s.B, len(times))
        outcomes = s.response(qs, times)
        np.testing.assert_allclose(outcomes, [s.pulse(q, t)[0] for q, t in zip(qs, times)])
        for w in (0., .001, .05, .1):
            y = s.response(qs, times, w)
            self.assertTrue((y >= 0.).all() and (y <= s.B).all())
            self.assertTrue(((y - qs * np.exp(-times)) <= s.B).all())
            self.assertTrue((s.response(s.B, times, w) + 1e-12 >= y).all())

    def test_passive_peak_directly(self):
        s = self.s
        r = np.random.default_rng(831)
        for k in range(2, 16):
            g = r.uniform(.02, 2.5, k)
            c = s.calendar(g)
            # Sum the infinite tail from every phase, grouping by periods.
            peaks = []
            for i in range(k):
                lags = np.r_[0., np.cumsum(np.roll(g, -i)[::-1][:-1])]
                peaks.append(s.a * sum(np.exp(-lags)) / (1-exp(-sum(g))))
            self.assertAlmostEqual(c.peak, max(peaks), 11)
            z = s.calendar([sum(g)/k]*k)
            self.assertGreater(c.peak, z.peak)
            self.assertLess(c.slack, z.slack)
            self.assertLess(c.harvest_bound, z.harvest_bound)
            self.assertAlmostEqual(z.peak, s.cold_equal(sum(g)/k), 11)
            track = s.trace(np.cumsum(np.tile(g, 80)))
            self.assertEqual(any(q == s.B for q in track), c.starts)

    def test_shifting_one_date(self):
        s, p = self.s, 2.
        c = s.cold_equal(p)
        for delay in np.arange(.0005, p, .002):
            for start in (0., c, s.B):
                first, second = s.trace([p + delay, 2 * p], start)
                expected_low = delay < s.delay_to_start(p, start)
                if start == s.B:
                    expected_low &= delay > s.G - p
                self.assertEqual(second < 1., expected_low)
                self.assertEqual(first == s.B, start == s.B and delay <= s.G - p)

    def test_only_small_gap_permits_start(self):
        s = self.s
        self.assertFalse(s.calendar([s.h + .0001]*4).starts)
        self.assertTrue(s.calendar([s.pair_gap - .001, 100., 100.]).starts)

    def test_cost_of_one_pair(self):
        s = self.s
        p, short = 2., .2
        lim = s.B * (exp(-short) - (1 + p - short)*exp(-p))
        for k in [3, 8, 128, 1024]:
            g = [short] + [(p*k-short)/(k-1)]*(k-1)
            c = s.calendar(g)
            self.assertTrue(c.starts and c.sustains)
            diff = s.calendar([p]*k).harvest_bound - c.harvest_bound
            self.assertGreater(diff, lim)
            self.assertLess(diff - lim, 2. / (k-1))


class TestFeedback(unittest.TestCase):
    def test_resets_and_timelines(self):
        s = Store()
        base = adjust(s, [0., .2, 3.1], 6., 200, .4)
        self.assertAlmostEqual(base[-1].time - base[-2].time, 2., 8)
        self.assertFalse(base[0].opened)
        self.assertTrue(all(x.opened for x in base[1:]))
        for k in range(10):
            path = adjust(s, [0., .2, 3.1], 6., 200, .4, k)
            self.assertEqual(path[:k+1], base[:k+1])
            cal = s.calendar(pending_cycle(base[k], 6.))
            self.assertEqual(cal.starts, k < 3)
            self.assertEqual(sum(x.opened for x in path[-30:]),
                             30 if k < 2 else (20 if k == 2 else 0))
            if k == 2:
                gaps = np.diff([e.time for e in path[-10:]])
                np.testing.assert_allclose(sorted(gaps), [0.2]*3+[2.]*3+[3.8]*3, atol=1e-9)

    def test_inhibitory_update(self):
        s = Store()
        for gain in (.05, .1, .4, .8, .95):
            for k in (3, 4, 9):
                first = [0.] + [.2 + (i-1) * (k*2.-.2)/(k-1) for i in range(1, k)]
                evs = adjust(s, first, k*2., 300, gain)
                gap = np.diff([e.time for e in evs])
                self.assertLessEqual(gap.max(), s.G)
                self.assertTrue(all(e.opened for e in evs[1:]))
                np.testing.assert_allclose(gap[k+2:], (1-gain)*gap[2:-k] + gain*gap[1:-k-1],
                                           atol=1e-11)

    def test_repairs_and_control(self):
        for gain, expect in ((.4, [20, 0, 30]), (.5, [20, 30, 30]), (0., [20]*3)):
            for repairs in range(3):
                path = adjust(Store(), (3.8, 4., 6.), 6., 90, gain, previous=(0., 8., 1.),
                              extra={3*j:.25 for j in range(repairs)})
                self.assertEqual(sum(e.opened for e in path[-30:]), expect[repairs])
                if gain == .4 and repairs:
                    np.testing.assert_allclose(np.diff([e.time for e in path[2:6]]),
                                               [3.08, 1.64, 1.28])

    def test_phase_solver_vs_absolute_dates(self):
        for w in (.03, .05):
            r = soft_clock(w, 10000)
            self.assertTrue(r.close)
            path = adjust(Store(), (3.8, 4., 6.), 6., r.steps, .4,
                          previous=(0., 8., 1.), width=w)
            e = path[-1]
            phase = np.array((e.time,)+e.pending) - 2.*np.arange(4)
            self.assertAlmostEqual(r.spread, np.ptp(phase), 9)
            self.assertEqual(r.first_open, next(e.i+1 for e in path[::3] if e.opened))
            self.assertAlmostEqual(r.tail_opening, sum(e.opening for e in path[-30:])/30, 11)


if __name__ == "__main__":
    unittest.main()
