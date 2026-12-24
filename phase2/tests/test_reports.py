"""Checks of the physical-time calculation and its independent event simulator."""
import unittest
from math import exp

import numpy as np

from phase2.experiments.reports import jump_loss, simulate
from phase2.models.reports import Alerts, Setting


def by_hand(s, t_list, flags, n):
    """Directly advance through every gap. One report per observed incident."""
    t, q, total = 0., s.store.B, 0.
    shift = False
    for _ in range(n):
        report = False
        for dt in ((s.big, s.s) if shift else (s.p, s.p)):
            nxt = t+dt
            for j in np.argsort(t_list):
                if t <= t_list[j] < nxt:
                    total += q*(1. - exp(-(t_list[j] - t)))
                    q = 0.
                    report = report or flags[j]
                    t = t_list[j]
            total += q*(1. - exp(-(nxt-t)))
            y = q*exp(-(nxt-t))+s.store.a
            q = s.store.B if y >= 1 else y
            t = nxt
        shift = report
    return 1.-total/(2*n*s.ideal)


class TestReports(unittest.TestCase):
    def test_fast_replay(self):
        s = Setting(.02)
        g = np.random.default_rng(3287)
        for n in [1, 8, 70]:
            for shocks in [0, 1, 3, 8, 25, 90]:
                times = g.uniform(0., 2*n*s.p, shocks)
                marks = g.random(shocks) > .15
                self.assertAlmostEqual(jump_loss(s, times, marks, n),
                                       by_hand(s, times, marks, n), 11)

    def test_one_gap(self):
        s, v = Setting(.02), .2
        k = np.random.default_rng(7921)
        for length in [s.p, s.big, s.s]:
            op = s.gap(length, v)
            for q0 in (8., .85, .6):
                low = q0 < 1.
                x = np.array([not low, low, q0 if low else 0.])
                z = exp(-length*v)
                q = s.store.pulse(q0, length)[0]
                ref = [z * (q == 8.), 1. - z * (q == 8.), .6*(1-z)+z*q*(q < 1.)]
                np.testing.assert_allclose(op.T @ x, ref, atol=1.e-12)
                t = np.minimum(k.exponential(1./v, 70_000), length)
                est = 1. - q0*np.mean(1.-np.exp(-t))/s.ideal
                self.assertLess(abs(op.loss @ x - est), .006)

    def test_three_methods_for_a_finite_horizon(self):
        s = Setting(.03)
        for t, m, backup in [(0., .15, None), (1., .2, 6), (5., 0., None), (0., 1., 4)]:
            op = Alerts(s, m, t)
            steps = (backup or 1)*12
            exact = op.period(backup).repeat(12).finite()
            sim, se = simulate(s, "reports", m, t, backup, steps, 20_000,
                               np.random.default_rng(9105))
            self.assertLess(abs(exact-sim), 5*se)
            base = op.epoch()
            if backup:
                base = op.epoch(True).then(base.repeat(backup-1))
            full = base
            for _ in range(11):
                full = full.then(base)
            self.assertAlmostEqual(full.finite(), exact, 11)

    def test_stationarity(self):
        for rho in (.1, .001):
            s = Setting(rho)
            for op in (s.scheduled(4), s.fresh(0.), s.fresh(.5),
                       Alerts(s, .1).period(), Alerts(s, .03, 5.).period(7)):
                loss, x = op.stationary()
                self.assertTrue((x[2::3]+1.e-10 >= s.store.a * x[1::3]).all())
                # The final state should be stationary. The average from day
                # one still contains the initial all-high transient.
                final = op.repeat(500_000).T[:, 0]
                np.testing.assert_allclose(x, final, atol=2.e-10)
                self.assertAlmostEqual(loss, op.loss @ final / op.pulses, 8)
                np.testing.assert_allclose(op.mass @ op.T, op.mass, atol=2e-12)
                self.assertGreater(loss, 0.)
                self.assertLess(loss, 1.)

    def test_independent_alarms_and_state(self):
        # If the first gap of a normal pair fails, an ordinary second gap can't
        # revive it. In a repair pair only the last short gap needs to survive.
        for m in (0., .5, .99, 1.):
            s = Setting(.005)
            fail = -np.expm1(-2*s.rho)
            recover = (1-m)*exp(-s.s*s.rho/s.p)
            self.assertAlmostEqual(s.fresh(m).stationary()[1][1], fail/(fail+recover), 11)
        s = Setting(.003)
        self.assertAlmostEqual(s.scheduled(16).stationary()[0],
                               Alerts(s, 1.).period(16).stationary()[0], 12)
        self.assertAlmostEqual(s.scheduled(1).stationary()[0],
                               Alerts(s, .2).period(1).stationary()[0], 12)

    def test_silent_loss_limit(self):
        s = Setting(1.e-7)
        for m in (.05, .1, .5, .9, 1.):
            loss, _ = Alerts(s, m).period().stationary()
            self.assertLess(abs(loss - m*(1-s.store.a/s.ideal)), 1.e-6)
        self.assertLess(s.fresh(.1).stationary()[0], 3.e-7)

    def test_bounds_and_parameters(self):
        for rho in [-1, 0., np.nan, np.inf]:
            with self.assertRaises(ValueError):
                Setting(rho)
        s = Setting(.01)
        with self.assertRaises(ValueError):
            s.gap(.8, .2)
        with self.assertRaises(ValueError):
            s.fresh(1.1)
        with self.assertRaises(ValueError):
            s.scheduled(0)
        with self.assertRaises(ValueError):
            Alerts(s, .1, -1.)
        for d in (0., 1., 4., 4.1, 30.):
            a = Alerts(s, .4, d)
            self.assertGreaterEqual(2*s.p*a.L*(a.depth-1), d)


if __name__ == "__main__":
    unittest.main()
