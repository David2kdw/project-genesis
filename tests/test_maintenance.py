import unittest
from dataclasses import replace
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import brentq

from genesis.conventions import Binary, Convention, critical_local, fluid, moments
from genesis.maintenance import Root, minimum, states, crossing_density, reconstruct, jacobian


class StationaryTest(unittest.TestCase):
    def test_small_retention_contracts(self):
        h = Q(6, 1000)*Q(937935, 1000000)
        c = (1-h)/(Q(1178, 1000)-h)
        tau = 6/(6+994*c)
        k, v = Q(342, 836), Q(994, 1000)
        def signal(d):
            return min(1, (d+h)/(1-h))
        prev = 1
        for up in map(Q, ('.5559', '.4784', '.4664')):
            delta = k*tau/(1-k*(1-tau)*signal(prev))
            self.assertGreater(up, v*(up+delta)/(1+up*delta))
            prev = up
        self.assertLess((1-tau)*signal(prev)+tau, Q('.4785'))
        self.assertLess(Q('.836')+Q('.342')*Q('.4785'), 1)

    def test_reconstruction_off_equilibrium(self):
        rng = np.random.default_rng(11)
        for _ in range(40):
            r = Convention(local=rng.uniform(), change=rng.uniform())
            z = rng.dirichlet(np.full(12, .01)).reshape(r.size)*rng.uniform(.8, 1)
            np.testing.assert_allclose(reconstruct(r, moments(z)), fluid(r, z).census,
                                       atol=1.e-14, rtol=0.)

    def test_physical_branches(self):
        for error in (1.e-6, .0003, .003, .01, .02):
            r = Convention(change=error)
            lo, hi = minimum(r), critical_local(r)
            self.assertTrue(0 < lo < .2 < hi < .75)
            for x, expected in [(lo*.9, []), (lo, ["edge"]),
                                (lo*1.01, ["full", "lower"]),
                                ((lo+hi)/2, ["full", "lower"]),
                                (hi-1.e-6, ["full", "lower"]), (hi, ["full", "line"]),
                                (hi+.001, ["full", "balanced"]), (1., ["full", "balanced"])]:
                rule = replace(r, local=x)
                ans = list(states(rule, .73))
                self.assertEqual(expected, [s for s, _, _ in ans])
                for name, root, y in ans:
                    for sign in ((1, -1) if y[4] else (0,)):
                        vals = root.moments(sign)
                        z = reconstruct(rule, vals)
                        self.assertGreaterEqual(z.min(), -5.e-14)
                        np.testing.assert_allclose(moments(z), vals, rtol=0, atol=1.e-13)
                        np.testing.assert_allclose(fluid(rule, z).census, z, rtol=0, atol=1.e-13)
                        self.assertAlmostEqual(root.c, fluid(rule, z).served, places=12)
                    if name not in ("line", "edge"):
                        jac = jacobian(root.op, y)
                        self.assertEqual(1 if name == "full" else -1,
                                         np.linalg.slogdet(np.eye(8)-jac)[0])
                        self.assertEqual(name == "full", max(abs(np.linalg.eigvals(jac))) < 1)

    def test_boundary_from_two_equations(self):
        r = Convention()
        self.assertAlmostEqual(minimum(r), .013998779330044, places=13)
        # Separately solve the unscaled equation in the accepted fraction c.
        for x in (.014, .02, .1, .55, .62, 1.):
            rule = replace(r, local=x)
            op = Binary.given(rule)
            def fixed(c):
                a, b = op.h+c*op.pool[0], op.j+c*op.pool[1]
                return Root.trial(op, t=(1-a)/b)
            limit = (1-x*.937935)/(1.178-x*.937935)
            c = brentq(lambda choice: fixed(choice).residual, limit, 1.)
            branch, root, y = next(states(rule))
            self.assertAlmostEqual(root.c, c, places=11)
            point = fixed(c)
            amp = (point.f/op.nu-point.H)/(point.xi*point.Q)
            self.assertAlmostEqual(y[4]**2, amp, places=10)

    def test_derivative_agrees_with_finite_differences(self):
        for x in (.018, .07, .57, .602, .613, 1.):
            for branch, root, y in states(Convention(local=x)):
                op = root.op
                exact = jacobian(op, y)
                for h in [1.e-6, 5.e-7]:
                    alt = np.stack([(op.step(y+d)-op.step(y-d))/(2*h)
                                    for d in h*np.eye(8)]).T
                    np.testing.assert_allclose(alt, exact, rtol=0., atol=5.e-9)
                if branch == "balanced":
                    np.testing.assert_allclose(exact[4:, 4:], op.odd(y), atol=1.e-13)

    def test_crossing_of_balanced_family(self):
        for e in (1.e-6, .003, .02):
            r = Convention(change=e)
            at = crossing_density(r)
            self.assertTrue(0 < at < .08)
            for n in [at/2, at, 2*at, 1.]:
                rule = replace(r, local=critical_local(r))
                _, root, y = list(states(rule, n))[-1]
                pf = np.linalg.eigvals(root.op.odd(y)).real.max()
                if at == n:
                    self.assertAlmostEqual(pf, 1., places=12)
                else:
                    self.assertEqual(pf < 1., n < at)
                np.testing.assert_allclose(root.op.step(y), y, atol=1.e-13)
                if n == 1.:
                    with self.assertRaises(ValueError):
                        jacobian(root.op, y)
                    np.testing.assert_allclose(jacobian(root.op, y, True)[4:, 4:],
                                               jacobian(root.op, y, False)[4:, 4:])

    def test_avoid_extrapolating_stationary_certificate(self):
        for r in [Convention(change=0.), Convention(same=.97), Convention(change=.025),
                  Convention(d=3)]:
            with self.assertRaises(ValueError):
                list(states(r))
        with self.assertRaises(ValueError):
            Root.trial(Binary.given(Convention())).moments()
