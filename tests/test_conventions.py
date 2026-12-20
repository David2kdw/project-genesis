import unittest
from dataclasses import replace
from fractions import Fraction

import numpy as np

from genesis.conventions import Binary, Convention, critical_local, dilute, fluid, moments
from genesis.formation import binary_steps, entry_by, projected, reflect
from genesis.marks import MarkHistory, SiteRule
from experiments.convention_bound import check_path, box_certificate, probability, tickets, STATES
from experiments.convention_exact import law, founder_law


class CensusTest(unittest.TestCase):
    def test_permutation_work(self):
        for d in (2, 3, 5):
            rule = Convention(d=d)
            for w, r in np.ndindex(d, d):
                seen = {((x+w)%d, (x-m+r)%d) for x, m in np.ndindex(d, d)}
                self.assertEqual(len(seen), d*d)
            p = rule.attempts()
            np.testing.assert_allclose(p.sum(axis=2), 1.)
            np.testing.assert_allclose(p @ [-1,0,1], rule.reset*(rule.high-rule.setting))
            # Exponential work moment is 1 under uniform input.
            np.testing.assert_allclose(p[:,d] @ np.exp(rule.unit*np.array([-1,0,1])), 1.)

    def test_ledger(self):
        rule = Convention()
        home, pool = rule.shares()
        for s in STATES:
            w,r,k = s
            self.assertAlmostEqual(float(probability(s)), rule.high[r,k])
            h,p = tickets(s)
            self.assertAlmostEqual(home[r,k], float(h))
            self.assertAlmostEqual(pool[r,k], float(p))
        for d in (2, 3, 9):
            r = Convention(d=d)
            h,p = r.shares()
            np.testing.assert_allclose(h+p, r.success*(1+r.reset*(r.high-r.setting)))

    def test_full_vs_eight_moments(self):
        rng = np.random.default_rng(9842)
        for _ in range(120):
            rule = Convention(same=rng.uniform(.2,1), reset=rng.random(), setting=rng.uniform(.51,.98),
                              success=rng.random(), change=rng.random(), local=rng.random())
            z = rng.dirichlet(np.ones(12)).reshape(rule.size)*rng.random()
            reduced = Binary.given(rule).step(moments(z))
            exact = fluid(rule,z)
            np.testing.assert_allclose(moments(exact.census), reduced, atol=1.e-14)
            np.testing.assert_allclose(fluid(rule,reflect(z)).census,reflect(exact.census),atol=1.e-14)
            self.assertAlmostEqual(reduced[0], min(1, exact.viable))

    def test_no_room_no_tickets(self):
        for rule in (Convention(local=1., success=1., reset=0.), Convention(local=0.,success=0.)):
            x = fluid(rule, rule.founders())
            self.assertTrue(np.isfinite(x.census).all())
            self.assertAlmostEqual(x.census.sum(), rule.success)
            zero = fluid(rule, rule.founders(density=0.))
            self.assertEqual(zero.census.sum(), 0.)

    def test_dilute_radius(self):
        for local in (.045,.5,.6,.7,1.):
            rule = Convention(local=local)
            op = Binary.given(rule)
            rho, _ = op.balanced()
            mat = dilute(rule)
            self.assertAlmostEqual(rho, np.linalg.eigvals(mat).real.max(),places=11)
            np.testing.assert_allclose(mat.sum(1).reshape(rule.size)[0],sum(rule.shares()))

    def test_threshold(self):
        r = Convention()
        self.assertAlmostEqual(critical_local(r), .6073238274980888)
        at = replace(r,local=critical_local(r))
        rho, y = Binary.given(at).balanced()
        self.assertAlmostEqual(rho, 1.)
        p = Binary.given(at)
        np.testing.assert_allclose(p.step(np.r_[y,np.zeros(4)])[:4], y, atol=1.e-12)
        z = Binary.given(r)
        self.assertLess(z.balanced()[0],1)
        x = np.eye(8)[0]
        for _ in range(500):
            x = z.step(x)
            self.assertGreater(x[0],0.)
            self.assertEqual(z.fraction(*x[:2]),1.)

    def test_odd(self):
        for local in (.12, .6, .95):
            op = Binary.given(Convention(local=local))
            for even in [np.array([.4,.2,.25,.17]), np.array([1.,.8,.7,.8])]:
                m = op.odd(even)
                for i in range(4):
                    y = op.step(np.r_[even, 1.e-5*np.eye(4)[i]])
                    np.testing.assert_allclose(y[4:]*1.e5,m[:,i],atol=1.e-13)

    def test_entry(self):
        for local in (.25, .58, .85):
            r = Convention(local=local)
            op = Binary.given(r)
            bias = np.array([.5,.01,.8,-.9,-.02,.05])
            xs = [r.founders(e) for e in bias]
            hit = np.zeros(len(bias), bool)
            for full, y in binary_steps(op,bias,24):
                for i in range(len(bias)):
                    out = fluid(r,xs[i])
                    xs[i] = out.census
                    np.testing.assert_allclose(moments(xs[i]), y[:,i], atol=1.e-11)
                    if out.viable >= 1 and max(xs[i][0,0,0],xs[i][1,1,1]) >= .56:
                        hit[i] = True
            np.testing.assert_array_equal(entry_by(op,bias,24,.56), hit)

    def test_projection(self):
        for t, y, gain, cov, var in projected(Convention(), 40):
            if t == 0:
                self.assertAlmostEqual(var[0],.5)
            self.assertTrue(np.all(var>=-1.e-12))
            self.assertGreater(np.linalg.eigvalsh(cov).min(),-1.e-12)
            np.testing.assert_allclose(y[4:], 0., atol=1.e-14)
            self.assertGreater(gain[0],0.)

    def test_tiny(self):
        for n, mean in [(1,7.011499445967809),(2,17.351476940777033)]:
            states, p = law(Convention(),n)
            pi = founder_law(states,n)
            np.testing.assert_allclose(p.sum(1),1.)
            lifetime = np.linalg.solve(np.eye(len(p)-1)-p[1:,1:],np.ones(len(p)-1))
            self.assertAlmostEqual(pi[1:]@lifetime,mean)

    def test_inward(self):
        for row in box_certificate():
            self.assertGreater(Fraction(row["inward"]),Fraction(19,10000))
        path = list(check_path())
        self.assertEqual(path[580]["full"],1)
        self.assertEqual(path[579]["full"],0)
        self.assertEqual(path[600]["upper_000"][:6],"0.9760")
