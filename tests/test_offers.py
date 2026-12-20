from dataclasses import replace
import unittest

import numpy as np
from mpmath import mp

from experiments.convention_counts import continuation
from experiments.offer_proof import margins
from genesis.conventions import Binary, Convention, critical_local, moments, fluid, dilute
from genesis.offers import (Score, acceptance, census_update, critical_loss, fluid_history,
                            update)


class OfferTest(unittest.TestCase):
    def test_load_bounds(self):
        for p in np.r_[0., np.geomspace(1.e-14,1.e4,96)]:
            c = acceptance(p,"collision")
            self.assertLessEqual(1/(1+p),c+1.e-15)
            self.assertLessEqual(c,1/(1+.5*p)+1.e-15)
            self.assertLessEqual(c,acceptance(p,"matching")+1.e-15)
        self.assertAlmostEqual((1-acceptance(1.e-7,"collision"))/1.e-7,.5,places=6)
        with self.assertRaises(ValueError):
            acceptance(-1,"collision")

    def test_uncollapsed_equations(self):
        rng = np.random.default_rng(211)
        for local in (0,.32,.65,1):
            rule = Convention(local=local)
            for _ in range(9):
                z = (rng.dirichlet(np.full(12,.3))*rng.uniform(.1,1)).reshape(rule.size)
                np.testing.assert_allclose(census_update(rule,z,"matching"),fluid(rule,z).census)
                for mode in ("matching","collision","reciprocal"):
                    actual = census_update(rule,z,mode)
                    projected = update(Binary.given(rule),moments(z),mode)
                    np.testing.assert_allclose(moments(actual),projected,atol=1.e-14)
                    mixed = census_update(rule,z,mode,shuffle=True)
                    np.testing.assert_allclose(mixed.sum(axis=2),actual.sum(axis=2))
                    np.testing.assert_allclose(mixed.sum(axis=(0,1)),actual.sum(axis=(0,1)))
                    self.assertEqual(np.linalg.matrix_rank(mixed.reshape((4,3))),1)

    def test_count_collision_mean(self):
        z = np.arange(1.,13).reshape(2,2,3)
        K = 2*int(z.sum())*80
        x = np.broadcast_to(z.astype(int)*80,(3000,2,2,3))
        r = Convention()
        batch = continuation(np.random.default_rng(8505),r,K,x,[1],
                             placement="collision")[:,0].astype(float)/K
        target = census_update(r,x[0]/K)
        self.assertTrue(np.all(abs(batch.mean(axis=0)-target) <
                               4.5*batch.std(axis=0)/len(batch)**.5+2.e-5))

    def test_perron_score(self):
        for e in (1.e-5,.003,.02):
            r = Convention(change=e)
            at = replace(r,local=critical_local(r))
            weights = Score.given(at)
            left = np.array([weights.linear(moments(x.reshape(2,2,3))) for x in np.eye(12)])
            self.assertGreater(left.min(),0.)
            np.testing.assert_allclose(dilute(at)@left,left,rtol=0.,atol=3.e-15)
            self.assertAlmostEqual(critical_loss(at),.5*critical_loss(r,"reciprocal"))
            for start in ("opposed","fair","aligned"):
                for mode in ("collision","reciprocal"):
                    traj = fluid_history(at,mode,start)
                    obs = [weights.value(next(traj)) for _ in range(300)]
                    self.assertLess(np.max(np.diff(obs)),0)

    def test_small_projection_high_precision(self):
        # Near-zero weights lose relative accuracy when evaluated as sums
        # of O(1) signed terms in binary64. Cross-check all four signs.
        with mp.workdps(64):
            a,b,h,j,e = map(mp.mpf, (".836",".342",".70965",".228285",".00001"))
            v=1-2*e
            t0=(1-a)/b
            d0=v*v*b/(1-v*v*a)
            loc=mp.sqrt(t0/(v*v*(h+j*t0)*(h*d0+j)))
            delta=(1-a)/(v*loc*h)
            alpha=b+v*loc*j*delta
            beta=v*loc*h*alpha/(1-v*v*a)
            rule=Convention(change=1.e-5)
            score=Score.given(replace(rule,local=critical_local(rule)))
            for x in (1,-1):
                for y in (1,0,-1):
                    p=1+alpha*y+x*(beta+delta*y)
                    raw=(a+b*y)*(1+v*v*beta*x)+v*loc*(h+j*y)*(alpha*x+delta)
                    self.assertLess(abs(raw-p),mp.mpf("1.e-60"))
                    self.assertLess(abs(score.linear((1,y,x,x*y))-p),mp.mpf("2.e-15"))

    def test_long_tail(self):
        r = Convention()
        at = replace(r,local=critical_local(r))
        with self.assertRaises(ValueError):
            critical_loss(r,"matching")
        for mode in ("collision","reciprocal"):
            h = fluid_history(at,mode)
            i = 60000
            for _ in range(i):
                next(h)
            self.assertLess(abs(i*next(h)[0]*critical_loss(at,mode)-1),.002)

    def test_exact_margins(self):
        rows = list(margins())
        self.assertEqual(sum(row["count"] for row in rows),9504)
        self.assertGreater(min(row["decimal"] for row in rows),1.6e-5)
