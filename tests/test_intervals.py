import unittest
from itertools import combinations,product
from math import exp,log

import numpy as np

from genesis.intervals import (combine,coverage,difference,forward,identify,inverse,
                               log_void,marked,matrices,overlaps,rival)
from genesis.triples import confidence,fit,variances

X = np.array([[.25,.1,.5],[0,.14,.18],[0,0,.04]])
Z = np.array([[.25,.1,0],[0,.14,.18],[0,0,.04]])


class Visits(unittest.TestCase):
    def test_all_voids(self):
        for m in range(1,7):
            a = np.triu((np.arange(m*m).reshape(m,m)+1)*.6/m**2)
            q = np.linspace(.21,.88,m)
            p = forward(a,q)
            self.assertAlmostEqual(p.sum(),1.)
            self.assertTrue(np.all(p>0))
            c = coverage(a)
            np.testing.assert_allclose(difference(c),a,atol=1.e-14)
            np.testing.assert_allclose(inverse(p,q),a,atol=1.e-12)
            b,h = log_void(p),overlaps(p)
            for mask in range(1,2**m):
                dates = [j for j in range(m) if mask>>j & 1]
                expected = 0.
                for i in range(m):
                    for k in range(i,m):
                        expected += a[i,k]*(1.-np.prod([1.-q[j] for j in dates if i<=j<=k]))
                self.assertAlmostEqual(b[mask],expected)
                self.assertAlmostEqual(h[mask],c[min(dates),max(dates)]*np.prod(q[dates]))
            sol = identify(p,common=False)
            np.testing.assert_allclose(forward(sol.at_maximum.clip(0),sol.maximum),p,atol=1.e-12)
            np.testing.assert_allclose(sol.minimum[1:-1],q[1:-1],atol=1.e-12)

    def test_rival_and_floor(self):
        for a in (X,Z):
            q = .28
            v,r = rival(a,q,2.7)
            x,y = forward(a,q),forward(v,r)
            np.testing.assert_allclose(overlaps(x)[:7],overlaps(y)[:7],atol=1.e-14)
            self.assertAlmostEqual(overlaps(y)[7],2.7*overlaps(x)[7])
            sol = identify(x)
            if a is X:
                np.testing.assert_allclose(sol.maximum,q)
                np.testing.assert_allclose(sol.at_maximum,a)
            else:
                np.testing.assert_allclose(x,y,atol=1.e-14)
                self.assertAlmostEqual(sol.minimum[0],q*.18/.22)
                self.assertGreaterEqual(inverse(x,sol.minimum).min(),-1.e-13)
                self.assertLess(inverse(x,sol.minimum-.001).min(),-1.e-6)
        t = identify(forward(np.zeros((3,3)),.3))
        np.testing.assert_equal(t.minimum,np.zeros(3))
        np.testing.assert_equal(t.maximum,np.ones(3))

    def test_individual_limits(self):
        for a in (X,Z):
            p = forward(a,[.65,.22,.56])
            z = identify(p,common=False)
            self.assertEqual(z.crossed,(1,) if a is X else ())
            for i,x in enumerate(z.minimum):
                if i in z.crossed:
                    continue
                q = z.maximum.copy()
                q[i] = x
                self.assertGreater(x,.001)
                self.assertGreaterEqual(inverse(p,q).min(),-1.e-13)
                q[i] -= .001
                self.assertLess(inverse(p,q).min(),-1.e-6)
        # No spanning interval, each of the two endpoint minima squeezes
        # the middle singleton. The two minima cannot be taken together.
        z = identify(p,common=False)
        self.assertLess(inverse(p,z.minimum).min(),-.01)

    def test_heterogeneous_recovery(self):
        for m in [3,4]:
            a = np.zeros((m,m))
            a[0,-1] = 1.
            p = combine((marked(a,.2)+marked(a,.8))*.5)
            if m==3:
                z = identify(p)
                np.testing.assert_allclose(z.maximum,(.2**3+.8**3)/(.2**2+.8**2))
                self.assertTrue((np.diag(z.at_maximum)>0).all())
            else:
                with self.assertRaises(ValueError):
                    identify(p)
                with self.assertRaises(ValueError):
                    identify(p,common=False)

    def test_only_high_order_change(self):
        # A signed perturbation over the 4-cube leaves every proper marginal alone.
        a = np.triu(.1*np.ones((4,4)))
        t = forward(a,.4)
        r = t+t.min()*.5*np.array([(-1.)**i.bit_count() for i in range(16)])
        np.testing.assert_allclose(overlaps(r)[:-1],overlaps(t)[:-1],atol=1.e-14)
        with self.assertRaises(ValueError):
            identify(r)

    def test_missing_middle(self):
        v = np.zeros(8)
        v[5] = .2
        with self.assertRaises(ValueError):
            identify(combine(v))

    def test_shared_intensity(self):
        for m in (3,4):
            # Integrate independent Poisson singletons under a common
            # mean-one exponential intensity by inclusion-exclusion.
            t = np.array([sum((-1.)**sum(p)/(1+m-r.bit_count()+sum(p))
                               for p in product((0,1),repeat=r.bit_count()))
                          for r in range(1<<m)])
            if m==3:
                self.assertGreater(identify(t).at_maximum[0,2],.001)
            else:
                with self.assertRaises(ValueError):
                    identify(t)

    def test_errors(self):
        for w in ([[1,2]],[[0,1],[1,1]],[[np.nan]],[[-1]]):
            with self.assertRaises(ValueError):
                forward(w,.2)
        for q in (0.,-.2,1.1,np.nan,[.3,.5]):
            with self.assertRaises(ValueError):
                forward(X,q)
        for t in ([0,1],[1,1],[.2,.5,.3],[-1,2],[np.nan,0.]):
            with self.assertRaises(ValueError):
                identify(t)
        with self.assertRaises(ValueError):
            rival(X,.69,2.)
        with self.assertRaises(ValueError):
            combine([.1,0.])


class TripleSurvey(unittest.TestCase):
    def test_gradient(self):
        t = forward(X,.37)
        def stats(p):
            h = overlaps(p)
            return np.array([h[7]/h[5],h[5]**2/(h[7]*h[1])])
        e = 1.e-7
        g = np.array([(stats(t+e*(r-t))-stats(t-e*(r-t)))/(2*e) for r in np.eye(8)])
        np.testing.assert_allclose(t@(g*g),variances(t),rtol=2.e-7)

    def test_point_and_limits(self):
        for q in (.01,.3,.9,1.):
            p = forward(X,q)
            x = np.round(p*10**11).astype(np.int64)
            z = fit(x)
            s = X[0,2]/X[0].sum()
            self.assertAlmostEqual(z.q,q,delta=1.e-6)
            self.assertAlmostEqual(z.s,s,delta=1.e-5)
            for method in ("hits","void"):
                b = confidence(x,method=method)
                self.assertTrue(b.covers(q,s))
                self.assertFalse(b.reject)
                if q>=.3:
                    self.assertLess(b.qhi-b.qlo,.01)
        x = np.round(forward(X,.01)*10**11).astype(np.int64)
        b,c = confidence(x),confidence(x,method="void")
        self.assertLess(b.qhi-b.qlo,.1*(c.qhi-c.qlo))

    def test_coverage_and_degeneracies(self):
        # Enumerate all survey tables up to a tiny fixed size without simulation.
        from scipy.stats import multinomial
        n = 7
        cases = np.array([np.diff((-1,)+a+(n+7,))-1 for a in combinations(range(n+7),7)])
        for method in ("hits","void"):
            with np.errstate(invalid="raise",divide="raise"):
                b = confidence(cases,method=method)
            for q in (.02,.23,.86,1.):
                t = forward(X,q)
                use = b.covers(q,X[0,2]/X[0].sum())
                self.assertGreater(multinomial.pmf(cases[use],n,t).sum(),.95)
        r = fit(cases)
        self.assertLessEqual(np.max(np.sum([r.no_silence,r.no_pair,r.bad_ratio,r.negative],axis=0)),1)
        self.assertEqual(int(np.sum(r.no_silence)),int(np.sum(cases[:,0]==0)))

    def test_bounds_categorical(self):
        for method in ("hits","void"):
            n = np.array([10**7]*8)
            n[0] = 1
            self.assertTrue(confidence(n,method=method).reject)
        for x in (np.ones(8),np.zeros(8,int),np.ones(7,int),-np.ones(8,int)):
            with self.assertRaises(ValueError):
                fit(x)
            with self.assertRaises(ValueError):
                confidence(x)


if __name__=="__main__":
    unittest.main()
