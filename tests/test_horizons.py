from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from math import sqrt
import unittest

import numpy as np

from genesis.horizons import plan,hull,depths,power,geometric,first_hits,second_hits
from genesis.visit_risk import (best_cap,best_equal,first_risk,first_worst,return_risk,
                                return_worst,credit_risk)


def monotone(size,den):
    for v in combinations_with_replacement(range(den+1),size):
        yield [1.,*(np.array(v[::-1])/den)]


def chords(h):
    return [min([h[j]]+[(h[a]*(b-j)+h[b]*(j-a))/(b-a)
                        for a in range(j) for b in range(j+1,len(h))])
            for j in range(len(h))]


def exact(n,p,t):
    # Enumerate possible records for every independent field. t holds the
    # conditional distribution of T=1,..,J,J+1, ..., in rational arithmetic.
    pmf = {Q(0):Q(1)}
    for i in range(n[0]):
        options = [(Q(1,r),p*t[j]) for j,r in enumerate(n) if i<r]
        options.append((Q(0),1-sum(y for x,y in options)))
        v = {}
        for x,q in options:
            for y,w in pmf.items():
                v[x+y] = v.get(x+y,0)+q*w
        pmf = v
    return sum((x-p)**2*q for x,q in pmf.items())


class Horizons(unittest.TestCase):
    def test_hulls(self):
        for h in monotone(6,5):
            a = plan(h)
            np.testing.assert_allclose(a.minorant,chords(h),atol=1.e-15)
            np.testing.assert_allclose(a.drops,-np.diff(a.minorant),atol=1.e-15)
            v,d = hull([*h,0])
            self.assertAlmostEqual(a.scale,sum(min(x,sqrt(x/a.budget)) for x in d))
            np.testing.assert_allclose(d[:a.J],a.drops[:a.J],atol=1.e-15)
            self.assertLessEqual(a.counts.sum(),a.budget)

    def test_limits(self):
        for b in (1,3,32,127,256):
            a = plan(geometric(b,1.))
            self.assertEqual(a.J,1)
            self.assertEqual(a.counts.tolist(),[b])
            self.assertAlmostEqual(a.scale**2,1/b)
            z = plan(power(b,0.))
            self.assertEqual(z.J,0)
            self.assertEqual(z.cap,b)
            self.assertEqual(first_hits(z.counts,None).estimate,.5)
            self.assertEqual(best_equal(z.upper)[-1].mse,1.)

    def test_raw_first(self):
        n = [4,3,1]
        t = [Q(1,2),Q(1,5),Q(1,10)]
        h = [1.,.5,.3,.2]
        for i in range(8):
            p = Q(i,7)
            self.assertAlmostEqual(first_risk(n,float(p),h).mse,float(exact(n,p,t)))
        discounted = first_worst(n,h)
        self.assertLessEqual(discounted.risk.mse,1.)
        self.assertTrue(np.all(discounted.silence<=h))

    def test_extremizers(self):
        # Scan a discrete population grid for every admissible small upper tail.
        allh = list(monotone(4,4))
        for h in allh:
            n,d,ever = best_equal(h)
            expected = [first_worst([4//j]*j,h).risk.mse for j in range(1,5)]
            self.assertAlmostEqual(ever.mse,min(expected))
            self.assertEqual(n,4//d)
            a = plan(h)
            self.assertLessEqual(a.cap,4)
            k,bound = best_cap(a)
            self.assertLessEqual(return_worst(a,k).risk.mse,bound+1.e-13)
            v = [[1,1,1,1],[5,2,1,1],[3,3,3,1]]
            for counts in v:
                t = first_worst(counts,h)
                self.assertAlmostEqual(first_risk(counts,t.risk.fraction,t.silence).mse,
                                       t.risk.mse)
                for law in allh:
                    if np.all(np.array(law)<=h):
                        for p in (0.,.33,.5,.75,1.):
                            r = first_risk(counts,p,law)
                            self.assertLessEqual(r.mse,t.risk.mse+2.e-14)

    def test_stationary_worst(self):
        # The credit is computed with random phases, using a mixture of periods.
        for h in (geometric(12,.2),power(12,1),[1,.9,.7,.4,.4,.3,.1,.02]):
            a = plan(h)
            for m in range(1,a.budget+1):
                r = return_worst(a,m)
                b = a.budget if m==1 else a.budget//2
                for j,k in product(range(1,8),repeat=2):
                    t = np.arange(a.budget+1)
                    s = .5*(np.maximum(0.,1.-t/j)+np.maximum(0.,1.-t/k))
                    if np.any(s>h):
                        continue
                    credits = [(min(i,m),.5/i) for i in (j,k)]
                    for p in (.1,.5,.72,1.):
                        avg = p*sum(x*y for x,y in credits)
                        v = (p*sum(x*x*y for x,y in credits)-avg**2)/b
                        self.assertAlmostEqual(v,return_risk(a.budget,m,p,s).variance)
                        self.assertLessEqual(v+(avg-p)**2,r.risk.mse+1.e-12)

    def test_exhaustive_ceiling(self):
        # Every binary array needed before the last credit is known.
        for b,m in ((1,1),(4,1),(5,2),(6,3),(4,4),(7,4)):
            n = b if m==1 else b//2
            for bits in product((0,1),repeat=m*n):
                paid = []
                def visit(i,j):
                    paid.append((i,j))
                    return bits[i*m+j-1]
                out = second_hits(b,m,visit)
                S = sum(next((j for j in range(1,m) if bits[i*m+j]),m)
                        for i in range(n) if bits[i*m])
                self.assertEqual(out.estimate,min(1.,S/n))
                self.assertEqual(out.visits,len(paid))
                self.assertLessEqual(out.visits,b)
                self.assertEqual(len(paid),len(set(paid)))

    def test_first_reach(self):
        n = [5,4,4,2]
        self.assertEqual(list(depths(n)),[(2,4),(2,3),(1,1)])
        for dates in ((1,2,2,1,1),(4,8,3,7,9),(9,)*5):
            probed = []
            def visit(i,j):
                probed.append((i,j))
                return j==dates[i]
            ans = first_hits(n,visit)
            self.assertEqual(ans.estimate,min(1.,sum(1/k for j,k in enumerate(n,1)
                                                    for t in dates[:k] if t==j)))
            self.assertTrue(all(j<=dates[i] and i<n[j-1] for i,j in probed))
            self.assertEqual(ans.visits,len(probed))

    def test_validation(self):
        for h in ([.8,.5],[],[1.,-.01],[1.,np.nan],[1.,.6,.7],[1.,False,2.]):
            with self.assertRaises(ValueError):
                plan(h)
        for n in ([-1],[2.,1],[2,3]):
            with self.assertRaises(ValueError):
                first_hits(n,None)
        with self.assertRaises(ValueError):
            second_hits(8,7,lambda *_:.6)
        with self.assertRaises(ValueError):
            first_worst([3,2,1],[1,.5])
        with self.assertRaises(ValueError):
            credit_risk(3,.5,[.7,.8])
        with self.assertRaises(ValueError):
            return_risk(4,2,.4,[1,1,0])
