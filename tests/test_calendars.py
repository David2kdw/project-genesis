import unittest
from itertools import combinations

import numpy as np
from scipy.stats import multinomial

from genesis.calendars import spans,select,spells,metrics
from genesis.intervals import coverage,forward,rival
from genesis.brief import calibrated,pair_point,pair_confidence,intersection
from genesis.triples import variances,confidence
from experiments.intervals import populations,GRID,DEMO,floating
from experiments.intervals_info import information


class Calendar(unittest.TestCase):
    def test_explicit(self):
        births = np.array([.5,.2,.3,.7,.4,.1,.1,.5,.2,.1])
        durations = [1,2,2,4,5,8,10,26]
        times = np.array([0,1,4,7,9])
        s = [np.mean(np.greater(durations,i)) for i in range(10)]
        f = spans(times,births,s)
        t = np.array(list(combinations(range(len(times)),3)))
        c = select(f,t)
        out = metrics(c,.24)
        for i,cal in enumerate(t):
            dates = times[cal]
            w = np.zeros((3,3))
            for j,a in enumerate(births):
                for k in durations:
                    ok = [d for d,x in enumerate(dates) if j<=x<j+k]
                    if ok:
                        w[min(ok),max(ok)] += a/len(durations)
            np.testing.assert_allclose(spells(c[i]),w,atol=2.e-15)
            np.testing.assert_allclose(coverage(w),c[i])
            p = forward(w,.24)
            self.assertAlmostEqual(out["chance"][i],1.-p[0])
            v = variances(p)
            np.testing.assert_allclose(v,[out["qvar"][i],out["svar"][i]],rtol=1.e-9)

    def test_inputs(self):
        for x in [([0,1],[1],[1,.6]),([1,0],[1,1],[1,.6]),([0,1],[1,1],[.8,.9]),
                  ([0,1],[1,1],[1,-.1]),([0.,1.],[1,1],[1,.6])]:
            with self.assertRaises(ValueError):
                spans(*x)

    def test_archive(self):
        n = 0
        for z in populations():
            a = select(z.coverage,GRID)
            self.assertGreater(a[:,0,2].min(),0.)
            self.assertTrue(np.all(spells(a)>=0.))
            self.assertEqual(z.dates[-1],len(z.survival)-1)
            n+=1
        self.assertEqual(n,6)

    def test_independent_information(self):
        a = list(information())
        b = list(floating())
        self.assertEqual(len(a),66)
        self.assertEqual(len(b),60)
        for x,y in zip(a,b):
            self.assertAlmostEqual(float(x["d2"])/y["d2"],1.,delta=1.e-8)
        self.assertAlmostEqual(float(a[-1]["ratio"]),1.,places=11)
        self.assertLess(abs(float(a[38]["ratio"])-1),.00001)
        self.assertLess(abs(float(a[39]["ratio"])-1),.00001)


class Brief(unittest.TestCase):
    def test_sharp(self):
        a = np.array([0,1,1,2,1,3,4,1,0,2,1,1])
        for i,j,k in combinations(range(12),3):
            for m in (k-i,15):
                z = calibrated(a,[i,j,k],m,24)
                u = z.short_mass
                def weights(t):
                    F = sum(v for r,v in enumerate(a) if i<r<=j<r+t<=k)
                    G = sum(v for r,v in enumerate(a) if r<=j<r+t)
                    return F,G
                f,g = weights(m)
                self.assertEqual(f,0.)
                ratios = []
                for t in range(1,m):
                    x,y = weights(t)
                    ratios.append(u*x/(u*y+(1-u)*g))
                self.assertAlmostEqual(z.fraction,max(ratios))
                self.assertAlmostEqual(z.fraction,ratios[z.duration-1])

    def test_bounds(self):
        self.assertEqual(calibrated(np.ones(8),[0,4,7],6,10).fraction,1.)
        self.assertEqual(calibrated(np.zeros(8),[0,4,7],7,10).fraction,1.)
        self.assertAlmostEqual(calibrated(np.ones(8),[0,4,7],7,10).short_mass,
                               1-.05**.1)
        with self.assertRaises(ValueError):
            calibrated(np.zeros(8),[0,3,2],7,10)
        with self.assertRaises(ValueError):
            intersection()

    def test_identical_pairs(self):
        w = DEMO.copy()
        w[1,1] = 0.
        p = .25
        y,q = rival(w,p,1/.99)
        self.assertAlmostEqual(y[1,1]/coverage(y)[1,1],.01)
        s = w[0,2]/w[0].sum()
        for a,b in [(w,p),(y,q)]:
            t = np.round(forward(a,b)*1.e11).astype(np.int64)
            u,v = pair_point(t)
            self.assertAlmostEqual(u,p)
            self.assertAlmostEqual(v,s)
            self.assertTrue(pair_confidence(t,.01).covers(b,a[0,2]/a[0].sum()))
            self.assertEqual(pair_confidence(t,0.).covers(b,a[0,2]/a[0].sum()),b==p)

    def test_no_triple_needed(self):
        a = np.arange(8)+300
        # Change only third-order marginals.
        b = a+np.array([(-1)**i.bit_count() for i in range(8)])
        q,s = pair_point(np.array([a,b]))
        np.testing.assert_equal(q[0],q[1])
        np.testing.assert_equal(s[0],s[1])
        u = pair_confidence(np.array([a,b]))
        self.assertEqual(u.qlo[0],u.qlo[1])
        self.assertEqual(u.qhi[0],u.qhi[1])

    def test_small_coverage(self):
        n = 7
        x = np.array([np.diff((-1,)+a+(n+7,))-1 for a in combinations(range(n+7),7)])
        d = .14/.92
        with np.errstate(invalid="raise"):
            bounds = intersection(pair_confidence(x,d,.02),confidence(x,.03))
        for q in (.08,.49,1.):
            law = forward(DEMO,q)
            use = bounds.covers(q,.5/.85)
            self.assertGreater(multinomial.pmf(x[use],n,law).sum(),.95)


if __name__=="__main__":
    unittest.main()
