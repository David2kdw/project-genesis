import unittest

import numpy as np

from experiments.scheduled_plan import design,histories
from experiments.parts_residual import backwards,scheduled
from experiments.scheduled_score import regressions
from genesis.parts import Cost
from genesis.scheduled import integral,expansion


class ScheduledMean(unittest.TestCase):
    def test_resolvent_baseline(self):
        for x in (0.,.7,2.,8.5):
            c = expansion(Cost(x),bins=384,degree=4)
            np.testing.assert_allclose(c.evaluate(),[integral(x,0.),integral(x)],atol=3.e-7,rtol=0)
            np.testing.assert_array_equal(c.evaluate(derivative=1),[0.,0.])

    def test_derivative(self):
        _,_,z = design()
        for k in (1,4):
            cost = z["again"].expense(k)
            f = expansion(cost,bins=512)
            self.assertLess(f.tail(1),1.e-25)
            g = backwards(z["again"],k,bins=400,freq=80,stop=15)
            np.testing.assert_allclose(f.evaluate(),[g.initial,g.entrance],atol=.002)
            np.testing.assert_allclose(f.evaluate(derivative=1),[g.center_ds,g.entrance_ds],atol=.002)
            self.assertTrue(-1.<f.evaluate(derivative=1)[1]<0.)
            d = .00001
            np.testing.assert_allclose(f.evaluate(d,1),
                                       (f.evaluate(2*d)-f.evaluate(0))/(2*d),atol=1.e-8)
            # Shift the origin as a separate input to the resolvent.
            t = .35
            shifted = Cost(cost.at(t),cost.slope*np.exp(-cost.rate*t),cost.rate)
            np.testing.assert_allclose(f.evaluate(t),expansion(shifted,512).evaluate(),atol=1.e-8)

    def test_largest_capacity(self):
        c,_ = next((a,b) for a,b in histories() if b=="high" and a.m==960)
        p = backwards(design()[2][c.family],c.h/c.m,bins=80,freq=8,stop=4)
        t,z,first = scheduled(np.random.default_rng(145),c,2,p)
        self.assertTrue(np.all(t[:,0]<t[:,1]))
        self.assertEqual(first.shape,(2,5))
        self.assertTrue(np.isfinite(z).all())

    def test_summary(self):
        cells = list(histories())
        self.assertEqual(len(cells),48)
        self.assertEqual(sum(c.n for c,_ in cells),356352)
        key = "again","four","center"
        rows = [dict(family=c.family,variant=c.variant,start=a,m=c.m,K=c.K,slope=3.,gap=-110.+3*np.log(c.K),
                     mcse=1./c.m) for c,a in cells if (c.family,c.variant,a)==key]
        s = list(regressions(key,rows,{key:(3.,.25)}))
        self.assertEqual(len(s),9)
        for item in s:
            self.assertAlmostEqual(item["slope"],3.,places=10)
            self.assertAlmostEqual(item["intercept"],-110.,places=10)
        self.assertAlmostEqual(s[0]["delta_z"],0.,places=9)
        self.assertIsNone(s[1]["delta_z"])


if __name__=="__main__":
    unittest.main()
