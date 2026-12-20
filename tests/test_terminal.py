import unittest

import numpy as np

from genesis.prism import scales
from genesis.terminal import Families,amplitudes,scalar
from experiments.terminal_clock import forecasts


class Terminal(unittest.TestCase):
    def test_product(self):
        for x in (.13,.14,.15):
            law = Families.of(scales(x))
            c,k = law.constant()
            p = law.survival(k)
            self.assertAlmostEqual(p/law.mean**k,c,places=13)
            self.assertGreater(c,0)
            self.assertLess(c,1.)
            self.assertAlmostEqual(law.survival(1),law.mean-law.pair)
            d = law.survival(1)
            self.assertAlmostEqual(law.survival(2),law.mean*d-law.pair*d*d)
        self.assertEqual(Families(.9,0.).constant(),(1.,0))
        with self.assertRaises(ValueError):
            Families(.8,.45)

    def test_grid(self):
        m = scales(.13)
        g = amplitudes(m,8000,128,False)
        x = amplitudes(m,8000,128)
        self.assertTrue(np.all((g[:-1]<=x)&(x<=g[1:])))
        self.assertEqual(g[0],0.)
        self.assertEqual(g[-1],1.)
        self.assertAlmostEqual(x[-1],m.initial(8000,.5/128))

    def test_direct(self):
        for x,K in ((.13,40),(.13,8000),(.15,125000000)):
            a = scales(x)
            gap = .008 if K<10**5 else .005
            bins = 17
            z = forecasts(a,K,gap,2200,bins)
            for j,c in enumerate((None,1.)):
                samples = [scalar(a,K,gap,v,2200,c) for v in amplitudes(a,K,bins)]
                np.testing.assert_allclose(z[:,j],np.mean(samples,0),atol=1.e-10,rtol=1.e-10)
            self.assertTrue(np.all(z[:,0]<=z[:,1]+1.e-12))

    def test_monotone_integration(self):
        a = scales(.15)
        gap = .008
        n = 250
        g = forecasts(a,10**6,gap,1400,n)
        h = forecasts(a,10**6,gap,1400,5*n)
        self.assertLess(np.max(abs(g-h)),1./n)
        with self.assertRaises(ValueError):
            forecasts(a,8000,0.,800,50)


class TrialScores(unittest.TestCase):
    def test_censoring_and_zero(self):
        from experiments.terminal import empirical,interval,measures
        v = empirical(np.array([1,3,3,5,-1]),5)
        np.testing.assert_allclose(v,[1,.8,.8,.4,.4,.2])
        with self.assertRaises(ValueError):
            empirical(np.array([0,-1]),2)
        with self.assertRaises(ValueError):
            empirical(np.array([2,4]),3)
        self.assertGreater(interval(512,.05/6),interval(512))
        z = measures(v-.8,2)
        self.assertEqual(z["peak"],5)
        self.assertAlmostEqual(z["before_2t"],.2)

    def test_distinct_inputs(self):
        from experiments.prism_plan import design as original
        from experiments.terminal_trial import settings,design
        cfg,old,_ = original()
        cells,rows,_ = design()
        self.assertEqual(len(cells),6)
        self.assertEqual(sum(x.n for x in cells.values()),24576)
        self.assertFalse(set(cells)&set(old))
        self.assertNotEqual(cfg["seed"],settings()["seed"])
        for name,c in cells.items():
            self.assertNotIn(c.K,cfg["K"])
            self.assertNotIn(c.model.rule.setting,cfg["settings"])
            self.assertAlmostEqual(float(rows[name]["target"]),float(rows[name]["prediction"]),places=8)
