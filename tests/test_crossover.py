import unittest

import numpy as np

from experiments.crossover import design, profile
from genesis.crossover import project
from genesis.offer_time import constants, gap
from genesis.offers import update
from genesis.conventions import Binary
from genesis.slow import C0, ALPHA


class ProjectionTest(unittest.TestCase):
    def test_drift_by_differencing(self):
        for error in (.0002,.006,.02):
            m = constants(error)
            fitted = project(m,512)
            law = fitted.law
            op = Binary.given(m.rule)
            # Recover even dual directly from type weights with both mark signs.
            ee = [m.weights[i,0,k] for i in range(2) for k in range(2)]
            mat = np.array([[1.,1.,1.,1.],[1.,-1.,1.,-1.],
                            [1.,1.,-1.,-1.],[1.,-1.,-1.,1.]])
            left = np.linalg.solve(mat,ee)
            for bias in (-.93,0.,.7,1.):
                def slope(q):
                    z = np.r_[q*fitted.even_right,q*bias*fitted.odd_right]
                    y = np.array(update(op,z))
                    return np.array([left@(y[:4]-z[:4]),
                                  fitted.odd_left@(y[4:]-(1-gap(m.rule))*z[4:])])/q**2
                est = 2*slope(.00005)-slope(.0001)
                np.testing.assert_allclose(est,[-law.c+fitted.benefit*bias**2,
                                               -(law.c-law.b)*bias],atol=5.e-10)
            self.assertAlmostEqual(fitted.benefit*fitted.ratio**2,law.b,places=12)
        p = project(constants(1.e-7),512)
        np.testing.assert_allclose([p.law.c,p.law.b,p.ratio],[C0/2,C0*ALPHA,1.],atol=1.e-6)

    def test_prepared(self):
        cfg,cases = design()
        shared = {}
        self.assertEqual(len(cases),33)
        for case in cases:
            self.assertLessEqual(case.error,cfg["max_error"])
            scalar, predictions = case.forecasts()
            self.assertTrue(0<scalar<35.)
            name,law,start,r = predictions[0]
            self.assertEqual(shared.setdefault(name, (law,start,r)),(law,start,r))
            if case.opening=="mixture":
                z = case.initial()
                self.assertEqual(z.sum(),case.H)
                self.assertEqual(z[0].sum(),3*case.H//4)
                self.assertGreater(min(predictions[1][2]),0.)
        self.assertEqual(len(shared),9)

    def test_statistics(self):
        z = list(profile([3,4],np.array([[2.,0.],[1.,0.],[0.,0.]]),
                                np.array([[-2.,0.],[1.,0.],[0.,0.]])))
        self.assertEqual(z[0]["live"],2./3)
        self.assertEqual(z[0]["absolute"],2./3)
        self.assertEqual(z[0]["bias"],0.)
        self.assertEqual(z[0]["conditional_absolute"],1.)
        self.assertEqual(z[1]["conditional_activity"],"")
