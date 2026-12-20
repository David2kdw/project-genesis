import unittest

import numpy as np

from experiments.cartin import A,C,WEIGHT,fitted,solar_distances


class LocalCrossChecks(unittest.TestCase):
    def test_weighted_routes(self):
        # A two-leg route via (1.2,0.75) is longer than a straight
        # three-leg route. Hop count minimization would get this wrong.
        p = np.array([[0.,0.],[.8,0.],[1.6,0.],[2.4,0.],[1.2,.75],[6.,0.]])
        info,d = solar_distances(p,1.5)
        self.assertEqual(info["solar"],5)
        self.assertEqual(info["components"],2)
        self.assertAlmostEqual(d[3],2.4)
        self.assertEqual(d[-1],np.inf)
        _,d = solar_distances(p[[0,3,4]],1.5)
        self.assertAlmostEqual(d[1],2*np.hypot(1.2,.75))

    def test_fit(self):
        self.assertAlmostEqual(A @ WEIGHT,569.3038)
        self.assertTrue(np.all(C[:,2]-C[:,1]**2/(4*C[:,0])>0.))
        for r in (3.,4.,7.):
            self.assertEqual(fitted(1.,r).sum(),5247.)
            self.assertEqual(fitted(0.,r).sum(),0.)
        for p in (.01,.3,.5,.95):
            self.assertTrue(np.all(fitted(p,6.)>fitted(p,7.)))
        with self.assertRaises(ValueError):
            fitted(.4,2.)


if __name__=="__main__":
    unittest.main()
