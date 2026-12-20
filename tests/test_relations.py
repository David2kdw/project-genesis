import unittest

import numpy as np

from genesis.relations import Relations, incidence, variance


class RelationsTest(unittest.TestCase):

    def test_constant_and_differences(self):
        g = Relations(4, [(0,2),(1,2),(1,3),(3,0)])
        np.testing.assert_allclose(g.static, [.5,-.5,-.5,-.5])
        np.testing.assert_allclose(g.b.T @ g.static, g.z, atol=1.e-15)
        self.assertAlmostEqual(g.resistance, 1.)
        np.testing.assert_allclose(g.b @ np.ones(4), 0.)
        for t in ([0.,0.,0.,0.], [1.,0.,0.,1.], [1.,1.,1.,1.]):
            f, risk = g.tagged(t)
            np.testing.assert_allclose(g.b.T @ f, g.z, atol=1.e-14)
            self.assertLessEqual(risk, variance(g.static, g.covariance(t))+1.e-14)
        self.assertAlmostEqual(g.untagged(.5,0)[1], g.untagged(.5,.25)[1])

    def test_tree(self):
        g = Relations(3, [(0,2),(2,1)], noise=.5)
        f, v = g.tagged([[1,2],[2,2],[0,0]])
        np.testing.assert_allclose(f, 1.)
        # 1+2 for the endpoints plus 1 from lack of cancellation in the middle
        np.testing.assert_allclose(v, [5.,5.,1.])
        self.assertAlmostEqual(g.untagged(1,.5)[1],4.)
        self.assertAlmostEqual(g.untagged(1,0)[1],3.)

    def test_multigraph_and_reversal(self):
        g = Relations(2, [(0,1),(0,1)], noise=.5)
        h = Relations(2, [(0,1),(1,0)], noise=.5)
        f, v = g.tagged([0.,1.])
        k, w = h.tagged([0.,1.])
        np.testing.assert_allclose(f, [5/6,1/6])
        np.testing.assert_allclose(k, f*[1,-1])
        self.assertAlmostEqual(v, w)
        self.assertAlmostEqual(v, 5/12)
        self.assertAlmostEqual(g.untagged(1,.5)[1],1.75)

    def test_common_shift(self):
        g = Relations(3, [(0,1),(0,2),(2,1)], drift=np.ones((3,3)))
        self.assertAlmostEqual(g.resistance, 2/3)
        for t in ([0.,9.,.2],[0.,0.,0.]):
            f, v = g.tagged(t)
            np.testing.assert_allclose(f, g.static)
            self.assertAlmostEqual(v, g.noise * g.resistance)

    def test_validate(self):
        for edges in [[], [(1,1)], [(0,2)], [(-1,1)], [(0.,1.)]]:
            with self.assertRaises(ValueError):
                incidence(2, edges)
        with self.assertRaises(ValueError):
            Relations(3, [(0,2)])
        with self.assertRaises(ValueError):
            Relations(2, [(0,1)], drift=[[1,2],[2,1]])
        g = Relations(2, [(0,1)])
        for times in ([1,2], [-.1], [np.nan], 2):
            with self.assertRaises(ValueError):
                g.tagged(times)
        with self.assertRaises(ValueError):
            g.average(.3,.4)
