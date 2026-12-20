import unittest

import numpy as np

from genesis.geometry import Disk, Navigation, Sites, intercept


class TestGeometry(unittest.TestCase):
    def test_interception(self):
        v = np.array([[.1,0,0],[-.1,0,0],[0,.1,0],[0,0,0]])
        r = np.array([10,0,0])
        np.testing.assert_allclose(intercept(r,v,.5),[25,10/.6,10/np.sqrt(.24),20])
        self.assertAlmostEqual(intercept(r,[-1+1e-14,0,0],1).item(),5,11)
        self.assertEqual(intercept(np.zeros(3),v[0],.5).item(),0)

    def test_light_cone(self):
        points = Disk(100,drift=.25).generate(17)
        ids = np.arange(len(points))
        obs = [3000,0.,100.]
        dt = points.lookback(ids,obs,30000.)
        physical = points.at(ids,30000-dt)
        np.testing.assert_allclose(np.linalg.norm(physical-obs,axis=1),dt,rtol=1e-13)

    def test_reach_order(self):
        mesh = Sites([[0,0,0],[0,4,0],[3,0,0],[-3,0,0],[0,-5,0]])
        nav = Navigation(mesh,.5,4,3)
        for t in (0,2):
            ids,dt = nav.routes(0,t)
            np.testing.assert_array_equal(ids,[2,3,1])
            np.testing.assert_array_equal(dt,[6,6,8])
        self.assertEqual(len(Navigation(mesh,.5,2.,3).routes(0,0.)[0]),0)

    def test_spatial_index_against_all(self):
        for speed in (0.,.14):
            mesh = Disk(300,100,30,10,drift=speed).generate(842)
            nav = Navigation(mesh,.25,23,7)
            for i in range(35):
                for t in (0.,50.,500.):
                    indices,dt = nav.routes(i,t)
                    times = intercept(mesh.at(slice(None),t)-mesh.at(i,t),mesh.velocity,.25)
                    valid = np.flatnonzero((times>0)&(times<=23/.25))
                    order = valid[np.argsort(times[valid])[:7]]
                    np.testing.assert_array_equal(order,indices)
                    np.testing.assert_allclose(times[indices],dt,rtol=1e-14)
                    moved = mesh.at(indices,t+dt)-mesh.at(i,t)
                    np.testing.assert_allclose(np.linalg.norm(moved,axis=1),dt*.25,rtol=1e-13)

    def test_invalid(self):
        for fn in (lambda:Disk(3,drift=1),lambda:Sites([[1,2]]),
                   lambda:intercept([1,0,0],[.5,0,0],.5),
                   lambda:Navigation(Sites([[1,0,0]]),1,15,2)):
            with self.assertRaises(ValueError):
                fn()
