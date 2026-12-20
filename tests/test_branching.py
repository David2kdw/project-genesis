import math
import unittest

import numpy as np
from scipy.integrate import quad

from genesis.branching import discounted, malthus, potential
from genesis.profiles import Profile
from genesis.space import _departures


class BranchingChecks(unittest.TestCase):
    def setUp(self):
        self.p = Profile(4,((0.,1.),(1.,2.),(3.,4.)),(),False,(.1,.5,1.))

    def test_mass(self):
        self.assertAlmostEqual(self.p.mass,1.6)
        with self.assertRaises(ValueError):
            Profile(4,((0.,1.),),(),False,(.1,.5))
        with self.assertRaises(ValueError):
            Profile(4,((0.,1.),),(),False,(0.,))

    def test_discount(self):
        for r in (0.,1e-10,.3,1.5):
            true = quad(lambda t:2*[.1,.5,0.,1.][int(t)]*math.exp(-r*(t+1)),
                        0,4,points=[1,2,3])[0]
            self.assertAlmostEqual(discounted([self.p],2.,r,1.),true,11)
        self.assertLess(malthus([self.p],1.,1.),malthus([self.p],1.))
        self.assertEqual(malthus([self.p],.5),0)
        r = malthus([self.p],1.)
        self.assertAlmostEqual(discounted([self.p],1.,r),1.,10)

    def test_tree(self):
        p = Profile(1.,((0.,1.),),())
        a = potential([p],2.,1)
        self.assertAlmostEqual(a["tree_depth"],1-math.exp(-2))
        self.assertAlmostEqual(a["tree_survival"],.79681213002,9)
        silent = Profile(1.,(),())
        b = potential([silent,p],4.,1)
        self.assertEqual(a["attempt_mean"],b["attempt_mean"])
        self.assertLess(b["tree_survival"],a["tree_survival"])
        self.assertEqual(potential([p],1.,3)["tree_survival"],0.)

    def test_departures(self):
        # Large intensities in a deterministic regression check for inverse-rate mapping.
        rng = np.random.default_rng(29)
        times = list(_departures(self.p,100000.,rng,0.,5.))
        self.assertEqual(times,sorted(times))
        bins,_ = np.histogram(times,bins=np.arange(5))
        np.testing.assert_allclose(bins,[10000,50000,0,100000],rtol=.025)
