import csv
import math
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from genesis.records import Rule, Register, first_principles, single_accuracy, single_equilibrium
from genesis.randomness import stream


class TestRecords(unittest.TestCase):
    def test_transition(self):
        for r in (Rule(), Rule(depth=4), Rule(depth=5,readout="sample")):
            k = Register(r)
            for x in (0., .2, .9, 1.):
                t = k.matrix(x).toarray()
                self.assertGreaterEqual(t.min(), -1e-13)
                np.testing.assert_allclose(t.sum(axis=1), 1.)
                pi, error = k.stationary(x)
                self.assertLess(error, 1e-12)
                self.assertAlmostEqual(pi.sum(), 1.)
        with self.assertRaises(ValueError):
            Register(Rule(switch=0., error=0.)).stationary(1.)
        with self.assertRaises(ValueError):
            Register(Rule(depth=-1))
        with self.assertRaises(ValueError):
            Rule(cue=1.5)

    def test_derivatives(self):
        h = 1e-6
        for depth in (1,3,5):
            for write in ("external","uniform","output"):
                k = Register(Rule(depth=depth,write=write))
                for x in (.2,.7):
                    slope = (k.profile(x+h).growth-k.profile(x-h).growth)/(2*h)
                    self.assertAlmostEqual(slope,k.profile(x).slope,places=7)
                    partial = (k.invasion(x+h,x)-k.invasion(x-h,x))/(2*h)
                    self.assertAlmostEqual(partial,k.profile(x).selection,places=7)

    def test_theorem(self):
        k = Register(Rule())
        best, fixed, _ = k.optima(11)
        eq = single_equilibrium(k.rule)
        self.assertAlmostEqual(fixed[0].reliance, eq, places=10)
        self.assertLess(best.reliance, eq)
        self.assertLess(k.invasion(best.reliance,eq),0.)
        self.assertGreater(k.invasion(best.reliance+.001,best.reliance),0.)
        self.assertGreater(best.growth, fixed[0].growth)
        self.assertAlmostEqual(k.profile(1.).accuracy, .5)
        for x in np.linspace(0.,1.,7):
            self.assertAlmostEqual(k.profile(x).accuracy,single_accuracy(k.rule,x))

    def test_history_orientation(self):
        # From state 101, shift in a correct mark -> 011. A reversal yields 100.
        k = Register(Rule(depth=3,write="external",error=0.,switch=.25))
        np.testing.assert_allclose(k.matrix(.5).toarray()[5], [0,0,0,.75,.25,0,0,0])
        # The same count, with 0 at the oldest position, evolves differently.
        self.assertFalse(np.array_equal(k.matrix(.5).toarray()[5], k.matrix(.5).toarray()[3]))

    def test_boundary_regression(self):
        file = Path(__file__).parents[1]/"research/failures/register-v1.csv"
        with file.open(encoding="utf8") as f:
            cases = list(csv.DictReader(f))
        self.assertEqual(len(cases),6)
        for case in cases:
            kw = {k:float(case[k]) for k in ["cue","high","low","switch","error"]}
            r = Rule(**kw,depth=int(case["depth"]),write=case["write"],readout=case["readout"])
            k = Register(r)
            best, residents, _ = k.optima(11)
            self.assertGreater(best.growth, float(case["growth_best"]))
            self.assertGreaterEqual(best.growth+1e-10, residents[0].growth)
            # Independent objective-only refinement over a wider boundary bracket.
            bounds = (0., .1) if float(case["best"]) == 0 else (.9, 1.)
            alt = minimize_scalar(lambda x:-k.profile(x).growth, bounds=bounds, method="bounded",
                                  options={"xatol":1e-10})
            self.assertAlmostEqual(best.growth,-alt.fun,places=10)
            self.assertAlmostEqual(best.reliance,alt.x,places=6)

    def test_control(self):
        for depth in [1,3,5]:
            k = Register(Rule(depth=depth,write="external"))
            best, fixed, _ = k.optima(11)
            self.assertAlmostEqual(best.reliance,fixed[0].reliance)
        k = Register(Rule(write="uniform"))
        self.assertEqual(k.optima(11)[0].reliance,0.)

    def test_sample_history(self):
        r = Rule(depth=3)
        _, v = first_principles(r,.65,stream(912),800,500,100)
        self.assertLess(abs(v.mean()-Register(r).profile(.65).accuracy),.006)


if __name__ == "__main__":
    unittest.main()
