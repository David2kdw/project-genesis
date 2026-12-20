import math
import shutil
import unittest
from fractions import Fraction

from scipy.integrate import quad

from experiments.duel import compile_solver, computed, critical_constant, exact


class TestEncounter(unittest.TestCase):
    def test_area(self):
        for c,d,rate in [(.4,1.,1.1),(.7,.2,.1),(1.,1.,1.)]:
            def integrand(z):
                return 2*rate/(d*z*z+math.sqrt((d*z*z)**2+4*rate*c*z))
            area,_=quad(integrand,0.,math.inf)
            self.assertAlmostEqual(critical_constant(c,d,rate),area,places=8)

    @unittest.skipUnless(shutil.which("c++"),"C++17 compiler needed for comparison chain")
    def test_descent(self):
        cases=[(n,v) for n in (2,3,4,7,12) for v in (.1,.2,.5)]
        calc=computed(compile_solver(),cases)
        for point in cases:
            n,v=point
            target=exact(n,Fraction(str(v)))
            for i in (0,1):
                self.assertAlmostEqual(calc[point][i],target[i],places=12)
            self.assertLess(calc[point][2],2.e-14)


if __name__=="__main__":
    unittest.main()
