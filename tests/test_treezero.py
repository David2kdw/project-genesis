from fractions import Fraction as F
import itertools
import math
import unittest

from experiments.treezero import solve,verify
from genesis.treezero import fixed_point_null_bound,limiting_upper,thresholds,tree_null
from .test_routes import enumerate_maps


class TestGrowingTree(unittest.TestCase):
    def test_depth_two(self):
        edges = [(j,i) for i in range(7) for j in range(i) if i==2*j+1 or i==2*j+2]
        for p,f in itertools.product((.0,.42,.8,1.),(.0,.2,.5,1.)):
            e,_ = enumerate_maps(7,edges,"bonds",[p]*7)
            self.assertAlmostEqual(e.null(f),tree_null(2,p,f,2))

    def test_directed_rounding(self):
        for n,b,p,f in itertools.product((1,2,4),(2,3),(1,13,79,100),(2,49,100)):
            x = tree_null(b,F(p,100),F(f,100),n)
            l,h = [fixed_point_null_bound(b,p,f,n,100,side) for side in (False,True)]
            self.assertLessEqual(l,100*x)
            self.assertLessEqual(100*x,h)

    def test_analytic(self):
        for b in (2,3,8):
            params = thresholds(b)
            self.assertEqual(limiting_upper(b,params["floor"]),1.)
            self.assertEqual(limiting_upper(b,params["star"]),0.)
            p = .5*(params["floor"]+params["star"])
            self.assertAlmostEqual(limiting_upper(b,p),.95/1.95)
            self.assertAlmostEqual(tree_null(b,p,limiting_upper(b,p),100),.05)

    def test_certificate(self):
        for b in (2,8):
            for case in ("threshold","above_slow","below_fast","growth","trapped","interior"):
                row,_ = solve((b,16,case))
                verify(row)
                with self.assertRaises((ValueError,ArithmeticError)):
                    verify({**row,"lower":"0","upper":"0"})
                if row["upper"]!="1":
                    with self.assertRaises(ArithmeticError):
                        verify({**row,"lower":"1","upper":"1"})


if __name__=="__main__":
    unittest.main()
