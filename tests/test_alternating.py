import math
import unittest

from scipy.integrate import quad

from genesis.alternating import ReturnLaw, mode, optimal, saddle


class TestReturn(unittest.TestCase):
    def test_pgf_predictions(self):
        for z in (.1,1.,3.,7.,12.,40.):
            for u in (0.,.7,10.,44.):
                p = ReturnLaw(u,z)
                self.assertAlmostEqual((p.pgf(-1)+1)/2,p.even,13)
                self.assertEqual(p.pgf(1),1)
                self.assertAlmostEqual(p.pgf(0),math.exp(-u-z),13)
                coeffs = list(map(float,p.coefficients(12)))
                for g,mass in enumerate(coeffs):
                    delta = math.exp(p.log_tail(g))-math.exp(p.log_tail(g+1))
                    self.assertAlmostEqual(mass,delta,9)

    def test_eigenvectors(self):
        for z in (1.,8.,50.):
            for i in (1,2,5,9):
                value = (-1)**(i+1)*math.exp(mode(z,i)[0])
                omega = (i-1)*math.pi+math.acos(abs(value)*(-1))
                for x in (.12,.3,.82,1.):
                    q = quad(lambda y:z*math.exp(-z*(x+y-1))*math.sin(omega*y),
                             1-x,1.)[0]
                    self.assertAlmostEqual(q,value*math.sin(omega*x),10)

    def test_zero_gate_mean(self):
        for z in (.1,1.,3.):
            p = ReturnLaw(0.,z)
            self.assertEqual(p.mean,z)
            mass = list(map(float,p.coefficients(240)))
            self.assertAlmostEqual(sum(mass),1.,10)
            self.assertAlmostEqual(sum(i*i*q for i,q in enumerate(mass)),z+z*z+z**3/3,8)

    def test_far_tail_precision(self):
        p = ReturnLaw(0.,.1)
        with self.assertRaises(ArithmeticError):
            p.coefficients(240,precision=180)
        m = p.coefficients(240)[-1]
        self.assertAlmostEqual(float(m.ln()),p.log_tail(240)+
                               math.log1p(-math.exp(p.log_tail(241)-p.log_tail(240))),10)

    def test_optimal(self):
        for g in (2,3,5,15,300,10**6):
            z,q = optimal(.25,g)
            for scale in (.95,1.05):
                self.assertLess(ReturnLaw(.25*z*scale,z*scale).log_tail(g),q)
        self.assertAlmostEqual(optimal(.25,2)[0],math.log(9))
        y,p = saddle(.25,10**9)
        z,q = optimal(.25,10**9)
        self.assertLess(abs(q-p),.001)
        self.assertLess(abs(z/y-1),.001)
