import math
import random
import unittest

from experiments.parts_plan import design
from genesis.saddle import coefficients
from tools.check_scheduled import (
    A,D,DEN,P,POLY,S,UNIT,Q,cbrt,defect,derivative,exact,exp_negative,
    log_k,multiply,schedule,verify,
)


def val(a,y):
    t = [1,y]
    for _ in range(2,len(a)):
        t.append(2*y*t[-1]-t[-2])
    return sum(c*v for c,v in zip(a,t))


class Certificate(unittest.TestCase):
    def test_chebyshev(self):
        rng = random.Random(89123)
        for n in (2,4,15,34):
            a = [rng.randrange(-1000,1000) for _ in range(n)]
            for y in map(Q,(-1,Q(-11,13),0,Q(1,7),1)):
                # Differentiate the pointwise recurrence exactly.
                t0,t1,g0,g1 = 1,y,0,1
                total = a[1]
                for c in a[2:]:
                    g0,g1 = g1,2*t1+2*y*g1-g0
                    t0,t1 = t1,2*y*t1-t0
                    total += g1*c
                self.assertEqual(val(derivative(a),y),total)
                u,v = (1-y*y)**2,1+y*y
                for op,z in [(D,8*v**3),(S,4*u*v**2),(P,v*u**2),
                             (A,u*(-4*y*(1-y*y)*v-u*2*y)-16*y*y*v**2)]:
                    self.assertEqual(val(multiply(op,a),y),2*POLY*val(a,y)*z)

    def test_arithmetic(self):
        for j in range(1,60):
            u,v = Q(j,40),Q(j+1,37)
            x,y = exact(u),exact(v)
            for actual,interval in [(u+v,x+y),(-u/v,x/-y),(-u*v,-x*y),(u**3,x**3)]:
                self.assertLessEqual(interval.l,actual*UNIT)
                self.assertGreaterEqual(interval.h,actual*UNIT)
            a,b = cbrt(x),exp_negative(x)
            self.assertLessEqual(a.l**3,u*UNIT**3)
            self.assertGreaterEqual(a.h**3,u*UNIT**3)
            candidate = sum((-u)**k/math.factorial(k) for k in range(58))
            self.assertLessEqual(b.l,candidate*UNIT)
            self.assertGreaterEqual(b.h,candidate*UNIT)
            self.assertAlmostEqual(log_k(j*j).l/UNIT,2*math.log(j),places=13)

    def test_physical(self):
        _,xs,timing = design()
        for c in xs:
            if c.growing and c.m==40:
                z = coefficients(c.rule,c.service)
                w = timing[c.family].expense(c.h/c.m)
                b,r,d,a,n = schedule(c.family,c.variant)
                for p,y in [(b,w.slope/w.rate),(r,w.rate),(d,z.D),(a,z.start_log),(n,z.theta)]:
                    self.assertLess(p.h-p.l,10**21)
                    self.assertAlmostEqual(p.l/UNIT,y,places=11)

    def test_fail_closed(self):
        a = [[0,0,0]]
        self.assertGreaterEqual(defect(a,exact(0),exact(0))[0],1)
        with self.assertRaises(ValueError):
            defect([[DEN,0,0]],exact(0),exact(0))
        # Omit the terminal power of v and this derivative would vanish.
        self.assertGreater(defect([[DEN,DEN,0]],exact(1),exact(1))[1],0)

    def test_tables(self):
        verify()


if __name__=="__main__":
    unittest.main()
