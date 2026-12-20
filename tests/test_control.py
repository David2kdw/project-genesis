import unittest
from fractions import Fraction as Q

from genesis.control import Control


class TestControl(unittest.TestCase):
    def test_zero_usable(self):
        for r in ('6/5','3/2','7/4'):
            o=Control(r,3,1)
            self.assertEqual(o.allocation(1),(1,o.lam-1))
            self.assertEqual(o.mean,1/((1-o.p)*(2-o.lam)))
            self.assertEqual(o.mean_first(1),1+o.p*o.mean)

    def test_clipping(self):
        for r,k in (('6/5',2),('4/3',4),('7/4',3)):
            for a in (Q(101,100), Q(9,5),Q(7,2)):
                o=Control(r,k,a)
                prev=0
                for i in range(o.n+2):
                    y=o.level(i)
                    self.assertEqual(y,max(1,min(a,(o.level(i+1)+o.level(i-k))/o.lam)))
                    self.assertGreaterEqual(y,prev)
                    prev=y
                self.assertEqual(o.level(0),1)
                self.assertEqual(o.level(o.n),a)

    def test_bellman(self):
        for r,k in (('4/3',3), ('6/5',4),('3/2',2)):
            o=Control(r,k,'14/5')
            for x in {1,o.cap,Q(3,2)}|{o.level(j) for j in range(o.n)}:
                y,z=o.allocation(x)
                self.assertEqual(y+z,o.lam*x)
                self.assertEqual(o.value(x),1+o.p*o.value(y)+(1-o.p)*o.value(z))
                for eps in (0,Q(1,128)):
                    laws=o.work_law(x,eps)
                    self.assertEqual(sum(prob*t for law in laws for prob,t in law),2)
                    for law in laws:
                        self.assertEqual(sum(prob for prob,t in law),1)
                        self.assertTrue(all(t>=eps and prob>0 for prob,t in law))
                    if not eps:
                        cont=sum(p*prob*o.value(o.c*x*t) for p,law in zip((o.p,1-o.p),laws)
                                 for prob,t in law)
                        self.assertEqual(o.value(x),1+cont)

    def test_extreme(self):
        o=Control('7/4',3,Q(7,4)**10)
        self.assertGreater(o.mean,10**39)
        self.assertLess(o.mean_first(o.cap),o.mean)
        self.assertGreater(o.debit_bound('1/1024'),Q(99,100)*o.mean)

    def test_domain(self):
        for args in ((1,2,4),(2,3,8),('3/2',1,10),('3/2',2,'2/3')):
            with self.assertRaises(ValueError):
                Control(*args)
        with self.assertRaises(ArithmeticError):
            Control('3/2',2,10,max_index=2)
        o=Control('3/2',2,10)
        for method,x in ((o.value,11),(o.allocation,0),(o.work_law,11),(o.debit_bound,1)):
            with self.assertRaises(ValueError):
                method(x)
