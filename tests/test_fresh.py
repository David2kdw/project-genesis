import unittest
from fractions import Fraction
from decimal import Decimal as D,localcontext

from genesis.fresh import UNIT,response,grid,expected


class TimeBounds(unittest.TestCase):
    def test_outward(self):
        with localcontext() as ctx:
            ctx.prec=80
            for k in (0,1,2,123456,UNIT,9*UNIT+11,10*UNIT):
                exact = UNIT*(1-(-D(3*k)/D(20*UNIT)).exp())
                self.assertLessEqual(response(k,1,False),exact)
                self.assertGreaterEqual(response(k,1,True),exact)
                self.assertLessEqual(response(k,1,True)-response(k,1,False),230)

    def test_one_generation(self):
        self.assertEqual(expected(15,20,False),Fraction(9,20))
        self.assertEqual(expected(15,20),Fraction(667,800))
        self.assertEqual(expected(15,16,False),0)
        self.assertEqual(expected(15,8,True),1)
        at = grid(15,16,(17,20),"active")
        future = grid(15,16,(17,20),"viable")
        self.assertEqual(at[17]["point_lo"],0)
        p = 1-(-D(".45")).exp()
        for h,key,value in ((at[20],"point",p),
                            (at[20],"avg",(19-p/D(".15"))/20),
                            (future[17],"point",1-(-D("1.5")).exp())):
            self.assertLessEqual(h[key+"_lo"],value*h[key+"_den"])
            self.assertGreaterEqual(h[key+"_hi"],value*h[key+"_den"])

    def test_no_gap(self):
        for d in (0,1,4):
            self.assertEqual(grid(d,4,(18,21,30),"active"),grid(d,4,(18,21,30),"viable"))
        with self.assertRaises(ValueError):
            grid(.25,3)
