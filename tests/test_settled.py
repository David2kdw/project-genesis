import unittest
from fractions import Fraction as Q
from itertools import product

from experiments.control import rescue
from experiments.control_check import audit,chain_check
from experiments.feedback import separation
from experiments.tilted import resolve
from genesis.control import Control
from genesis.reserve_exact import Ladder
from genesis.settled import Settled,TopChain
from genesis.stationary import excursion


class SettledTests(unittest.TestCase):
    def test_no_store_and_single_operation(self):
        inactive=Settled('3/2',3,1)
        self.assertEqual(inactive.mean,0)
        self.assertEqual(inactive.value(1),0)
        with self.assertRaises(ValueError):
            inactive.allocation(1)
        single=Settled('3/2',3,inactive.start)
        self.assertEqual(single.mean,1)
        self.assertEqual(single.fraction,0)
        self.assertEqual(single.allocation(single.start),(1,1))

    def test_full_lottery(self):
        p=Settled('3/2',3,2)
        a=1/(p.lam-1)
        for z in range(9):
            b=p.start+(a-p.start)*z/8
            o=Settled('3/2',3,b)
            self.assertEqual(o.n,0)
            self.assertEqual(o.mean,1/(1-o.p*o.fraction))
            if 0<z<8:
                self.assertLess(o.first_deterministic(),o.mean)
            else:
                self.assertEqual(o.first_deterministic(),o.mean)
        test=Settled('3/2',3,a+Q(1,100))
        self.assertEqual(test.n,3)
        self.assertLess(test.first_deterministic(),test.mean)
        self.assertLess(test.value(test.start),test.value(test.start,envelope=True))

    def test_exact_bellman_and_budget(self):
        for r,k,a in (("6/5",3,"13/10"),("4/3",2,"9/5"),("3/2",3,"7/3")):
            for cls in (Control,Settled):
                obj=cls(r,k,a)
                checks=audit(obj)
                self.assertGreater(checks,1)
                self.assertEqual(chain_check(obj)[1],obj.mean)

    def test_top_and_anchors(self):
        for (r,k),units in product((("6/5",3),("4/3",2),("7/4",3)),(1,3,5,8)):
            o=Settled(r,k,Q(r)**units)
            chain=TopChain(o.n,o.p,k)
            self.assertEqual(chain.mean(o.fraction),o.mean)
            self.assertEqual(chain.mean(1),Ladder(o.n,o.p,k).full_mean())
            at=Settled(r,k,o.anchors[1])
            self.assertEqual(at.fraction,1)
            self.assertEqual(at.mean,chain.mean(1))
            for m in (1,4,23,256):
                fraction=chain.mean(Q((o.fraction*m)//1,m))/o.mean
                self.assertGreaterEqual(fraction,o.menu_bound(m))
                self.assertLessEqual(fraction,1)
            if o.n:
                self.assertEqual(chain.mean(0),Ladder(o.n-1,o.p,k).full_mean())

    def test_closed_set_and_grid(self):
        for r,k,n in (('3/2',3,4),('4/3',3,14),('7/4',3,3)):
            obj=Settled(r,k,Q(r)**n)
            self.assertIsNotNone(obj.cutoff)
            threshold=obj.level(obj.cutoff-1)
            starts={obj.level(j) for j in range(obj.n+1)}
            for j in range(obj.cutoff,obj.n+1):
                x,y=obj.level(j-1),obj.level(j)
                starts.add(Q(((x+y)*obj._d)//2,obj._d))
            for x in starts:
                laws=obj.safe_grid(x)
                total=0
                value=1
                for p,law in zip((obj.p,1-obj.p),laws):
                    for chance,y in law:
                        self.assertTrue(y>=threshold or y==1 or
                                        y in [obj.level(i) for i in range(obj.cutoff)])
                        self.assertEqual((chance*obj.lam.denominator).denominator,1)
                        total+=chance*y
                        value+=p*chance*obj.value(y)
                self.assertEqual(total,obj.lam*x)
                self.assertEqual(value,obj.value(x))
                y,z=obj.safe_move(x)
                self.assertEqual(1+obj.p*obj.value(y)+(1-obj.p)*obj.value(z),obj.value(x))

    def test_bridge(self):
        obj=Settled('4/3',3,Q(4,3)**15)
        self.assertTrue(obj.bridge)
        for j in range(401):
            x=obj.contact+(obj.cap-obj.contact)*j/400
            y,z=obj.deterministic(x)
            self.assertTrue(y>=obj.contact and (z==1 or z>=obj.contact))
            self.assertEqual(obj.value(x),1+obj.p*obj.value(y)+(1-obj.p)*obj.value(z))

    def test_feedback_separation(self):
        for a in ["6/5","13/10","5/3","81/16"]:
            obj=Settled('3/2',3,a)
            gap,_,_=separation(obj)
            self.assertEqual(gap>0,obj.cap>1/(obj.lam-1))
            self.assertGreaterEqual(obj.mean-gap,1)

    def test_stationary_brackets(self):
        obj=Settled('3/2',3,Q(3,2)**4)
        c,p,cap=obj.c,obj.p,obj.cap
        lower=excursion(cap,c,p,'2920727/4767744','2920727/4767744',384,upper=False)[0]
        self.assertGreater(lower,Q('131.808082319'))
        self.assertLess(lower,Q('131.808917743'))
        z=excursion(cap,c,p,'3/5','61/100',96)[0]
        for s in [Q('3/5'),Q('121/200'),Q('61/100')]:
            self.assertLessEqual(excursion(cap,c,p,s,s,96,upper=False)[0],z)
        with self.assertRaises(ValueError):
            excursion(cap,c,p,'3/5','61/100',12)

    def test_ladder_stationary_crosscheck(self):
        for r,k,n in (("6/5",3,2),("4/3",2,1),("3/2",3,4)):
            o=Settled(r,k,Q(r)**(n+k))
            fixed=Ladder(n,o.p,k)
            val=fixed.full_mean()+rescue(o,fixed)
            m,lo,hi,bonus=resolve(r,k,n)
            self.assertTrue(lo<=hi<=Q(r))
            self.assertEqual(len(bonus),k)
            self.assertGreaterEqual(m,k+n)
            self.assertLessEqual(excursion(o.cap,o.c,o.p,o.p,o.p,128,upper=False)[0],val)
            self.assertGreaterEqual(excursion(o.cap,o.c,o.p,o.p,o.p,128)[0],val)
