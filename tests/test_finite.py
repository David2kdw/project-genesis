import itertools
import math
import unittest

import numpy as np

from genesis.records import Rule
from genesis.finite import CountChain


class TestCount(unittest.TestCase):
    def test_k_one(self):
        r=Rule()
        finite=CountChain(r,1)
        t=finite.transition(1.)
        a=r.flip
        np.testing.assert_allclose(t.active,[
            [(1-a)*(1-math.exp(-r.high)),a*(1-math.exp(-r.high))],
            [a*(1-math.exp(-r.low)),(1-a)*(1-math.exp(-r.low))]])
        np.testing.assert_allclose(t.death,[math.exp(-r.high), math.exp(-r.low)])

    def test_restart_free_chain(self):
        r=Rule()
        finite=CountChain(r,7)
        for x in (0.,.3,1.):
            t=finite.transition(x)
            x0=finite.initial.active
            np.testing.assert_allclose(t.active.sum(1)+t.death,1.,atol=1e-14)
            full,err=finite.survival(x,[4,1,7],[2,20,1,15])
            self.assertLess(err,1e-12)
            for n,xs in zip([4,1,7],full):
                for T,p in zip([2,20,1,15],xs):
                    v=x0[n-1]
                    for _ in range(1,T):
                        v=v@t.active
                    self.assertAlmostEqual(p,v.sum(),places=13)

    def test_small_enumeration(self):
        # Enumerate ordered actions and occupied slots by hand, including
        # record-recruitment covariance conditional on the chosen actions.
        for w in ("output","uniform","external"):
            r=Rule(write=w)
            f=CountChain(r,3)
            p=.47
            kernel=f.step(p)
            row=np.zeros(7)
            for actions in itertools.product((0,1),repeat=3):
                g=sum(actions)
                h=g*r.high+(3-g)*r.low
                prob=p**g*(1-p)**(3-g)
                good={"output":g*r.high/h, "uniform":g/3, "external":1.}[w]
                aligned=r.flip+(1-2*r.flip)*good
                empty=math.exp(-h/3)
                for occupied in itertools.product((0,1),repeat=3):
                    n=sum(occupied)
                    mass=prob*(1-empty)**n*empty**(3-n)
                    if n==0:
                        row[-1]+=mass
                    else:
                        row[n-1]+=aligned*mass
                        row[n+2]+=(1.-aligned)*mass
            np.testing.assert_allclose(kernel.active[-1],row[:-1])
            self.assertAlmostEqual(kernel.death[-1],row[-1])

    def test_bounds_and_off(self):
        with self.assertRaises(ValueError):
            CountChain(Rule(depth=3),2)
        f=CountChain(Rule(write="off"),8)
        np.testing.assert_allclose(f.survival(0.,[2],[5])[0],f.survival(.7,[2],[5])[0])
        for initial in [[], [9], [False], [-1]]:
            with self.assertRaises(ValueError):
                f.survival(.4,initial,[8])
        with self.assertRaises(ValueError):
            f.survival(.4,[1],[0])

if __name__ == "__main__":
    unittest.main()
