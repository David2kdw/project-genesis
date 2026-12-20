from __future__ import annotations

from heapq import heappop,heappush
import math
import unittest

import numpy as np

from genesis.fronts import Front,Lane,fan
from genesis.alternating import ReturnLaw


def enumerate_all(front,blocks,marks):
    """Process every offer from every first activation in calendar order."""
    q = [(0.,front.root,-1)]
    t = np.full(front.n,np.inf)
    would_repeat = np.zeros(front.n,bool)
    while q:
        when,dest,sender = heappop(q)
        if math.isfinite(t[dest]):
            if when>=t[dest]+blocks[dest]:
                would_repeat[sender] = True
            continue
        t[dest] = when
        for e,draws in zip(front.edges,marks):
            if e.source==dest:
                for u in draws:
                    heappush(q,(when+e.delay+u,e.target,dest))
    return t,would_repeat


class FrontChecks(unittest.TestCase):
    def test_direct(self):
        rng = np.random.default_rng(328436)
        for n in range(2,9):
            for _ in range(35):
                present = {(j,(j+1)%n) for j in range(n)}
                present |= {(j,k) for j in range(n) for k in range(n) if j!=k and rng.random()<.28}
                edges = [Lane(i,j,*rng.uniform(.1,4,3)) for i,j in sorted(present)]
                graph = Front(n,edges,root=int(rng.integers(n)))
                blocks = rng.uniform(1.,9.,n)
                marks = [np.sort(e.width*rng.random(rng.poisson(e.weight*e.width))) for e in edges]
                f = [[a[0] if len(a) else -1 for a in marks]]
                u = [[a[-1] if len(a) else -1 for a in marks]]
                t,late = graph.evaluate(f,u,blocks)
                times,actual = enumerate_all(graph,blocks,marks)
                np.testing.assert_allclose(times,t[0],rtol=1e-14)
                np.testing.assert_array_equal(actual,late[0])

    def test_exact_clock(self):
        f = Front(2,[Lane(0,1,2,5,1),Lane(1,0,2,5,1)])
        t,late = f.evaluate([[1,1],[0,1],[1,-1]],[[3,4],[3,3.99],[1,-1]],9.)
        np.testing.assert_array_equal(late[:,1],[True,False,False])
        self.assertEqual(f.critical_busy().tolist(),[9.,5.])
        self.assertEqual(f.critical_factors(9.).tolist(),[0.,.5])

    def test_pair(self):
        for rate in (.02,.1,.3,1.,2.,10.,100.):
            law = ReturnLaw.from_geometry(rate,10,2,5)
            self.assertAlmostEqual(fan(1,rate,1.,4.),math.exp(law.log_tail(2)),14)

    def test_star(self):
        for k in (2,3,4,20):
            edges = [Lane(0,i,2.,5.,1./k) for i in range(1,k+1)]
            edges += [Lane(i,0,2.,5.,1.) for i in range(1,k+1)]
            f = Front(k+1,edges)
            np.testing.assert_allclose(f.critical_factors(9.)[1:],k/(k+1))
            self.assertAlmostEqual(fan(k,1000.,0.,5.),1-(1./(k+1))**k)
        self.assertAlmostEqual(fan(10**8,10**8*math.log(10**8),1.,4.),1-math.exp(-1),7)

    def test_reject_wrong_assumptions(self):
        a = Lane(0,1,2.,5.,1.)
        with self.assertRaises(ValueError):
            Front(2,[a,a])
        with self.assertRaises(ValueError):
            Front(3,[a])
        f = Front(2,[a,Lane(1,0,2.,5.,1.)])
        for busy in (8.,10.):
            with self.assertRaises(ValueError):
                f.critical_factors(busy)
        with self.assertRaises(ValueError):
            f.evaluate([[1,3]],[[1,2]],9.)
