import math
import unittest

import numpy as np

from genesis.coverage import CountLaw, Pulse, cluster, exposure, union


class TestCoverage(unittest.TestCase):
    def test_singleton_and_pmf(self):
        p = Pulse(1.5, 2, 800)
        law = cluster(1.5, [(1,[p])])
        self.assertEqual(law.rates, (3,))
        self.assertEqual(law.cumulant(2),3)
        self.assertAlmostEqual(law.pmf(1)[1],math.exp(-3)*3)
        self.assertEqual(cluster(0,[(1,[])],[]).pmf(1),[1.,0.])

    def test_duplicate(self):
        p = Pulse(0, 10, 2)
        law = cluster(.1, [(1,[p]*5)], [10,10])
        self.assertEqual(law.rates,(0,0,0,0,1))
        self.assertEqual(law.cumulant(2),25)
        self.assertAlmostEqual(law.pmf(5)[5],math.exp(-1))
        self.assertAlmostEqual(law.thin(.3,shared=True).void,math.exp(-.3))
        self.assertAlmostEqual(law.thin(.3).void,math.exp(-1+.7**5))
        self.assertAlmostEqual(law.thin(.3).cumulant(1),1.5)
        self.assertAlmostEqual(sum(law.thin(.3).pmf(50)),1.)

    def test_finite_horizon(self):
        ps = [Pulse(0,2,10),Pulse(1,2,10)]
        self.assertEqual(exposure(ps,[11.5],horizon=(0,12)),(1.,.5))
        self.assertEqual(exposure(ps,[11.5],retarded=False,horizon=(0,12)),(2.,1.))
        self.assertEqual(exposure(ps,[0],horizon=(0,12)),(0,0))
        self.assertEqual(exposure(ps,[0,1],dwell=2),(2.,4.))

    def test_mixture(self):
        p = Pulse(0,10,0)
        q = Pulse(5,10,5)
        self.assertEqual(cluster(.1,[(.5,[p,q]),(.5,[p,p])]).rates,(1,.5))
        self.assertEqual(exposure([p,q],retarded=False),(10,5))
        self.assertEqual(exposure([p,q],[0,10]),(20,10))

    def test_brute_integer_grids(self):
        rng = np.random.default_rng(302)
        for _ in range(120):
            pulses = [Pulse(a,b+1,c) for a,b,c in rng.integers(0,10,(7,3))]
            visits = rng.integers(0,30,5)
            dwell = int(rng.integers(4))
            for delayed in (True,False):
                grid = np.zeros(len(pulses)+1)
                for origin in np.arange(-10,14)+.5:
                    hits = 0
                    for signal in pulses:
                        a = origin+signal.delay+delayed*signal.distance
                        hits += int(np.any((visits+dwell>a)&(visits<a+signal.duration)))
                    grid[hits] += 1
                self.assertEqual(exposure(pulses,visits,dwell=dwell,retarded=delayed,
                                          horizon=(-10,14)),tuple(grid[1:]))

    def test_causal_chain(self):
        slow = [Pulse(20*i,10,100-8*i) for i in range(5)]
        fast = [Pulse(10*i,10,100-8*i) for i in range(5)]
        self.assertEqual(sum(exposure(slow)),50)
        self.assertEqual(sum(exposure(fast)),18)
        self.assertEqual(sum(exposure(fast,retarded=False)),50)
        for gap in range(23):
            law = cluster(.1,[(1,fast)],[0,gap])
            self.assertAlmostEqual(sum(law.rates),.1*(18+min(18,gap)))

    def test_validation(self):
        for callback in [lambda:union([(1,0)]),lambda:Pulse(1,-1,2),
                         lambda:Pulse(0,0,5),lambda:exposure([],dwell=-1),
                         lambda:cluster(.2,[]),lambda:cluster(.2,[(.9,[])]),
                         lambda:CountLaw((-1,)),lambda:CountLaw((1,)).thin(-1)]:
            with self.assertRaises(ValueError):
                callback()
        self.assertEqual(union([(3,4),(5,8),(4,5)]),[(3,8)])

    def test_counterexamples(self):
        pulses = [Pulse(0,1,0),Pulse(2,1,0)]
        self.assertEqual(sum(exposure(pulses,[0,2,4])),4)
        self.assertEqual(sum(exposure(pulses,[0,1,4])),6)
        for distance, target in [(92,15),(108,17)]:
            f = [Pulse(0,15,100),Pulse(10,2,distance)]
            self.assertEqual(sum(exposure(f)),target)
            self.assertEqual(sum(exposure(f,retarded=False)),15)

    def test_continuous_quiet(self):
        pulses = [Pulse(0,1,0),Pulse(3,1,0),Pulse(10,1,0)]
        for t in np.arange(0,12,.5):
            self.assertEqual(sum(exposure(pulses,dwell=t)),3+t+min(t,2)+min(t,6))
            single = [Pulse(0,18,100)]
            inward = [Pulse(i*10,10,100-8*i) for i in range(5)]
            for visits in [(0,), (0,1,12,35,116)]:
                self.assertEqual(sum(exposure(single,visits,dwell=t)),
                                 sum(exposure(inward,visits,dwell=t)))
