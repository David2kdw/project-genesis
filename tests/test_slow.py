import unittest

import numpy as np

from experiments.slow_modes import slope
from genesis.exchange import GAP_COEFFICIENT
from genesis.offer_time import boundary, gap
from genesis.slow import components, ALPHA, T0, C0, slow_scores, delay, reduced


class DelayTest(unittest.TestCase):
    def test_two_scores(self):
        rng = np.random.default_rng(111)
        for _ in range(10):
            z = rng.random((2,2,3))
            y,d = slow_scores(z)
            target = np.array([z[i,i] @ [1+ALPHA*(1-2*i),1-ALPHA*(1-2*i),1]
                               for i in (0,1)])/(1+ALPHA*T0)
            np.testing.assert_allclose([(y+d)/2,(y-d)/2],target,atol=2.e-15)
        u,v = components()
        np.testing.assert_allclose(slow_scores(.4*u+1.3*v),(1.7,-.9))

    def test_exact_quadratic(self):
        self.assertEqual(str(slope()),"9785461426875/984178734662")
        self.assertEqual(float(slope()), GAP_COEFFICIENT)
        h = 1.e-4
        extrapolated = (2*gap(boundary(h/2))/(h/2)**2-gap(boundary(h))/h**2)
        self.assertAlmostEqual(extrapolated,GAP_COEFFICIENT,delta=.0001)

    def test_dynamics(self):
        for service,k in (("reciprocal",1.),("collision",.5)):
            t,dt = 1.7,1.e-5
            for size,bias in [(np.inf,1.),(np.inf,0.),(24.,.35),(4.,-.7)]:
                z = reduced([t-dt,t,t+dt],service,total=size,tilt=bias)
                n,x = z[1]
                q = np.column_stack((z[:,0],z[:,0]*z[:,1]))
                np.testing.assert_allclose((q[2]-q[0])/(2*dt),
                    [-C0*n*n*(k-ALPHA*x*x),-n*x*(1+C0*(k-ALPHA)*n)],atol=1.e-7)
                alt = reduced([t],service,total=size,tilt=-bias)[0]
                np.testing.assert_allclose(alt,[n,-x],atol=1.e-10)
            early = reduced([1.e-5],service)[0]
            self.assertAlmostEqual((1-early[1])*1.e5,(k-ALPHA)/(k+ALPHA),delta=2.e-5)
            self.assertAlmostEqual(early[0]*1.e-5,1/(C0*(k-ALPHA)),delta=.0003)

    def test_integrated_delay(self):
        for service,k in (("reciprocal",1.),("collision",.5)):
            t = np.linspace(1.e-8,36.,18001)
            x = reduced(t,service)[:,1]
            integral = np.trapezoid(x*x,t)*ALPHA/k
            lag,z = delay(service)
            self.assertAlmostEqual(integral,lag,delta=2.e-7)
            self.assertLess(abs(z),1.e-12)
        self.assertRaises(ValueError,reduced,[0.])
        self.assertRaises(ValueError,reduced,[1.],tilt=.5)
        self.assertRaises(ValueError,reduced,[1.],"matching")
