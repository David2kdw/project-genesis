import unittest
import numpy as np
from genesis.finite import CountChain, Renewal
from genesis.lifetime import mean_time
from genesis.records import Rule
from genesis.randomness import stream


class TestLifetimes(unittest.TestCase):
    def test_tiny_loss(self):
        d=1.e-115
        # Alternating two-step chain. A subtractive solve would be singular.
        m=mean_time(Renewal(np.array([[0.,1.],[1.,0.]]),np.array([0.,d]),0.))
        np.testing.assert_allclose(m,2.e115)
        m=mean_time(Renewal(np.array([[1.]]),np.array([d]),0.))
        self.assertAlmostEqual(m[0]*d,1.)

    def test_order_and_panels(self):
        rng=stream(70109)
        for n in (2,11,70,590):
            a=rng.exponential(1.,(n,n+1))
            a/=a.sum(axis=1,keepdims=True)
            answer=np.linalg.solve(np.eye(n)-a[:,1:],np.ones(n))
            for h in ([1,3,11,17] if n<100 else [23,67]):
                perm=rng.permutation(n)
                k=Renewal(a[perm,1:][:,perm],a[perm,0],0.)
                x=mean_time(k,block=h)
                np.testing.assert_allclose(x,answer[perm],rtol=1e-12)

    def test_against_direct(self):
        t=CountChain(Rule(),9).transition(.41)
        exact=np.linalg.solve(np.eye(18)-t.active,np.ones(18))
        np.testing.assert_allclose(mean_time(t,block=4),exact)

    def test_invalid(self):
        with self.assertRaises(ArithmeticError):
            mean_time(Renewal(np.eye(2),np.zeros(2),0.))
        with self.assertRaises(ValueError):
            mean_time(Renewal(np.eye(2),np.ones(2),0.))


if __name__=="__main__":
    unittest.main()
