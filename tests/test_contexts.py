import unittest
from itertools import product

import numpy as np

from genesis.contexts import aggregate,independent_sign,moment_matrix
from genesis.finite import CountChain,Renewal
from genesis.lifetime import mean_time
from genesis.records import Rule,Register


class TestBanks(unittest.TestCase):
    def test_grouping(self):
        k=6
        t=CountChain(Rule(),k).transition(.53)
        for c in (1,2,3):
            grouped=aggregate(t,c)
            # Independently enumerate every labeled pattern and chosen context.
            for signs in product((0,1),repeat=c):
                rows=np.zeros((k,(c+1)*k))
                for i,j in enumerate(signs):
                    for new in (0,1):
                        num=sum(signs)+new-j
                        rows[:,num*k:(num+1)*k]+=t.active[j*k:(j+1)*k,new*k:(new+1)*k]/c
                b=sum(signs)
                np.testing.assert_allclose(rows,grouped.active[b*k:(b+1)*k])
            np.testing.assert_allclose(mean_time(grouped,band=2*k-1,block=5),mean_time(grouped))
        with self.assertRaises(ValueError):
            mean_time(t,band=0)

    def test_fresh_reference(self):
        # An external reference refreshed after every visit at v=1-alpha.
        # From a stationary initial bank, distinct observations then have
        # independent relative correctness, for every C.
        from scipy.stats import binom
        k=8
        rule=Rule(write="external")
        t=CountChain(rule,k).transition(.72)
        v=1.-rule.flip
        target=mean_time(independent_sign(t,v))
        for c in (1,3,7):
            m=mean_time(aggregate(t,c),block=3,band=2*k-1).reshape(c+1,k)
            mu=binom.pmf(np.arange(c+1),c,1-v)
            np.testing.assert_allclose(mu@m,target,rtol=1e-13)

    def test_tensor(self):
        r=Rule()
        model=Register(r)
        for x in (.25,.59,.75):
            y=(r.low+r.spread*model.match(x))[::-1]
            p=model.matrix(x).toarray()[::-1,::-1]
            for s in (-.2,0.,.45,2.):
                a=moment_matrix(p,y,s,1)
                rho=max(abs(np.linalg.eigvals(a)))
                for c in (2,3,4):
                    tensor=np.zeros((2**c,2**c))
                    for i in range(c):
                        tensor+=np.kron(np.eye(2**i),np.kron(a,np.eye(2**(c-1-i))))/c
                    self.assertAlmostEqual(rho,max(abs(np.linalg.eigvals(tensor))),places=10)
                    reduced=moment_matrix(p,y,s,c)
                    self.assertAlmostEqual(rho,max(abs(np.linalg.eigvals(reduced))),places=10)


if __name__=="__main__":
    unittest.main()
