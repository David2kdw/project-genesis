from fractions import Fraction as Q
from math import comb,isqrt
import random
import unittest

import numpy as np
from scipy.optimize import minimize

from experiments.affine_opt import fit,domain,propose
from experiments.visit_pairs import laws
from genesis.affine_visits import archived
from tools.check_affine import ONE,UNITS,affinity,power_floor,point,setup,upper,verify


def binom(m,p):
    return [comb(m,i)*p**i*(1-p)**(m-i) for i in range(m+1)]


def objective(m,n,p,a,g,H):
    mu = moment = Q(0)
    for j,prob in enumerate(binom(m,p)):
        score = g[min(j,len(g)-1)]
        mu += prob*score
        moment += prob*(score**2)
    return ((int(p==0)*H-a-mu)**2+moment/n)/(H**2)


class IntegerChecks(unittest.TestCase):
    def test_power(self):
        for i,j in [(0,11),(3,17),(999,1001),(1,1)]:
            for n in (0,1,2,13,137,715):
                t = Q(i,j)**n*ONE
                z = power_floor(i,j,n)
                self.assertTrue(z<=t<=z+2*n)

    def test_mesh_values(self):
        g = random.Random(46197)
        for m in (2,9,131,505):
            for length in (2,min(m+1,7),min(m+1,49)):
                a = g.randint(-123,230)
                score = [g.randint(-150,225) for _ in range(length)]
                S = setup(m,a,score)
                H,n = 71,25
                for p in (Q(1,1000),Q(1,10),Q(51,52),Q(1)):
                    u = point(p.numerator,p.denominator,S,n,H)
                    exact = objective(m,n,p,a,score,H)*UNITS
                    self.assertTrue(exact<=u<=exact+2)

    def test_upper_all(self):
        c = dict(visits=9,fields=13,floor="1/40",intercept=29,score=[19,2,-12,-41,1])
        atom,grid,hi = upper(c,53)
        for j in [0,*range(10,401)]:
            exact = objective(9,13,Q(j,400),29,c["score"],53)
            self.assertLessEqual(exact,hi)
            if not j:
                self.assertEqual(exact,atom)

    def test_lower(self):
        w = [[0,19,2],[2,6,9],[3,4,13],[10,1,6]]
        for m in [2,15,128,133,256]:
            x = [0]*(m+1)
            y = x.copy()
            for u,a,b in w:
                for i in range(m+1):
                    p = comb(m,i)*u**i*(10-u)**(m-i)
                    x[i]+=p*a
                    y[i]+=p*b
            # Exact numerators, then high-precision upper and lower square roots.
            p = [isqrt((a*b)<<2000) for a,b in zip(x[:129],y[:129])]
            exact = Q(sum(p),30*10**m*(1<<1000))
            measured = affinity(m,w,10,30)
            self.assertLessEqual(measured,exact)
            self.assertLess(exact-measured,Q(129,30*10**m)+Q(1,10**45))
        bad = dict(visits=4,fields=100,floor="1/4",score=[1,1],intercept=0,pair=w)
        with self.assertRaises(ValueError):
            verify((bad,10,30,1))

    def test_reconstruction(self):
        for m,k in [(4,4),(18,18),(12,3)]:
            _,stats,w,p,q = laws(m,k,Q(1,32),Q(1),80)
            self.assertLess(stats["moment"],1.e-70)
            self.assertLess(stats["count_mass"],1.e-70)
            if k==m:
                self.assertLess(stats["tv"],1.e-70)
            else:
                self.assertGreater(stats["tv"],1.e-6)


class AffineScore(unittest.TestCase):
    def test_consumer(self):
        s = archived(512,10**6,"0.0001")
        self.assertLess(s.upper,Q(74,1000))
        for j in (0,1,12,47,48,49,384,512):
            x = s.estimate(int(i==j)*10**6 for i in range(513))
            correct = 1-Q(s.intercept+s.values[min(48,j)],s.denominator)
            self.assertEqual(x,min(1,max(0,correct)))
        tiny = archived(4,100,Q(1,10000))
        self.assertEqual(tiny.upper,Q(1,4))
        self.assertEqual(tiny.estimate([20]*5),Q(1,2))
        for h in ([20]*6,[25,25,25,26,-1],[19]*5):
            with self.assertRaises(ValueError):
                tiny.estimate(h)
        with self.assertRaises(ValueError):
            archived(512,500,"0.0001")
        with self.assertRaises(ValueError):
            archived(512,10**6,.0001)

    def test_derivatives(self):
        data = domain(.01,8,35,width=5,density=5)
        w = np.arange(1.,len(data.nodes)+1)
        w /= w.sum()
        d = np.cos(np.arange(len(w)))
        d = w*(d-w@d)
        q = fit(data,w)
        np.testing.assert_allclose(q.a,w@data.f)
        self.assertAlmostEqual(w@data.matrix@q.g,0.,places=11)
        h = .0001
        p,m = fit(data,w+h*d),fit(data,w-h*d)
        self.assertAlmostEqual((p.value-m.value)/(2*h),q.risk@d,places=9)
        z = (d/w)@q.factor
        self.assertAlmostEqual(((p.risk-m.risk)@d)/(2*h),-2*z@z,places=9)

    def test_small_epigraph(self):
        for m,n in ((3,4),(6,30),(8,100)):
            data = domain(.08,m,n,width=m,density=6)
            q,_ = propose(data,tolerance=1.e-6)
            F,y = data.matrix,data.f
            def constraints(x):
                return x[-1]-(x[0]+F@x[1:-1]-y)**2-F@(x[1:-1]**2)/n
            ans = minimize(lambda x:x[-1],np.r_[.5,np.zeros(F.shape[1]),.25],
                           method="SLSQP",constraints=[dict(type="ineq",fun=constraints)],
                           options={"ftol":1.e-11,"maxiter":400})
            self.assertTrue(ans.success)
            self.assertTrue(q.value-1.e-8<=ans.fun<=q.risk.max()+1.e-8)
            self.assertLess(q.risk.max()-q.value,2.e-6)


if __name__=="__main__":
    unittest.main()
