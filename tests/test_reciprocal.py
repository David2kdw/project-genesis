from fractions import Fraction as Q
import unittest

from genesis.reciprocal import harmonic,endpoints,optimum
from genesis.horizons import plan,power
from genesis.visit_risk import return_worst


class Reciprocal(unittest.TestCase):
    def test_harmonic(self):
        s = 0
        for m in range(301):
            self.assertEqual(harmonic(m),s)
            s += Q(1,m+1)

    def test_caps(self):
        for b in (1,2,3,4,7,9,16,25,55,72,101,128,257,512,1024):
            v = plan(power(b,1.))
            for m in range(1,b+1):
                z = max(endpoints(b,m))
                a = return_worst(v,m).risk
                self.assertAlmostEqual(float(z),a.mse,places=12)
            r = [endpoints(b,m) for m in range(1,b+1)]
            u,s = optimum(b)
            self.assertEqual(u[0],min(x[0] for x in r))
            self.assertEqual(s[0],min(map(max,r)))
            self.assertEqual(r[u[1]-1][0],u[0])
            self.assertEqual(max(r[s[1]-1]),s[0])

    def test_analytic_curves(self):
        for b in (2,3,4,12,64,128,1024,8192,2**21):
            for m in range(2,min(b+1,51)):
                h = [Q(1,j+1) for j in range(m+1)]
                n = b//2
                def risk(x):
                    return x[-1]**2+(2*sum(x[:-1])-1-(2*m-1)*x[-1]-(1-x[-1])**2)/n
                a,c = endpoints(b,m)
                self.assertEqual(a,risk(h))
                i = m//2
                self.assertEqual(c,risk(h[:i]+[h[i]*(m-j)/(m-i) for j in range(i,m+1)]))

    def test_log_bridge(self):
        for m in range(2,26):
            for i in range(m):
                d,r = m-i,i+1
                l,h = Q(i,r),Q(r,r+1)
                for t in (h,(l+h)/2,l or h/4):
                    c = t**d/r
                    a = [Q(1,j+1) for j in range(i+1)]
                    a.extend(t**k/r for k in range(1,d+1))
                    self.assertEqual(a[-1],c)
                    self.assertTrue(all(q<=Q(1,k+1) for k,q in enumerate(a)))
                    S = sum((Q(k,d)*a[i+k]/c for k in range(1,d)),Q(0))
                    w = 1/t
                    self.assertEqual(S,w*(w**d-1-d*(w-1))/(d*(w-1)**2))
                    self.assertGreaterEqual(S+Q(1,2),(m-1)*(1-(m+1)*c))
                    n = m*m
                    q = 2*sum(a[:-1])-1-(2*m-1)*c
                    for k in range(6):
                        p = Q(k,5)
                        v = p**2*c**2+(p*q-p*p*(1-c)**2)/n
                        self.assertLessEqual(v,endpoints(2*n,m)[0])

    def test_not_always_uniform(self):
        from genesis.reciprocal import mixture_bounds
        from math import factorial
        for m in range(3,25):
            n = m*(m-1)+1
            u,hi,k = mixture_bounds(2*n)
            self.assertEqual(u,endpoints(2*n,m)[0])
            # Shifted Legendre perturbation with unit amplitude.
            z = Q(factorial(m)**2,factorial(2*m+1))
            c = Q(1,m+1)-z
            q = 2*harmonic(m)-1-(2*m-1)*c
            v = c*c+(q-(1-c)**2)/n
            self.assertGreater(v,u)
            self.assertLessEqual(v,hi)
            self.assertEqual(hi,endpoints(2*n,k)[0] if k*k<=n else max(endpoints(2*n,k)))
            u,v,_ = mixture_bounds(2*m*m)
            self.assertEqual(u,v)

    def test_bad(self):
        for b in (-1,1.0,True,0):
            with self.assertRaises(ValueError):
                optimum(b)


if __name__=="__main__":
    unittest.main()
