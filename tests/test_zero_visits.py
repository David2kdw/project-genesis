"""Checks of the two population-law certificates, independent of R code."""
from __future__ import annotations

from decimal import Decimal, localcontext

from math import comb, exp, log, sqrt
import unittest

from experiments.provision_proof import SCALE, num
from experiments.zero_visits import certify, decay, log_box, void
from experiments.zero_resolution import cells, crossing, resolution


def midpoint(x):
    return (x.lo+x.hi)/(2*SCALE)


def independent_law(params,m):
    # Conditional on J persistent individuals, the hit count is binomial.
    psi,ell,b,q = map(midpoint,params)
    ps = [1-psi]+[0.]*m
    w = psi*exp(-b)
    for j in range(100):
        p = 1-exp(-ell*q)*(1-q)**j
        for k in range(m+1):
            ps[k] += w*comb(m,k)*p**k*(1-p)**(m-k)
        w *= b/(j+1)
    return ps


class StructuralZeros(unittest.TestCase):
    def test_transcendental_enclosures(self):
        with localcontext() as c:
            c.prec = 210
            for k in ("0","0.000001",".42","1","9","16"):
                x = num(k)
                exact = (-Decimal(k)).exp()
                f = decay(x)
                self.assertLessEqual(f.lo,exact*SCALE)
                self.assertGreaterEqual(f.hi,exact*SCALE)
                t = log_box(f)
                self.assertLessEqual(t.lo,-Decimal(k)*SCALE)
                self.assertGreaterEqual(t.hi,-Decimal(k)*SCALE)

    def test_contraction_and_local_rank(self):
        for m in (4,5):
            b,z = certify(m)
            self.assertLess(b["correction_over_radius_0"].hi,SCALE//10**16)
            self.assertLess(b["derivative_row_bound_0"].hi,SCALE//10**34)
            self.assertLess((b["slope_base"]*b["slope_rival"]).hi,0)
            self.assertLess(z["base"][0].hi,z["rival"][0].lo)
            self.assertGreater(abs(midpoint(z["base"][3])-midpoint(z["rival"][3])),.05)

    def test_independent_positive_count_calculation(self):
        for m in (4,5):
            _,z = certify(m)
            for n in (m,m+1):
                a,b = (independent_law(p,n) for p in z.values())
                self.assertAlmostEqual(sum(a),1.,13)
                self.assertAlmostEqual(sum(b),1.,13)
                for p,ref in zip(z.values(),(a,b)):
                    law = list(cells([void(p,i) for i in range(n+1)],n))
                    for count,atom in zip(ref,law):
                        self.assertAlmostEqual(count,midpoint(atom),14)
                tv = .5*sum(abs(x-y) for x,y in zip(a,b))
                if n == m:
                    self.assertLess(tv,3e-15)
                else:
                    self.assertGreater(tv,1e-5)
                    self.assertAlmostEqual(tv,2**m*abs(a[0]-b[0]),13)

    def test_inverse_slope_formula(self):
        # Direct derivative of -d/dx log(-F') at x versus slope form (2).
        for a,b,p in ((.04,1.,log(10/9)),(.5,4.631,log(2)),(2.,.2,.7)):
            for x in (-1.,0.,1.,6.):
                def value(u):
                    g = a + p*b*exp(-p*u)
                    return g+p-p*a/g
                v = value(x)
                h = 1e-5
                z = sqrt((v-p)**2+4*a*p)
                self.assertAlmostEqual((value(x-h)-value(x+h))/(2*h),.5*(v+p-z)*z,7)

    def test_separation_bounds(self):
        self.assertEqual(crossing(num(".9"),".6"),5)
        self.assertEqual(crossing(num(".9"),".2"),16)
        for m in (4,5):
            results = [r for r in resolution(9) if r["equal_through"] == m]
            self.assertGreater(results[0]["necessary90"],10**6)
            self.assertTrue(all(r["necessary90"]<r["sufficient90"] for r in results))
            self.assertTrue(all(b["necessary90"] < a["necessary90"] for a,b in zip(results,results[1:])))
