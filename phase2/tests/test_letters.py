import csv
from fractions import Fraction as F
from math import exp
import unittest

import numpy as np
from mpmath import mp

from phase2.experiments.letters import OUT, counts, receipts
from phase2.models.letters import radial, retain


def four(z):
    return (1/z+z)/2, (1/z-z)/2


class TestLetters(unittest.TestCase):
    def test_rows(self):
        with (OUT/"receipts.csv").open() as fh:
            table = list(csv.DictReader(fh))
        self.assertEqual(len(table), 19)
        for row, saved in zip(receipts(), table, strict=True):
            for name in row.keys()-{"margin", "proper_duration"}:
                self.assertEqual(F(saved[name]), row[name])
            self.check_row(row, F(1), F(1))

    def check_row(self, row, H, h):
        a = F(row["acceleration"])
        if row["i"] == 1:
            self.time = self.place = 0
            self.z = F(1)
        # Integrate each arc in ground coordinates using change in four-
        # momentum. Independent of the null-coordinate integrations in radial.
        self.assertEqual(self.z, row["start"])
        for new, force in ((row["mid"], a), (row["end"], -a)):
            t, r = four(new)
            t0, r0 = four(self.z)
            self.assertEqual(t*t-r*r, 1)
            self.assertGreater((r-r0)/force, 0)
            self.time += (r-r0)/force
            self.place += (t-t0)/force
            self.z = new
        t, x = row["t"], row["r"]
        self.assertEqual((self.time, self.place), (t, x))
        d = row["light"]
        s, y = t-d, x+d
        self.assertGreater(abs(y), s)
        self.assertEqual(t-s, y-x)
        self.assertLess(t-s, H)
        g, gv = four(self.z)
        self.assertLess(g*(t-s)-gv*(x-y), h)

    def test_different_clocks(self):
        # Includes incoming motion at a late appointment.
        for H, h in ((1, 3), (3, 1), (F(7, 8), F(19, 3))):
            a = 1/F(2*H)+1/F(2*h)
            self.assertTrue(retain(a, 1, H, h))
            self.assertFalse(retain(a-F(1, 10**15), 1, H, h))
            self.assertFalse(retain(a, 2, H, h))
            self.check_row(dict(acceleration=a, **next(radial(a, [10**25], H, h))), H, h)

    def test_later_request_does_not_change_first(self):
        t = list(radial(2, [1234]))
        self.assertEqual(t, list(radial(2, [1234, 9999, 10**40]))[:1])
        self.assertFalse(retain(2, 4))
        with self.assertRaises(ValueError):
            list(radial(2, [1234, 9999, 10**40, 100]))

    def test_exact_thresholds(self):
        self.assertTrue(retain(0, 0))
        self.assertFalse(retain(0, 1))
        self.assertTrue(retain(F(3, 2), 2))
        self.assertFalse(retain(F(3, 2)-F(1, 10**80), 2))
        self.assertEqual([row['pass'] for row in counts()], [1, 2, 3, 8, 30, 530])
        self.assertEqual([row['stop'] for row in counts()], [1, 1, 2, 4, 10, 100])
        # Third receipt with a=2 impossible with three stops sufficiently far apart.
        self.assertGreater(3*(1-exp(-2*30/2)), 2)

    @mp.workdps(65)
    def test_approach_with_transverse_velocity(self):
        # Accumulate all four coordinates. Binary64 lost the crucial sign
        # when subtracting numbers near 4e7 (first case at j=8, journal 72).
        rng = np.random.default_rng(624)
        nodes, weights = mp.gauss_quadrature(40, "legendre")
        quad = [((t+1)/2, w/2) for t, w in zip(nodes, weights)]
        for j in range(120):
            b = mp.matrix([mp.mpf(t) for t in rng.normal(size=2)])
            a = mp.mpf(3)
            z0 = mp.mpf(rng.uniform(.2, 5))
            sigma = mp.mpf(rng.uniform(6, 12))
            r = 10+mp.norm(z0*b/a)**2
            C = mp.matrix([r+1, r, *(-z0*b/a)])
            self.assertGreater(C[0], mp.norm(C[1:]))
            K = 1+z0/a
            H = h = 5
            q = K/(2*h-1/a)
            e = mp.sqrt(z0*q)*mp.exp(-a*sigma/2)
            ell = 2*e*mp.norm(b)/a
            low = e*mp.exp(a*ell/2)
            self.assertLess(low, min(q, z0))
            self.assertLess(abs(sigma-ell-(mp.log(z0/low)+mp.log(q/low))/a), 1e-60)

            def state(z, tangent):
                p = z*tangent
                w = (1+mp.fdot(p, p))/z
                return mp.matrix([(w+z)/2, (w-z)/2, *p])

            paths = ((mp.log(z0/low)/a, lambda t: state(z0*(low/z0)**t, b)),
                     (ell, lambda t: state(low, b*(1-t))),
                     (mp.log(q/low)/a, lambda t: state(low*(q/low)**t, 0*b)))
            B = C.copy()
            for span, path in paths:
                acc = mp.matrix([mp.diff(lambda u: path(u)[k], .73)
                                 for k in range(4)])/span
                self.assertLess(mp.norm(acc[1:])**2-acc[0]**2-a*a, 1e-45)
                for t, w in quad:
                    B += (span*w)*path(t)
            V = paths[-1][1](1)
            lag = B[0]-B[1]
            self.assertLess(abs(lag-1-(z0+q-2*low)/a-ell*low), 1e-46)
            delta = (lag/2+h*q)/2
            P = B-mp.matrix([delta, -delta, 0, 0])
            self.assertGreater(mp.norm(P[1:]), P[0])
            if j == 8:
                self.assertLess(abs(mp.norm(P[1:])-P[0]-2.91466e-9), 1e-14)
            self.assertLess(delta, H)
            self.assertLess(delta*(V[0]+V[1]), h)
            new = B+V/a
            self.assertLess(new[0]-mp.norm(new[1:]), K*(2*a*h+1)/(2*a*h-1))


class TestMaps(unittest.TestCase):
    @mp.workdps(60)
    def test_sections(self):
        from phase2.experiments.letters import maps
        # Independent shell integral (375), including the end cap.
        nodes, weights = mp.gauss_quadrature(32, "legendre")
        for row in maps():
            tau = mp.mpf(row["age"])
            a = mp.mpf(float(row["acceleration"]))
            p0 = a*tau/2
            r0 = 2*(mp.cosh(p0)-1)/a
            T0 = 2*mp.sinh(p0)/a
            if T0-r0 >= 2:
                self.assertEqual(row["timing"], 0.)
                continue
            total = 4*mp.pi/3*((r0+1)**3-(T0-1)**3)
            self.assertLess(abs(total/row['directions']-1), 1e-11)
            end = 1+mp.lambertw((a-1)*mp.exp(p0-1))
            size = mp.quad(lambda z: mp.pi*(r0+z)*(1-z*z)/r0,
                           [T0-1-r0, 1])
            for x, w in zip(nodes, weights):
                s = end*(1+x)/2
                p = p0-s
                T = 2*(mp.sinh(p)+s*mp.cosh(p))/a
                r = 2*(mp.cosh(p)-1+s*mp.sinh(p))/a
                rho = T-1
                size += (w*end/2 * mp.pi*rho/r*(1-(rho-r)**2)
                         * 2*s*mp.sinh(p)/a)
            self.assertLess(abs(size/row["timing"]-1), 1e-11)

    def test_sixty_five(self):
        from math import expm1, pi
        from phase2.models.letters import atlas
        one = atlas(40)["single"]
        self.assertLess(-expm1(-.001*2**64*pi*(2+2/38)*exp(-40)), .397)
        self.assertGreater(-expm1(-.001*2**65*one), .6264)
        self.assertGreater(exp(60)/36, 2**65)
