"""Direct geometry, uninterrupted quadrature and a second high-precision solver."""
import csv
from functools import lru_cache
from math import inf, isfinite, log, log1p, pi, sqrt
import unittest

from mpmath import mp
import numpy as np
from scipy.integrate import quad

from phase2.experiments.sky import DATES, OUT, RATES
from phase2.models.sky import EDGE, L, TASKS, Sky


def table(name):
    with (OUT/f"{name}.csv").open(newline="") as f:
        yield from csv.DictReader(f)


# Independent evaluation with the upper incomplete gamma function, in absolute
# comoving units. Keep the small exponential edge term even at n=1024.
hi = mp.clone()
hi.dps = 200
c = hi.log(2)/2


@lru_cache(maxsize=None)
def tail(k, s):
    if s > 2200:
        # Dropped terms < 1e-322 for all k in the experiment.
        return hi.zero
    return 2*hi.exp(16*c)*hi.gammainc(1+k, c*(s+16), hi.inf)/(16**k*c**(1+k))


def clearance(k, beta, n, m, task):
    k = hi.mpf(k)
    x, y = hi.mpf(n+16), m+16
    h = 2 if task == "old_addresses" else 1
    move = task == "descendants"

    def radius(z):
        return (z/16)**k*(1-hi.power(2, 16-z) if z < 2216 else 1)

    def original(z):
        base = z**k/k if k else hi.log(z)
        addition = z**(k-1)/(k-1) if k != 1 else hi.log(z)
        return (base+beta*addition)/16**k

    if k == 1 and move:
        # y may exceed 10**900. Integrate dp/ds minus the derivative
        # of the moving radius as a single function.
        part = beta*hi.log(y/x)-x+(y*hi.power(2, 16-y) if y < 2216 else 0)
        main = part/16
    else:
        main = original(y)-original(x)-(radius(y) if move else 0)
    return main-h*radius(x)+tail(k, x-16)-tail(k, y-16)


class PhotoTests(unittest.TestCase):

    def test_locations_and_steps(self):
        grid = np.zeros((1, 3))
        offsets = np.array(np.meshgrid(*([[-1., 1.]]*3))).reshape(3, -1).T
        for n in range(5):
            new = grid[:, None, :]+EDGE/2**(n+2)*offsets[None]
            for k in RATES:
                sky = Sky(k)
                radius = np.linalg.norm(grid*sky.B(n), axis=1).max()
                self.assertAlmostEqual(radius*2**n/sky.B(n), 2**n-1, places=11)
                self.assertAlmostEqual(radius, sky.radius(n))
                travel = new*sky.B(n+1)-grid[:, None, :]*sky.B(n)
                d = np.linalg.norm(travel, axis=2).max()
                light = quad(sky.integrand, n, n+1)[0]
                self.assertGreater(light, d)
                self.assertAlmostEqual(sky.motion(n)[0], d/light, places=13)
            grid = new.reshape(-1, 3)

    def test_two_corners(self):
        rng = np.random.default_rng(1647)
        vertices = np.array(np.meshgrid(*([[-1., 1.]]*3))).reshape(3, -1).T/sqrt(3.)
        for _ in range(500):
            n = int(rng.integers(1, 200))
            m = n+int(rng.integers(1, 160))
            sky = Sky(float(rng.uniform(-1., 1.)), float(rng.random()))
            early = vertices*sky.radius(n)
            light = quad(sky.integrand, n, m)[0]
            for task, later in zip(TASKS, [0, early, vertices*sky.radius(m)]):
                d = np.linalg.norm(early[:, None, :]-later, axis=2).max()
                self.assertEqual(sky.reached(n, m, task), light >= d)
                want = (light-d)/sky.B(n)
                y = log1p((m-n)/(n+16))
                self.assertAlmostEqual(sky.slack(n, y, task), want, places=10)

    def test_controls(self):
        self.assertEqual(Sky(1., 0.).first(128, "old_addresses")[1], 416)
        self.assertEqual(Sky(1., 0.).first(4, "descendants"), (inf, None))
        self.assertEqual(Sky(1., 1.).first(4, "descendants")[1], 6165)
        self.assertEqual(Sky(-.5).first(64, "old_addresses")[1], 4607984)
        self.assertEqual(Sky(1.).first(1024, "descendants"), (2080., None))
        self.assertTrue(isfinite(Sky(-1., 0.).first(1024, "descendants")[0]))
        for args in [(1.5,), (.5, 1., 2.)]:
            with self.assertRaises(ValueError):
                Sky(*args)

    def test_photos(self):
        for row in table("photos"):
            n = int(row["n"])
            k, b = float(row["k"]), float(row["beta"])
            sky = Sky(k, b)
            v, margin = sky.motion(n)
            self.assertGreater(min(v, margin), 0)
            self.assertAlmostEqual(v+margin, 1.)
            self.assertLess(abs(margin/float(row["speed_margin"])-1), 1e-11)
            self.assertTrue(0 < sky.epsilon(n) < 2)
            self.assertTrue(-1 < float(row["w"]) < 1/3)
            if n <= 128:
                t = quad(lambda s: 2.**s/(s+16)*(1+b/(s+16))+2*2.**(s/2), 0, n)[0]
                self.assertAlmostEqual(sky.log_age(n), log(t), places=11)

    def test_fraction(self):
        for row in table("fraction"):
            a, b, n = float(row["alpha"]), float(row["beta"]), int(row["n"])
            F = (n+16)**(1-a)/(a-1)+b*(n+16)**(-a)/a+4/L*2.**(-n/2)
            self.assertAlmostEqual(float(row["F"]), F, places=11)
            low, high = float(row["lower"]), float(row["upper"])
            self.assertLessEqual(low, high)
            centre = 4*pi/3*(F/EDGE)**3
            self.assertLessEqual(low, centre*(1+1e-11))
            self.assertGreaterEqual(high, centre*(1-1e-11))
            self.assertLessEqual(high, float(row["schedule_bound"]))

    def test_full_tables_against_gamma(self):
        used = set()
        for name in ("answers", "relays"):
            prev = {}
            for row in table(name):
                k, beta = float(row["k"]), float(row["beta"])
                n = int(row.get("n") or row["start"])
                task = row.get("task", "descendants")
                y = float(row["ln_z_ratio"])
                m = int(row.get("m") or row.get("first_end") or 0)
                if name == "relays":
                    self.assertEqual(n, prev.get((k, beta), 1))
                    prev[(k, beta)] = m
                else:
                    used.add((k, beta, n, task))
                with self.subTest(k=k, beta=beta, n=n, task=task):
                    solved, integer = Sky(k, beta).first(n, task)
                    self.assertEqual(integer, m or None)
                    self.assertEqual(int(row["possible"]), int(isfinite(y)))
                    if not isfinite(y):
                        self.assertEqual(solved, inf)
                        self.assertTrue((task == "descendants" and k == 1 and not beta)
                                        or (task == "old_addresses" and k < -.5))
                        # (299) or (301), with negative limiting margin
                        limit = tail(hi.mpf(k), hi.mpf(n))
                        h = 1 if k == 1 else 2
                        limit += ((n+hi.mpf(16))/16)**k*(
                            -1/hi.mpf(k)+(hi.mpf(beta)/(1-k)/(n+16) if k < 0 else 0)
                            -h*(1-hi.power(2, -n)))
                        self.assertLess(limit, 0)
                        continue
                    self.assertAlmostEqual(solved/y, 1., places=10)
                    if m:
                        self.assertGreater(clearance(k, beta, n, hi.mpf(m), task), 0)
                        self.assertLess(clearance(k, beta, n, hi.mpf(m-1), task), 0)
                    else:
                        for sign in (-1, 1):
                            date = (n+16)*hi.exp(y+sign*max(1, y)*1e-10)-16
                            self.assertGreater(sign*clearance(k, beta, n, date, task), 0)
        self.assertEqual(len(used), 2*len(RATES)*len(DATES)*3)
