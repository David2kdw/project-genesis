"""Finite checks using named appointments rather than asymptotics."""
from csv import DictReader
from fractions import Fraction
from itertools import combinations, product
from math import comb
import unittest

from mpmath import mp
import numpy as np

from phase2.experiments.farewell import OUT, billion, proof, census
from phase2.models.farewell import ballot, bounds, cuts, days, pair_moments, path


def proper(n):
    for k in range(1, n):
        yield from combinations(range(n), k)


def flexible(y, relaxed=()):
    """Look for a split counting early and late work as separate constraints."""
    n = y.shape[1]
    return {s for s in proper(n)
            if all(day[list(s)].sum() <= len(s) and (1-day[list(s)]).sum() <= len(s)
                   for j, day in enumerate(y) if j not in relaxed)}


class Farewell(unittest.TestCase):
    def test_enumeration(self):
        with (OUT/"census.csv").open() as fh:
            for row in DictReader(fh):
                r = {k: int(v) for k, v in row.items()}
                n, m, count = r["n"], r["m"], r["books"]
                self.assertEqual(count, comb(2*n, n)**m)
                e, e2 = pair_moments(n, m)
                self.assertEqual(e*count, r["w"])
                self.assertEqual(e2*count, r["w2"])
                _, t, x = bounds(n, m)
                self.assertEqual(x*count, r["splits"])
                self.assertLessEqual(r["together"], t*count)
                self.assertLessEqual(r["fixed_first"], r["fixed_pair"])
                self.assertLessEqual(r["fixed_pair"], r["one_trade"])
                self.assertLessEqual(r["one_trade"], r["any_day"])
                self.assertLessEqual(r["any_day"], r["together"])
                self.assertLessEqual((e*e/e2-x)*count, r["fixed_pair"])
                if n*m <= 10:
                    self.assertEqual(census(n, m, batch=949), r)

    def test_swap(self):
        rng = np.random.default_rng(171)
        for n in range(2, 7):
            d = days(n)
            sample = d[rng.integers(len(d), size=(28, 4))]
            yes = ballot(sample)
            for i, y in enumerate(sample):
                self.assertEqual(yes["splits"][i]*2, len(flexible(y)))
                hit = []
                for j in range(4):
                    x = y.copy()
                    if x[j, 0, 0] and not x[j, 1, 0]:
                        x[j, 0, 0], x[j, 1, 0] = 0, 1
                        hit.append(sum(0 in s and 1 not in s for s in flexible(x)))
                    else:
                        hit.append(0)
                self.assertEqual(yes["w"][i], sum(hit))
                self.assertEqual(yes["when"][i], sum(v > 0 for v in hit))
                self.assertEqual(yes["first"][i], bool(hit[0]))
                if not yes["splits"][i]:
                    self.assertEqual(yes["unlocked"][i],
                                     sum(bool(flexible(y, (j,))) for j in range(4)))

    def test_path(self):
        for n in range(2, 10):
            y = path(n)
            self.assertFalse(flexible(y))
            z = ballot(y[None, ...])
            self.assertEqual(z["w"][0], n-1)
            self.assertEqual(z["when"][0], n-1)
            self.assertEqual(z["d"][0], 1)
            for j in range(n-1):
                allowed = flexible(y, (j,))
                self.assertEqual(len(allowed), 2)
                self.assertIn((0, *range(2, j+2)), allowed)
                x = y.copy()
                x[j, 0, 0], x[j, 1, 0] = 0, 1
                self.assertEqual(allowed, flexible(x))

    def test_flip(self):
        for n in range(2, 7):
            one = days(n)
            for row in one[::9]:
                together = 0
                for pick in product((0, 1), repeat=n):
                    trial = row ^ np.array(pick)[:, None]
                    together += int(trial.sum() == n)
                self.assertEqual(together, 2+2*ballot(row[None, None])["splits"][0])

    def test_billion(self):
        t, u = billion(67684531), billion(67684532)
        self.assertLess(t["no_bound"]+u["mid_bound"], .0149)
        self.assertLess(t["tails_log10"], -1000)
        self.assertLess(u["distance_log10"], -1000)
        self.assertLess(t["far_mid_log10"], -310)
        with mp.workdps(74):
            # Direct log-gamma expression rather than Wallis.
            for row in t, u:
                n = row["n"]
                lg = mp.loggamma(2*n+1)-2*mp.loggamma(n+1)-n*mp.log(4)
                v = mp.exp(n*mp.log(2)+row["m"]*(lg+mp.log(2)))
                self.assertLess(row["lower_L"], v)
                self.assertLess(v, row["upper_L"])

    def test_claims(self):
        self.assertLess(bounds(100, 30)[1], Fraction(44, 1000))
        self.assertLess(bounds(100, 33)[2], Fraction(37, 1000))
        x = proof(132, 40)
        self.assertGreater(x["rescue_lower"], .2217)
        self.assertGreater(x["date_matters_lower"], .2041)
        self.assertLess(x["one_day_upper"], .0177)

    def test_malformed(self):
        with self.assertRaises(ValueError):
            ballot(np.ones((1, 1, 5, 2)))
        with self.assertRaises(ValueError):
            ballot(np.zeros((4, 4, 2)))
        with self.assertRaises(ValueError):
            cuts(1)
