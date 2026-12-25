from fractions import Fraction as Q
from itertools import product
from math import comb
from unittest import TestCase

import numpy as np

from phase2.experiments.wake import location, reach, wave_bits
from phase2.models.beacons import WAIT, OPEN, BRIGHT, Coast
from phase2.models.wake import empirical, actual_rates, counted_crossing, crossing


class WakeTests(TestCase):
    def test_mixture(self):
        for n, r, q in product((0, 1, 2, 7, 21), (Q(1, 20), Q(2, 3)), (Q(2, 5), Q(3, 7))):
            exact = sum(comb(n, k)*r**k*(1-r)**(n-k)
                        * comb(k, j)*q**j*(1-q)**(k-j)
                        for k in range(n+1) for j in range(k+1) if 7*j > 3*k)
            self.assertEqual(Q(*counted_crossing(n, r, q)), exact)
            self.assertAlmostEqual(crossing(n, r, q), float(exact))
        with self.assertRaises(ValueError):
            counted_crossing(3, Q(), Q(1, 3))

    def test_why_the_intervals_grow(self):
        c = location(0, 0)
        self.assertEqual(c.evidence(Q(181, 200))[0], Q(181, 371))
        rows = list(reach())
        self.assertEqual((rows[0]["full"], min(x["full"] for x in rows),
                          max(x["full"] for x in rows)), (51, 39, 52))
        rng = np.random.default_rng(245)
        for raw in rng.integers(2, size=(32, 64)):
            start = tuple(OPEN if x else (BRIGHT if i else WAIT) for i, x in enumerate(raw))
            target = c.update(start)
            self.assertTrue(all(x in (BRIGHT, OPEN) for x in target[1:]))

            def encode(p):
                return sum((x == OPEN) << i for i, x in enumerate(p))

            self.assertEqual(wave_bits(encode(start)), encode(target))

    def test_translation(self):
        for h in (Q(), Q(1, 100)):
            c = Coast(7, Q(9, 10), Q(2, 25), Q(1, 20), h)
            for p in product((WAIT, OPEN), repeat=7):
                self.assertEqual(c.update(p), p[-1:]+p[:-1])

    def test_no_spontaneous_change_when_full(self):
        for f, size in product((0, 4, 8), (1, 20)):
            c = location(f, 0)
            p = np.full((64, 8), OPEN, dtype=np.int8)
            nxt = empirical(c, p, size, np.random.default_rng(size+f))
            np.testing.assert_array_equal(p, nxt)
        with self.assertRaises(ValueError):
            empirical(c, p, 0, np.random.default_rng(1))

    def test_complete_records(self):
        """Replay count draws from individual one-shot histories without grouping."""
        rng = np.random.default_rng(500)
        c = Coast(7, Q(2, 3), Q(1, 4), Q(1, 5), Q(1, 10))
        for m in (1, 7, 128):
            n, runs = c.n, 48
            p = rng.integers(4, size=(n, runs), dtype=np.int8)
            p[0] = (p[0] > 1)*OPEN
            copy = p.copy()
            expected = p.copy()
            s, a = float(c.short), float(1-c.absent)
            hit, false = float(c.hit), float(c.false)
            light = rng.random((n, runs, m))
            kinds = rng.random((n, runs, m))
            first_prob = np.where(p[0] == OPEN, a, s)
            first = kinds[0] < first_prob[:, None]
            draws = [(m, first_prob, first.sum(axis=1))]

            def group(mask):
                return np.stack([(mask & ~first).sum(axis=1), (mask & first).sum(axis=1)])

            prev = first
            for i in range(1, n):
                lit = light[i] < np.where(prev, hit, false)
                willing = (np.right_shift(p[i, :, None], lit.astype(int)) & 1) == 1
                act = kinds[i] < np.where(willing, a, s)
                draws.extend([(group(prev), hit, group(prev & lit)),
                              (group(~prev), false, group(~prev & lit)),
                              (group(willing), a, group(willing & act)),
                              (group(~willing), s, group(~willing & act))])
                # Count incremental returns directly on matched cases.
                for j in range(runs):
                    for bit in (1, 2):
                        past = prev[j, lit[j] == (bit == 2)]
                        if past.size:
                            gain = sum(4 if b else -3 for b in past)
                            expected[i, j] = (expected[i, j] & (3-bit)) | (bit if gain > 0 else 0)
                prev = act
            for j in range(runs):
                past = prev[j, first[j]]
                if past.size:
                    expected[0, j] = OPEN if sum(4 if b else -3 for b in past) > 0 else WAIT

            class Replay:
                def binomial(self, size, rate):
                    need, chance, result = draws.pop(0)
                    np.testing.assert_array_equal(need, size)
                    np.testing.assert_array_equal(chance, rate)
                    return result

            np.testing.assert_array_equal(empirical(c, p, m, Replay()), expected)
            self.assertFalse(draws)
            np.testing.assert_array_equal(p, copy)
            rates = actual_rates(c, p)
            for j in range(runs):
                ref = c.rates([int(x) for x in p[:, j]])
                np.testing.assert_allclose(rates[:, j], list(map(float, ref)), rtol=1e-14)
