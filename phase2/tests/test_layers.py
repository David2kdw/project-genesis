"""Tests of the actual observations, the reduction to Rule 60, and the stopping proof."""
import unittest
from itertools import product
from math import inf
from random import Random

from phase2.models.layers import (MODES, Atmosphere, by_waits, ending,
                                  learned_on, observer, rule60)
from phase2.models.front import Pair


def literal(sky, wind, true, dates, mode, m):
    # Generate two analog arrival times. Do not tell the observer when
    # either clock was corrected unless the model supplies a marker.
    a, b = dates
    pair = Pair()
    for day, weather in enumerate(wind):
        times = pair.times(day, 2*weather-1, a, b)
        reversal = int(times[1] < times[0])
        bits = [weather ^ (sky[day] >> k & 1) for k in range(m-1)]
        bits.insert(true, weather)
        marker = "A" if a <= day < b else "B" if b <= day < a else None
        if mode == "mixed" and marker:
            marker = "mixed"
        if mode == "silent":
            marker = None
        yield day, bits, reversal, marker


def confirm(w, n, lag, initial):
    t = tuple(initial)
    done = 0
    for waits, row in ending(initial, n, lag):
        assert len(row) == w
        assert n <= min(waits) <= max(waits) <= n*(2*w+1)
        assert all(x % n == 0 for x in waits)
        assert by_waits(t, waits, lag) == row
        t = row
        done += 1
    return done <= w+2 and min(t) == inf


class TestTiming(unittest.TestCase):
    def test_exact_small_skies(self):
        # All weather and decoy lists for four days, both mixed orientations
        # and arbitrary boundaries. Two locations, either one may be true.
        for seq in product(range(4), repeat=4):
            sky = [item % 2 for item in seq]+[0]*2
            wind = [item//2 for item in seq]+[0]*2
            for a, b in product(range(5), repeat=2):
                for mode in MODES:
                    day = learned_on(a, b, mode, 1, sky.__getitem__, wind.__getitem__)
                    j = (sum(seq)+a+b) % 2
                    actual = observer(literal(sky, wind, j, (a, b), mode, 2), 2, mode)
                    expected = None if day == inf else (day, j, int(a < b))
                    self.assertEqual(actual, expected)

    def test_many_locations(self):
        rng = Random(6025)
        for _ in range(1200):
            m = rng.randrange(2, 33)
            j = rng.randrange(m)
            a, b = rng.randrange(50), rng.randrange(50)
            sky = [rng.getrandbits(m-1) for _ in range(64)]
            wind = [rng.getrandbits(1) for _ in range(64)]
            for mode in MODES:
                day = learned_on(a, b, mode, (1 << (m-1))-1,
                                 sky.__getitem__, wind.__getitem__)
                obs = observer(literal(sky, wind, j, (a, b), mode, m), m, mode)
                self.assertEqual(obs, None if day == inf else (day, j, int(a < b)))

    def test_waits_and_censoring(self):
        # Independent calculation using earliest opposite observations in
        # an unbounded sample (forced complete by two final days).
        rng = Random(1456)
        for _ in range(200):
            sky = [rng.getrandbits(5) for _ in range(40)]+[0, 31]
            for mode in ["which", "mixed"]:
                a, b = rng.randrange(30), rng.randrange(30)
                start = min(a, b)
                day = learned_on(a, b, mode, 31, sky.__getitem__, None)
                waits = max(next(t+1 for t, mask in enumerate(sky[start:])
                                 if ((mask ^ (0 if mode == "which" else sky[start])) >> j) & 1)
                            for j in range(5))
                self.assertEqual(day+3, by_waits([a, b], [waits]*2, 3)[1])

    def test_rule(self):
        for w in range(2, 20):
            for mode in ["which", "mixed"]:
                for seed in range(5):
                    b = [1]+[0]*(w-1)
                    for t, (row, short) in enumerate(
                            Atmosphere(seed, 16, 0., mode, 2).history([0]+[inf]*(w-1), 40), 1):
                        b = rule60(b)
                        self.assertEqual(b, tuple(int(y < inf) for y in row))
                        self.assertEqual(short, 0)
                        self.assertLessEqual(len(set(row)-{inf}), 1)
                    if w & (w-1) == 0:
                        self.assertEqual(t, w)
                        self.assertEqual(sum(b), 0)
                    else:
                        self.assertTrue(sum(b))
                        self.assertEqual(t, 40)

    def test_forced(self):
        for w in range(2, 6):
            for t in product((0, 1, 2, 3, 300, inf), repeat=w):
                for n in (1, 2, 3):
                    self.assertTrue(confirm(w, n, 2, t))
        rng = Random(17)
        for w in (6, 8, 11, 14, 31, 63, 96):
            for _ in range(20):
                t = tuple(rng.choice([inf, 1, 1, 2, 3, 255, rng.randrange(2**60)]) for _ in range(w))
                self.assertTrue(confirm(w, rng.randrange(1, 9), rng.randrange(1, 50), t))

    def test_edges(self):
        for mode in MODES:
            for p in (0., .1, 1.):
                for w in (3, 4, 9, 16):
                    for t, (row, _) in enumerate(
                            Atmosphere(w, 16, p, mode, 2).history([0]+[inf]*(w-1), w-1), 1):
                        self.assertLess(row[0], inf)
                        self.assertLess(row[t], inf)
                    self.assertEqual(t, w-1)
        with self.assertRaises(ValueError):
            Atmosphere(0, 2, .05, "silent", 0)


if __name__ == "__main__":
    unittest.main()
