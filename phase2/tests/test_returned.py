"""Check returned letters against direct permutations and independent bounds."""
import unittest
from fractions import Fraction as Q
from itertools import combinations, pairwise, permutations
from math import comb, perm

from phase2.models.returned import avoid, designs, runs


class Returned(unittest.TestCase):
    def test_direct(self):
        for v, size in [(1, 5), (2, 3), (3, 2), (4, 2), (7, 1)]:
            n = v*size
            for length, count in enumerate(runs(v, size, n)):
                actual = sum(all(a//size != b//size for a, b in pairwise(seq))
                             for seq in permutations(range(n), length))
                self.assertEqual(count, actual, (v, size, length))

    def test_whole_segments(self):
        for length, design, selected, miss in designs(3, 5):
            if design == "mesh":
                continue
            def compared(i, j):
                return i//6 == j//6 if design == "village" else min(i, j) < 3
            failures = unanchored = 0
            for seq in permutations(range(12), length):
                failures += not any(compared(i, j) for i, j in pairwise(seq))
                unanchored += not any(compared(i, j) for i, j in combinations(seq, 2))
            self.assertEqual(selected, Q(failures, perm(12, length)))
            self.assertEqual(miss, Q(unanchored, perm(12, length)))

    def test_without_replacement(self):
        for n in range(10):
            for m in range(n+1):
                for j in range(n+1):
                    matches = sum(all(i >= j for i in subset)
                                  for subset in combinations(range(n), m))
                    self.assertEqual(avoid(n, m, j), Q(matches, comb(n, m)))

    def test_first_majority(self):
        # In a valid prefix of length i the last village has appeared at
        # least once and at most ceil(i/2) times. Bound the next-step chance.
        lower = upper = Q(1)
        first = {}
        for length, design, selected, miss in designs(511, 40):
            self.assertTrue(0 <= miss <= selected <= 1)
            if design == "village":
                i = length-1
                lower *= 1-Q(1022-1, 261632-i)
                upper *= 1-Q(1022-(i+1)//2, 261632-i)
                self.assertTrue(lower <= selected <= upper)
            if selected > 2*miss:
                first.setdefault(design, length)
        self.assertEqual(first, {"village": 21, "mesh": 21})

    def test_invalid(self):
        for values in [(0, 3, 2), (3, 0, 2), (2, 2, 5), (2, 2, -1)]:
            with self.assertRaises(ValueError):
                runs(*values)
        with self.assertRaises(ValueError):
            avoid(5, 6, 4)
        with self.assertRaises(ValueError):
            list(designs(4, 5))
