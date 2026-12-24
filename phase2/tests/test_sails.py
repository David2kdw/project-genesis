import unittest
from fractions import Fraction as Q
from itertools import product
from math import prod

from phase2.experiments import sails


def signs(n):
    return product((-1, 1), repeat=n)


def exhaustive(n, sizes, budget, m):
    """Use within-group references unless a full-size group has to gamble."""
    known = min(len(sizes), budget)
    gamble = max(0, m - (n - len(sizes) + known))
    good = total = 0
    for s in signs(len(sizes)):
        for w in signs(m):
            # Only measured groups get to use an entry of s when issuing pulls.
            result = []
            for j, size in enumerate(sizes):
                ref = int(j >= known + gamble)
                directions = [1] * ref
                for offset in range(size - ref):
                    i = len(result) + offset
                    want = w[i] if i < len(w) else 1
                    directions.append(want * (s[j] if j < known else 1))
                actual = [a * s[j] for a in directions]
                for x in actual[ref:]:
                    result.append(x * (actual[0] if ref else 1))
            total += 1
            good += tuple(result[:m]) == w
    return Q(good, total)


class SailTests(unittest.TestCase):
    def test_signs(self):
        for sizes in ([1, 1, 1], [1, 2, 3], [2, 2, 1], [4]):
            n = sum(sizes)
            for budget in range(len(sizes) + 2):
                for m in range(1, n + 1):
                    self.assertEqual(exhaustive(n, sizes, budget, m),
                                     sails.same_orientation(n, len(sizes), budget, m))
        self.assertEqual(sails.same_orientation(81, 81, 9, 10), Q(1, 2))
        self.assertEqual(sails.same_orientation(81, 1, 0, 80), 1)

    def test_against_actual_beams(self):
        for n in range(1, 13, 2):
            self.assertEqual(sails.mean_force(n),
                             Q(sum(abs(sum(s)) for s in signs(n)), 2**n))
        with self.assertRaises(ValueError):
            sails.mean_force(2)

    def test_direct_against_all_change_histories(self):
        p = Q(1, 5)
        for bits in (1, 2, 3):
            for n in (1, 4, 8):
                missed = Q()
                for i in range(n):
                    for flips in signs(i // bits):
                        if prod(flips) == -1:
                            missed += prod(p if s < 0 else 1-p for s in flips)
                self.assertEqual(missed/n, sails.recent_error(n, p, bits))
        for p, m in ((Q(0), 1024), (Q(1, 200), 47), (Q(1, 5), 2), (Q(1, 2), 1)):
            self.assertEqual(sails.largest_direct(1024, p, Q(1, 10)), m)

    def test_limits(self):
        p = Q(1, 200)
        self.assertEqual(sails.memory_bound(1024, p), Q(10000, 199))
        running = Q()
        for steps in range(31):
            self.assertEqual(running, sails.memory_bound(1024, p, steps))
            running = (1 - 2*p)**2 * running + 1
        self.assertEqual(sails.memory_bound(1, 0), 1)
        self.assertEqual(sails.memory_bound(9, Q(1, 2), bits=3), 3)

    def test_cancellation_by_time(self):
        # If the body changes between the two actions, the same hardware errs.
        for trial, real, goal in signs(3):
            displacement = abs(trial + real * goal)
            self.assertEqual((1 if displacement == 2 else -1) == goal, trial == real)


if __name__ == "__main__":
    unittest.main()
