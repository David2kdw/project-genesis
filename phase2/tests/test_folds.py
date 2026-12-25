"""Direct checks, including a four-position wheel that gets every new case wrong."""
import math
import unittest
from collections import Counter
from itertools import product

from phase2.experiments import folds as f


def direct(n):
    old = Counter()
    new = Counter()
    for step in product(product(range(n), repeat=2), repeat=n):
        for answer in product((0, 1), repeat=n):
            def bit(word):
                state = 0
                for x in word:
                    state = step[state][x]
                return answer[state] != (sum(word) % 2)
            code = sum(2**i*bit(w) for i, w in enumerate(f.OLD))
            old[code] += 1
            misses = sum(map(bit, f.NEW))
            if code == 0:
                new[misses] += 1
            elif misses == 0:
                raise AssertionError('At most three states: perfect on five but not on three')
    return old, new


class Reader(unittest.TestCase):
    def test_direct(self):
        for n in (1, 2, 3):
            self.assertEqual(f.counts(n), direct(n))

    def test_two_days(self):
        errors, _ = f.counts(2)
        days = (f.OLD.index((0, 0, 1)), f.OLD.index((1, 0, 1)))
        self.assertEqual([e for e in errors if all((e>>i)&1 == 0 for i in days)], [0])
        self.assertEqual(f.teaching(2)[2], 2)
        self.assertEqual(f.teaching(3), Counter({8: 1}))
        self.assertFalse(f.teaching(4))

    def test_days(self):
        for n in (2, 3):
            old, _ = f.counts(n)
            records = list(f.exposure(f.teaching(n)))
            for t in range(5):
                count = sum(all(e == 0 or any(e & (1<<w) for w in history)
                                for e in old)
                            for history in product(range(8), repeat=t))
                self.assertEqual(count, records[t]["forcing"])
        for t, row in enumerate(f.exposure(f.teaching(3))):
            self.assertEqual(row["forcing"],
                             sum((-1)**k*math.comb(8, k)*(8-k)**t for k in range(9)))

    def test_wheel(self):
        # Plus moves clockwise, minus counterclockwise.
        wheel = (1, 3, 2, 0, 3, 1, 0, 2)
        for size in range(1, 14, 2):
            for w in product((0, 1), repeat=size):
                guess = int(f.last(wheel, w) == 1)
                self.assertEqual(guess ^ (sum(w) % 2), int(size % 4 == 1))
        old, new = f.counts(4)
        self.assertEqual(len(old), 256)
        self.assertEqual(new[32], 36)
        self.assertEqual(new[0], 11040)


if __name__ == "__main__":
    unittest.main()
