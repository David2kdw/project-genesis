import csv
from itertools import permutations, product
import unittest

from phase2.models import schools as s
from phase2.experiments.schools import OUT, uniform, changing


class Schools(unittest.TestCase):
    def test_brutal(self):
        # Assign a different living donor to each non-sponsored target.
        n = 3
        for row in s.layers(n):
            for mask in (0, 1, 3, 7):
                donors = [i for i in range(n) if mask >> i & 1]
                for b in range(n+1):
                    supply = donors+[n]*b
                    legal = row+((1 << n)-1,)
                    feasible = set()
                    for g in range(1 << n):
                        requested = [j for j in range(n) if g >> j & 1]
                        if any(all(legal[i] >> j & 1 for i, j in zip(p, requested))
                               for p in permutations(supply, len(requested))):
                            feasible.add(g)
                    self.assertEqual(feasible, s.reachable(row, mask, b))
        s.clear()

    def test_all_three(self):
        with (OUT/"fixed.csv").open() as f:
            table = list(csv.DictReader(f))
        rows = [r for n in (2, 3) for r in uniform(n)]
        for r, saved in zip(rows, table, strict=True):
            self.assertEqual({k: str(v) for k, v in r.items()}, saved)
        self.assertEqual(sum(r["change"] for r in rows), 6)

    def test_history_must_switch(self):
        closed = (4, 2, 0)
        change = (2, 6, 0)
        for g in (closed, change):
            self.assertEqual(s.stationary(g), (1, 3, 3, 3))
            self.assertEqual(s.possible((g,)*3, (0,)*3, 7), (3, 2, 1, 1))
        self.assertFalse(any(s.possible((g,)*3, (0,)*3, 7) == (3, 2, 1, 1)
                             for g in s.frozen(change)))

    def test_history_as_symbols(self):
        # A broadcasts to B, B to B,C. With copying and mixing the whole
        # memory curve can be achieved by one permanent update.
        words = set(product(range(2), repeat=3))
        for count in [8, 4, 2, 2]:
            self.assertEqual(len(words), count)
            words = {(0, int(a != b), b) for a, b, c in words}

    def test_all_two_changing(self):
        with (OUT/"varying.csv").open() as f:
            expected = next(csv.DictReader(f))
        self.assertEqual({k: str(v) for k, v in changing().items()}, expected)
        self.assertEqual(int(expected["cases"]), 16**3 * 3**3)

    def test_unseen_future(self):
        first = (3, 0)
        follow = ((1, 0), (0, 1))
        now = s.reachable(first, 1)
        answers = [{i for i in now if 1 in s.reachable(last, i)} for last in follow]
        self.assertEqual(answers, [{1}, {2}])
        self.assertFalse(set.intersection(*answers))

    def test_failures(self):
        with self.assertRaises(ValueError):
            s.reachable((-1, 0), 1)
        with self.assertRaises(ValueError):
            s.history(((0,),), (), 1)
