from itertools import combinations, product
from math import comb
from unittest import TestCase

import numpy as np

from phase2.models import bowls as b, schools
from phase2.models.shadows import q_table


class Bowls(TestCase):
    def test_origin_and_transfers(self):
        for n in range(3, 6):
            for m in (1, 2, 5, 12):
                x, a, z = b.harbor(n, m)
                self.assertEqual(len(x), comb(n+m-1, n-1))
                d = (x.T == 0).astype(int)
                w = d-np.roll(d, -1, axis=0)
                np.testing.assert_array_equal(b.rows(a), 1+w)
                np.testing.assert_array_equal(b.rows(z), 1-w)
                np.testing.assert_array_equal(w.sum(axis=0), 0)
                borrowed = 2*comb(m+n-3, n-2)
                np.testing.assert_array_equal(abs(w).sum(axis=1), borrowed)
                # Undo only the actual morning/evening trades.
                size = len(x)
                original = np.column_stack([a+size*(w > 0), z+size*(w >= 0)])
                for row in original:
                    np.testing.assert_array_equal(np.sort(row), np.arange(2*size))

    def test_all_coalitions(self):
        for n, m in ((3, 6), (4, 3), (5, 2)):
            x, a, z = b.harbor(n, m)
            for size in range(1, n+1):
                after = comb(n+m-2, n-2) if size < n else len(x)
                for group in combinations(range(n), size):
                    for f in (a, z):
                        sub = f[list(group)]
                        expected = size*after
                        self.assertEqual(b.sustainable(sub).sum(), expected)
                        self.assertEqual(b.by_year(sub, (n-1)*m), expected)
                        if size == n-1:
                            self.assertGreater(b.by_year(sub, (n-1)*m-1), expected)

    def test_two_retained(self):
        for m in range(1, 8):
            x, a, z = b.harbor(3, m)
            old = 2*(m+1)
            for year in range(2*m+3):
                best = old+sum(max(2*k-year, 0) for k in range(1, m+1))
                self.assertEqual(b.by_year(a[:2], year), best)
                self.assertEqual(b.by_year(z[1:], year), best)

    def test_flow_is_not_prefix_greedy(self):
        for vals in product(range(2), repeat=4):
            f = np.asarray(vals).reshape(2, 2)
            graph = tuple(int(sum(1 << j for j, v in enumerate(vals) if v == i % 2))
                          for i in range(4))
            result = schools.possible((graph,)*4, (0,)*4, 15)
            for t, count in enumerate(result):
                self.assertEqual(b.by_year(f, t), count)
            self.assertEqual(b.sustainable(f).sum(), result[-1])
        schools.clear()

    def test_lexicographic_traffic(self):
        # Exhaust every sustainable subset, count all nonlocal deliveries
        # by how many of the outputs cannot be used on site.
        for vals in product(range(2), repeat=6):
            f = np.asarray(vals).reshape(3, 2)
            best = (0, 0)
            for bits in product([0, 1], repeat=6):
                live = np.asarray(bits).reshape(3, 2)
                want = np.array([np.bincount(row[mask == 1], minlength=2)
                                 for row, mask in zip(f, live, strict=True)])
                if np.array_equal(live.sum(axis=0), want.sum(axis=0)):
                    best = max(best, (sum(bits), -np.maximum(0, live-want).sum()))
            keep, given, taken = b.traffic(f)
            self.assertEqual((keep.sum(), -given.sum()), best)
            np.testing.assert_array_equal(given.sum(axis=0), taken.sum(axis=0))

    def test_streets(self):
        for n, m in ((3, 38), (4, 28)):
            x, a, z = b.harbor(n, m)
            perm, step, k, marked = b.squares(x, m)
            cube = marked[:k**n]
            early = b.relabel(a, perm)
            late = b.relabel(z, perm)
            for i in range(n):
                np.testing.assert_array_equal(q_table(a[i]), q_table(early[i]))
                # Verify the intended directed runs after exactly L actual
                # steps, with a separate check of the non-wrapping lines.
                actual, back = cube, cube
                for _ in range(step):
                    actual = early[i, actual]
                    back = late[i, back]
                expected, rev = [], []
                for u in range(len(cube)):
                    p = np.array(np.unravel_index(u, [k]*n))
                    step_i = (-1)**int((sum(p)-p[i]) % 2)
                    for d, dest in ((1, expected), (-1, rev)):
                        y = p.copy()
                        y[i] = (p[i]+d*step_i) % k
                        dest.append(cube[np.ravel_multi_index(y, [k]*n)])
                bound = k**(n-1)+comb(m+n-2, n-2)
                self.assertLessEqual(np.sum(actual != expected), bound)
                self.assertLessEqual(np.sum(back != rev), bound)
                self.assertGreater(np.sum(actual == expected), 0)
            np.testing.assert_array_equal(b.rows(early), b.rows(a))
            np.testing.assert_array_equal(b.rows(late), b.rows(z))

    def test_reverse_loans_and_foreigners(self):
        n, m = 4, 8
        rng = np.random.default_rng(447)
        x, a, z = b.harbor(n, m)
        for perm in (b.shuffle(rng, x, [0, 0, 1, 2], .6), b.shuffle(rng, x, [-1, 2, 1, 2], .9)):
            for group in ([0, 1], [0, 3], [1, 2, 3]):
                one, two = [b.traffic(b.relabel(f, perm)[group]) for f in (a, z)]
                self.assertEqual(one[0].sum(), two[0].sum())
                self.assertEqual(one[1].sum(), two[1].sum())
                if np.array_equal(perm[group[0]], perm[group[1]]) and len(group) == 2:
                    self.assertEqual(one[0].sum(), 2*comb(n+m-2, n-2))
                    self.assertEqual(one[1].sum(), 0)

    def test_prices_for_both_days(self):
        from phase2.experiments.verify_port import verify
        audit = {}
        verify(audit=audit)
        for mode, bound, wrong in (("open", 84177870, 124932678), ("cap", 5329, 42818)):
            row = audit[mode]
            self.assertEqual((row["am"], row["pm"]), (bound, bound))
            self.assertEqual(row["pm_sign_only"], wrong)
            self.assertEqual(row["sent_pm"], row["sent_am"][::-1])

    def test_published_roster_and_tampering(self):
        from csv import DictReader
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from phase2.experiments.verify_port import FILE, verify
        self.assertEqual(verify(), {"open": (17004, 864, 168355740),
                                    "cap": (15362, 392, 10658)})
        x, _, _ = b.harbor(3, 98)
        perm = b.shuffle(np.random.default_rng(997), x, [0, 0, 1], .1)
        with FILE.open() as fp:
            for j, row in enumerate(DictReader(fp)):
                self.assertEqual([int(row["perm0"]), int(row["perm2"])],
                                 perm[[0, 2], j].tolist())
        with TemporaryDirectory() as td:
            path = Path(td)/"copy.csv"
            for pos in (1, 3, 5, 7, 10):
                lines = FILE.read_text().splitlines()
                fields = lines[1].split(",")
                fields[pos] = str(int(fields[pos])+2000000)
                lines[1] = ",".join(fields)
                path.write_text("\n".join(lines))
                with self.assertRaises(ValueError):
                    verify(path)
