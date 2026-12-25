from itertools import combinations, permutations, product
from math import comb
from unittest import TestCase

import numpy as np

from phase2.models import bowls
from phase2.models.company import Port


class Meetings(TestCase):
    def verify(self, n, m):
        """Implement T82 on positive paths. Audit physical slot imbalances
        after both morning and evening dates have moved.
        """
        x, f, g = bowls.harbor(n, m)
        lookup = {tuple(day): k for k, day in enumerate(x.tolist())}
        k = comb(m-n-1, n-2)
        calendar = np.tile(np.arange(len(x)), (n, 1))
        dates = np.flatnonzero(np.all(x > 0, axis=1))[:n*k].reshape(n, k)
        routes, heads = [], []
        for i in range(n):
            j = (i+1) % n
            other = [h for h in range(n) if h != i]
            starts = np.flatnonzero((x[:, i] == 0) & (x[:, j] >= n+1) &
                                    (x[:, other].min(axis=1) > 0))
            self.assertEqual(len(starts), k)
            heads.append(dict(zip(other, range(1, n))))
            chosen, paths = {}, []
            for number, start in enumerate(starts):
                y = list(x[start])
                line = [start]
                while y[j]:
                    y[j] -= 1
                    y[i] += 1
                    line.append(lookup[tuple(y)])
                for a, entry in heads[i].items():
                    chosen[line[entry]] = dates[a, number]
                chosen[line[-2]] = dates[i, number]
                paths.append(line)
            src, dst = set(chosen), set(chosen.values())
            self.assertEqual((len(src), len(dst)), (n*k, n*k))
            for old, new in zip(sorted(dst-src), sorted(src-dst)):
                chosen[old] = new
            for old, new in chosen.items():
                calendar[i, old] = new
            routes.append(paths)
        early, late = (bowls.relabel(a, calendar) for a in (f, g))
        for a, z in ((early, f), (late, g)):
            np.testing.assert_array_equal(bowls.rows(a), bowls.rows(z))

        worst = np.full(n, len(x))
        # The balance at every ship depends only on its predecessor.
        for i, predecessor in permutations(range(n), 2):
            head = heads[i][predecessor]
            selected = [[], []]
            for line in routes[i]:
                seq = calendar[i, line[head:-1]]
                np.testing.assert_array_equal(early[i, seq[1:]], seq[:-1])
                np.testing.assert_array_equal(late[i, seq[:-1]], seq[1:])
                selected[0].extend(seq[1:])
                selected[1].extend(seq[:-1])
            for layer, graph in enumerate((early[i], late[i])):
                keep = np.r_[selected[layer], np.flatnonzero(graph == np.arange(len(x)))]
                self.assertEqual(len(np.unique(keep)), len(keep))
                worst[i] = min(worst[i], len(keep))
                net = (np.bincount(keep, minlength=len(x))
                       - np.bincount(graph[keep], minlength=len(x)))
                expected = np.zeros_like(net)
                expected[dates[i]] = 1
                expected[dates[predecessor]] = -1
                np.testing.assert_array_equal(net, expected*(-1)**layer)
        return k, min(worst)

    def test_common_design(self):
        self.assertEqual(self.verify(3, 98), (94, 4564))
        self.verify(4, 12)
        self.verify(5, 11)


class Company(TestCase):
    def test_interior(self):
        for j in (2, 3):
            p = Port(5, u=(1, j))
            for m in (1, 2, 3):
                teachers, students = p.contacts(range(4), m)
                self.assertEqual(len(set(zip(teachers, students))), 8*p.size)
                self.assertTrue(np.all(np.bincount(students) == 2))
                diff = (students % p.size)-(teachers % p.size)
                self.assertEqual(set(diff), {0, 1, 1+p.d, 1-p.d})

    def test_static(self):
        p = Port(7)
        for k in range(1, 5):
            for group in combinations(range(4), k):
                for t in (0, 3, p.b+1, p.size):
                    self.assertEqual(p.flow([0]*t, ships=group),
                                     k*max(1 if k == 1 else 1+p.d, p.size-t))

    def test_interrupted(self):
        for j in (2, 3):
            p = Port(7, u=(1, j))
            for prefix in product((1, 2, 3), repeat=4):
                w = prefix*6
                self.assertEqual(p.flow(w), list(p.track(w))[-1])
                gifts = (2, 0, 1)*8
                self.assertEqual(p.flow(w, gifts), p.aid(w, gifts))

    def test_either_calendar(self):
        for d in (5, 7, 995):
            w = [1, 2]*(d+2)
            lo = list(Port(d).track(w))
            hi = list(Port(d, u=(1, 3)).track(w))
            self.assertEqual(lo[-2:], [4, 4])
            self.assertEqual(lo[-3], 8)
            self.assertEqual(hi[-1], 4*(1+d))

    def test_mean(self):
        for u in ((1, 2), (1, 3)):
            p = Port(5, u=u)
            # (478), exact enumeration at t=b+d+2. Signs fair.
            total = sum(list(p.track(w))[-1] for w in product((1, 2), repeat=11))
            self.assertEqual(total, (4+4*(5-.25*2)*.75)*2**11)

    def test_caps(self):
        p = Port(995)
        lo, hi, limit = p.drops(2, .5, 5)
        self.assertLess(.6358, lo)
        self.assertLess(lo, hi)
        self.assertLess(hi, .6654)
        self.assertAlmostEqual(limit, .63908650443)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            Port(5, 5)
        with self.assertRaises(ValueError):
            Port(6, u=(2, 2))
        with self.assertRaises(ValueError):
            Port(6).flow([1], ships=(0, 1))
        with self.assertRaises(ValueError):
            Port(7).flow([2], gifts=(-1,))
        with self.assertRaises(ValueError):
            list(Port(7).track([0]))

    def test_same_two_addresses(self):
        p = Port(5)
        for w in product((1, 2), repeat=6):
            word = w*3
            cold = list(p.guide(word, False))
            alert = list(p.guide(word))
            for t, value in enumerate(alert):
                self.assertEqual(value, p.aid(word[:t], [2]*t))
                self.assertGreaterEqual(value, cold[t])
            self.assertEqual(alert[-1], p.flow(word[:-2], [2]*16))
        self.assertEqual(Port(995).windows(), (3494.5, 3743.25, 3991.5))

    def test_one_miss(self):
        p = Port(5)
        word = [1, 2]+[1]*20
        cold = list(p.guide(word, False))
        alert = list(p.guide(word))
        self.assertEqual([i for i, (x, y) in enumerate(zip(cold, alert))
                          if x != y], list(range(6, 10)))
        self.assertEqual(sum(alert)-sum(cold), 2*(p.d-1))
