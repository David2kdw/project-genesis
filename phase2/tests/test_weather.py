from csv import DictReader
from fractions import Fraction as F
from itertools import product
import unittest

from phase2.models import weather as w
from phase2.models.schools import reachable
from phase2.experiments.weather import OUT, census, news, squares, local


class Weather(unittest.TestCase):
    def test_bellman_independent(self):
        # Repeated maximization with a finite terminal reward, not policy
        # iteration. For the long-run average, minima and maxima of differences
        # between adjacent horizons give rigorous bounds.
        g = F(1, 2)
        for graph in ((0, 0, 7), (0, 1, 7), (1, 1, 2), (3, 5, 6)):
            for early in (0, 1):
                optimum = w.optimal(graph, g, forecast=early)
                horizon = [0]*8
                for _ in range(27):
                    prev, horizon = horizon, []
                    for state in range(8):
                        choices = reachable(graph, state)
                        if early:
                            score = sum(max(prev[x | r] for x in choices)
                                        for r in range(8))
                        else:
                            score = max(sum(prev[x | r] for r in range(8))
                                        for x in choices)
                        horizon.append(8*state.bit_count()+score)
                    horizon = [F(y, 8) for y in horizon]
                delta = [(x-y)/3 for x, y in zip(horizon, prev)]
                self.assertLessEqual(min(delta), optimum)
                self.assertGreaterEqual(max(delta), optimum)
                self.assertLess(max(delta)-min(delta), F(1, 10000))

    def test_tiny(self):
        with (OUT/"tiny.csv").open() as f:
            self.assertEqual(list(DictReader(f)),
                             [{k: str(x) for k, x in row.items()} for row in census()])
        self.assertEqual(w.optimal((0, 1, 7), F(1, 2), forecast=True), F(85, 96))
        self.assertEqual(w.optimal((0, 1, 7), F(1, 2)), F(3, 4))

    def test_square(self):
        # Exhaust all weather sequences of length L+1. Charge the first
        # layer and propagate assigned support, one wave at a time.
        for s, length in ((2, 3), (3, 3), (4, 2)):
            a = b = count = 0
            for rain in product(range(s), repeat=length+1):
                column = [[s*s]+[s]*length for _ in range(s)]
                row = [s]+[s]*length
                for storm in rain:
                    # One number per level = live entrants or live posts.
                    column = [[s*s]+[s]*length if i == storm
                              else [0, min(s, old[0]), *old[1:length]]
                              for i, old in enumerate(column)]
                    row = [s, min(s, row[0]), *row[1:length]]
                a += sum(map(sum, column))
                b += sum(row)*s
                count += s*s*(s+length)
            self.assertEqual(w.square(s, length), (F(a, count), F(b, count)))

    def test_block(self):
        for h in range(1, 7):
            # Exhaust all possible active subsets and all possible vacancies.
            for present in product((0, 1), repeat=h):
                for rain in range(h+2):
                    dest = [j+int(j >= rain) for j in range(h) if present[j]]
                    self.assertEqual(len(set(dest)), sum(present))
                    self.assertNotIn(rain, dest)
                    self.assertTrue(all(0 <= x <= h for x in dest))

    def test_counting_layers_a_different_way(self):
        for s in (2, 5, 20):
            g = F(1, s)
            widths = []
            for i, (n, early, late) in enumerate(w.ladder(s, 27)):
                if widths:
                    a, b = divmod(widths[-1], s-1)
                    self.assertEqual(n, s*a + (b+1 if b else 0))
                widths.append(n)
                self.assertEqual(early, sum(widths)*g)
                self.assertEqual(late, sum(k*g*(1-g)**j
                                           for j, k in enumerate(reversed(widths))))

    def test_small_rain_contrast(self):
        q = F(19, 20)
        low = (13+20*sum(1-q**(i+1) for i in range(1, 22)))/680
        high = F(13+sum(min(20, 13+i) for i in range(1, 22)), 680)
        self.assertGreater(high-low, F(3192, 10000))

    def test_examples(self):
        for row in squares():
            self.assertLess(row["gap"], .317845)
        rows = list(news())
        self.assertTrue(all(r["gap"] < r["upper"] for r in rows))
        point = next(r for r in rows if r["n"] == 823489)
        self.assertGreater(point["early"], .9925)
        self.assertLess(point["late"], .5121)
        for r in local():
            self.assertEqual(r["waves"], r["interleaved"])
