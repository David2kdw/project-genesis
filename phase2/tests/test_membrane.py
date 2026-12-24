import unittest
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product

from phase2.experiments import membrane as m


def solve(n, fee):
    """Tiny omniscient team, adaptive order. Only answers can be observed."""
    states = tuple(product((-1, 1), repeat=n+1))

    @lru_cache(None)
    def best(worlds, free):
        # Stop asking. Pick a majority for each final action independently.
        earned = sum(max(sum(w[i] == side for w in worlds) for side in (-1, 1))
                     for i in range(n))
        for i in free:
            left = tuple(j for j in free if j != i)
            for move in (0, -1, 1):  # zero is the deliberately useless place
                value = -fee*len(worlds)
                for seen in (-1, 1):
                    remaining = tuple(w for w in worlds if
                                      w[-1]*(1 if w[i] == move else -1) == seen)
                    if remaining:
                        value += best(remaining, left)
                earned = max(earned, value)
        return Q(earned)

    return best(states, tuple(range(n))) / len(states)


class Membrane(unittest.TestCase):
    def test_all_tiny_team_plans(self):
        for fee in (Q(1, 16), Q(3, 16), Q(1, 4), Q(1, 3), Q(15, 32)):
            for n in (1, 2, 3, 4):
                self.assertEqual(solve(n, fee), n*(1-fee)-min(n*(m.HALF-fee), m.HALF))

    def test_prices_and_days(self):
        k = m.two_sides(2, Q(2, 3), m.STANDARD)
        self.assertEqual(k["use_if_flexible"], Q(5, 9))
        self.assertEqual(k["accuracy"], Q(2, 3))
        self.assertEqual(k["flexible"], Q(1, 16))
        self.assertEqual(k["committed"], 0)
        self.assertEqual([i for i in range(1, 101) if m.opening(i)["outsider_gain"] > 0],
                         [4, 5])

    def test_comparison(self):
        for c in (Q(1, 8), Q(1, 4), Q(3, 8), Q(49, 100)):
            for a, b in product((c, m.HALF, 1-c), repeat=2):
                alpha = ((1-c)*a-c*b)/(1-2*c)
                beta = ((1-c)*b-c*a)/(1-2*c)
                self.assertTrue(0 <= alpha <= 1 and 0 <= beta <= 1)
                self.assertEqual((1-c)*alpha+c*beta, a)
                self.assertEqual(c*alpha+(1-c)*beta, b)

    def test_thresholds(self):
        for fee in (m.STANDARD, Q(1, 4), Q(1, 3), Q(3, 8), Q(2, 5)):
            f = m.first_flexible(fee)
            c = m.first_committed(fee)
            for n in range(c+3):
                x = m.two_sides(n, 1-fee, fee)
                self.assertEqual(x["accuracy"] + m.error(n, fee), 1)
                self.assertEqual(x["flexible"] > 0, n >= f)
                self.assertEqual(x["committed"] > 0, n >= c)
            self.assertEqual(m.error(2*c, fee), m.error(2*c-1, fee))
        self.assertEqual(m.first_committed(Q(49, 100)), 13527)
        self.assertEqual(m.first_flexible(Q(49, 100)), 115)

    def test_graphs(self):
        for n in range(1, 6):
            rows = list(m.graphs(n))
            self.assertEqual(sum(r["certain"]+r["half"] for r in rows),
                             2**(n*(n-1)//2))
        for n in range(3, 10):
            edges = tuple((i, (i+1) % n) for i in range(n))
            self.assertEqual(m.signs(n, edges), 1 if n % 2 else m.HALF)
            for tree in combinations(edges, n-1):
                self.assertEqual(m.signs(n, tree), m.HALF)

    def test_adaptive_tree(self):
        # The location of the second test itself gives away the first answer.
        for a, b, c, h in product((-1, 1), repeat=4):
            ab = a*b
            next_pair = "ac" if ab == 1 else "bc"
            observer = h*ab
            self.assertEqual(observer*(1 if next_pair == "ac" else -1), h)
            both = (ab, a*c, ab*a*c) if next_pair == "ac" else (ab, ab*b*c, b*c)
            self.assertEqual(both, (ab, a*c, b*c))
