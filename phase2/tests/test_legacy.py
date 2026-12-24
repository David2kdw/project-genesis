"""A direct check with tiny skies, including a genuinely unknown new sign."""
import unittest
from fractions import Fraction as Q
from itertools import product

from phase2.models.front import after, values
from phase2.models.legacy import calendars, evidence, position_counts

SIGNS = (-1, 1)


def actual(m, n, e):
    # Fix the true location 0 and positive sign by exchangeability, then
    # enumerate the entire sequence of old cues and old interfering signs.
    correct = edge = later = Q(0)
    skies = list(product(SIGNS, repeat=m))
    best = [Q(0) for _ in range(m)]
    for k in range(m):
        best[k] = Q(sum(a[0]*s*a[k] == b[0]*s*b[k]
                        for a, b, s in product(skies, skies, SIGNS)), 2*len(skies)**2)
    for cues in product(skies, repeat=n):
        for flips in product(SIGNS, repeat=n):
            ys = [s[0]*f for s, f in zip(cues, flips, strict=True)]
            bad = flips.count(-1)
            r = e**bad * (1-e)**(n-bad)/len(skies)**n
            count = {(k, sign): sum(s[k]*sign == y for s, y in zip(cues, ys, strict=True))
                     for k, sign in product(range(m), SIGNS)}
            top = [p for p, y in count.items() if y == max(count.values())]
            for k, sign in top:
                correct += r*(k == 0)/len(top)
                later += r*best[k]/len(top)
                win = sum(1-e if s[0] == s[k]*sign else e for s in skies)/len(skies)
                edge += r*(win-Q(1, 2))/len(top)
    return correct, edge, later


class TwoColleges(unittest.TestCase):
    def test_calendars(self):
        for m in range(1, 8):
            a = calendars(7, m)
            for day in range(-1, 7*m+3):
                p, q = [position_counts(z, day) for z in a.values()]
                self.assertEqual(p, q)
                self.assertEqual(p[1], int(0 <= day < 7*m))

    def test_sky(self):
        for e in [Q(0), Q(1, 5)]:
            for m, n in [(1, 2), (2, 0), (2, 3), (3, 2)]:
                ev = evidence(n, m, e)
                self.assertEqual((ev.correct, ev.extra, ev.later), actual(m, n, e))
        for m in (1, 2, 11):
            for n in range(14):
                ev = evidence(n, m, 0)
                self.assertEqual(ev.correct, after(m, n).retained)
                self.assertLessEqual(ev.extra, after(m, n).extra)
        with self.assertRaises(ValueError):
            evidence(1, 2, Q(1, 2))

    def test_robust(self):
        # A lower bound in the long history exceeds even a genie-assisted
        # bound in the split one. Both investments still pay.
        v = values(48)
        e = Q(1, 10)
        obs = [evidence(n, 16, e) for n in range(49)]
        one = sum(z.extra for z in obs[:48])-4
        half = sum(z.extra for z in obs[:24])-4
        self.assertGreater(half, 0)
        self.assertGreater(one, 2*((1-2*e)*v[24].gross-4))
        self.assertGreater(2*obs[24].later, obs[0].later+obs[48].later)
        self.assertGreater(2*obs[24].later, Q(198, 100))


if __name__ == "__main__":
    unittest.main()
