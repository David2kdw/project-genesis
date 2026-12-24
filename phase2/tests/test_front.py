"""Checks that do not use the marginal formula to select predictions."""

import unittest
from collections import Counter
from fractions import Fraction as Q
from itertools import product

from phase2.models.front import Pair, after, bargain, reader_advantage, retirement_cost, values


def brute_reader(m, n):
    # Side effects: none. Enumerate nature's rule and every sign, run the
    # elimination literally, and forecast the *next actual answer*.
    senses = list(product((-1, 1), repeat=m))
    all_rules = list(product(range(m), (-1, 1)))
    total = sole = correct = 0
    retained = Q(0)
    for k, s in all_rules:
        for days in product(senses, repeat=n+1):
            rules = all_rules
            for cue in days[:-1]:
                truth = cue[k]*s
                rules = [(j, z) for j, z in rules if cue[j]*z == truth]
            sole += len(rules) == 1
            retained += Q(1, len(set(j for j, z in rules)))
            votes = Counter(days[-1][j]*z for j, z in rules)
            answer = 1 if votes[1] >= votes[-1] else -1
            correct += answer == days[-1][k]*s
            total += 1
    return Q(sole, total), Q(correct, total)-Q(1, 2), retained/total


def death(m, n):
    # n mixed days were observed. Sum survival of each nonempty subset
    # through the first h ordinary days and sum geometric series in h.
    if not n:
        return Q(1, 2)+death(m, 1)
    result = 0
    for subset in product([0, 1], repeat=m):
        k = sum(subset)
        if k:
            p = Q(1, 2**((k-subset[0])*(n-1)))
            result += (-1)**(k+1)*p/(1-Q(1, 2**k))
    return result/2


class OldClocks(unittest.TestCase):
    def test_signs(self):
        for lag in (.01, -.08, .2, -.23):
            p = Pair(lag)
            for a, b in [(0, 0), (1, 5), (5, 2)]:
                mixed = 0
                for day in range(7):
                    kinds = {p.ordinary_first(day, w, a, b) for w in [-1, 1]}
                    mixed += len(kinds) == 2
                    self.assertIn(True, kinds)
                self.assertEqual(mixed, p.exposure(a/8, b/8, .37))
                self.assertEqual(mixed, abs(a-b) if abs(lag) < .125 else 0)
        self.assertEqual(Pair().exposure(2.5, 4., 0, 27), 7)
        for lag in (0, .125, .75):
            with self.assertRaises(ValueError):
                Pair(lag)

    def test_reader(self):
        for m in range(1, 4):
            for t in range(4):
                r = after(m, t)
                self.assertEqual((r.unique, r.extra, r.retained), brute_reader(m, t))
        for d in range(1, 11):
            adv = sum(abs(sum(x)) for x in product([1, -1], repeat=d))
            self.assertEqual(reader_advantage(d), Q(adv, 2*d*2**d))

    def test_late(self):
        for n in (0, 1, 2, 7, 22):
            for m in (1, 2, 4, 8):
                self.assertEqual(after(m, n).late_loss, death(m, n))
        self.assertEqual(retirement_cost(1), 1)
        self.assertEqual(retirement_cost(2), Q(4, 3))

    def test_alarm(self):
        m, fee, length = 3, 1, 9
        rows = values(length, m, fee)
        # Explicit first reversal for every order history, averaging over
        # cues conditional on each freely chosen sequence of right answers.
        for n in range(length+1):
            blind = kept = Q(0)
            for flips in product((0, 1), repeat=n):
                if 1 not in flips:
                    kept += Q(1, m)
                    continue
                r = n - flips.index(1) - 1
                # When r > 0 the true rule and all d-1 other cues surviving
                # have independently fair guesses except for the correct vote.
                gain = sum(after(m, t).extra for t in range(r))
                blind += gain - fee - death(m, r)
                kept += after(m, r).retained
            self.assertEqual(rows[n].surprised, blind/2**n)
            self.assertEqual(rows[n].kept, kept/2**n)
        r = values()
        self.assertEqual(next(i for i, a in enumerate(r) if a.informed > 0), 13)
        self.assertEqual(next(i for i, a in enumerate(r) if a.surprised > 0), 17)

    def test_all_short_memories(self):
        # Forecast is known. Classify all policies deciding whether to
        # override it on each *contrary* day given l preceding weather signs.
        # Predicting anything else on ordinary days is dominated for both aims.
        for l in range(5):
            widths = list(product((0, 1), repeat=l))
            index = {pattern: j for j, pattern in enumerate(widths)}
            # Slack days after the switch before first contrary weather.
            # For any k >= l they all result in the same last l signs.
            hits = Counter()
            for before in widths:
                for k in range(l+1):
                    signs = (before+(0,)*k)[k:]
                    hits[index[signs]] += Q(1, 2**(l+min(k+1, l)))
            self.assertEqual(sum(hits.values()), 1)
            cost = {}
            for bits in product((0, 1), repeat=len(widths)):
                err = Q(sum(bits), 2*len(bits))
                fail = sum(v for j, v in hits.items() if not bits[j])
                cost[err] = min(cost.get(err, 1), fail)
            for h in range(l+1):
                err, limit = bargain(h)
                self.assertEqual(cost[err], limit)
                self.assertTrue(all(v >= 1-Q(1, 2**h)-h*k for k, v in cost.items()))
        self.assertEqual(bargain(9), (Q(1, 1024), Q(1013, 1024)))

    def test_retention_without_end_marker(self):
        # Suffix observations after the last mixed day have no label
        # dependence on the latent true bit. Take the first entry in the
        # last nonempty set. No knowledge of the retirement date.
        for n in range(4):
            for pad in (0, 1, 3):
                m = 2
                all_rules = list(product(range(m), (-1, 1)))
                count = correct = 0
                for k, s in all_rules:
                    for seq in product(list(product((-1, 1), repeat=m)), repeat=n+pad):
                        rules = all_rules
                        for day, z in enumerate(seq):
                            answer = z[k]*s if day < n else 1
                            new = [(i, b) for i, b in rules if z[i]*b == answer]
                            if not new:
                                break
                            rules = new
                        correct += rules[0][0] == k
                        count += 1
                self.assertEqual(Q(correct, count), after(m, n).retained)


if __name__ == "__main__":
    unittest.main()
