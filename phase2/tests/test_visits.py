"""Exhaustive checks of small calendar and clock-free lessons."""
import unittest
from fractions import Fraction as Q
from itertools import product

from phase2.models.front import Pair
from phase2.models.visits import Streak, Visit, certify, floor_rate, need, unique, visible, watch


def heard(v, weather, events, even_is_left):
    result = []
    for i in events:
        a, b = even_is_left, not even_is_left
        if visible(weather[i], a, b, v.marked):
            result.append(i)
    return result


class FutureVisitors(unittest.TestCase):
    def test_charge(self):
        # Count inversions by explicit physical arrival times.
        for w in range(2, 9):
            for old in product((0, 1), repeat=w):
                for wind in [0, 1]:
                    flipped = 0
                    for i, b in enumerate(old):
                        a = old[i-1]
                        x, y = Pair().times(0, 2*wind-1, a, b)
                        self.assertEqual(visible(wind, a, b, False), y < x)
                        self.assertEqual(visible(wind, a, b, True), bool(a ^ b))
                        flipped += y < x
                    self.assertLessEqual(flipped, sum(old))
                    self.assertLessEqual(sum(old[i-1] ^ old[i] for i in range(w)), 2*sum(old))

    def test_frame(self):
        for v in [Visit(3, 24, 2, b, b == 1, target=Q(1, 4)) for b in (1, 2)] + [
                Streak(2, 24, 2, 2, False, target=Q(1, 8))]:
            for start in range(2*v.period):
                first = ((start+v.period-1)//v.period)*v.period
                self.assertLessEqual(start, first)
                self.assertLessEqual(first+v.used, start+v.horizon)
                if isinstance(v, Visit):
                    self.assertEqual(v.first_frame(start), first)

    def test_calendar(self):
        for marked, b in [(True, 1), (False, 2)]:
            v = Visit(3, 24, 2, b, marked, target=Q(1, 4))
            after = [0, 0]
            total = cost = 0
            for sky in product((0, 1), repeat=v.used):
                pulses = v.events(sky.__getitem__)
                cost += len(pulses)
                total += 1
                for left in [0, 1]:
                    heard_dates = heard(v, sky, pulses, left)
                    if not heard_dates:
                        continue
                    self.assertEqual(len(heard_dates), 1)
                    report = v.infer(heard_dates[0])
                    self.assertEqual(report, sky[:2])
                    for other in product((0, 1), repeat=4):
                        addr = certify([other[:2], sky[:2], other[2:]], report)
                        self.assertIn(addr, (1, None))
                        after[left] += addr == 1
            for count in after:
                self.assertEqual(Q(count, 16*total), v.chance)
            self.assertEqual(v.send*cost/(2*total*v.period), v.cost)

    def test_no_common_date(self):
        # All signal and sky patterns for one small active frame.
        for relation in (0, 1):
            for marked in [True, False]:
                v = Streak(2, 16, 2, 2, marked, target=Q(1, 8))
                right = total = cost = 0
                for sky in product((0, 1), repeat=v.used):
                    ticks = v.events(sky.__getitem__)
                    visible_days = heard(v, sky, ticks, relation)
                    cost += len(ticks)
                    for other in product((0, 1), repeat=v.used):
                        data = (((x, sky[i]), i in visible_days) for i, x in enumerate(other))
                        answer = watch(data, 2)
                        self.assertIn(answer, (1, None))
                        right += answer == 1
                        total += 1
                self.assertEqual(Q(right, total), v.chance)
                self.assertEqual(v.send*cost/(2*2**v.used*v.period), v.cost)

    def test_two_words_across_boundaries(self):
        # Any pair of observed valid runs of length r with no overlap suffices.
        # Includes an incomplete frame at wake-up. Here only index 2 is stable.
        signal = [1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0]
        for offset in range(6):
            x = [1, 0, 1, 1, 1, 1]*2
            y = [1, 1, 1, 1, 0, 1]*2
            stream = (((x[t], y[t], signal[t]), t % 3 == 2)
                      for t in range(offset, len(signal)))
            self.assertEqual(watch(stream, 3, 2), 2)

    def test_budget(self):
        q = Q(9, 10)
        self.assertEqual(need(16, q), 8)
        self.assertGreaterEqual(unique(16, 8), q)
        self.assertLess(unique(16, 7), q)
        self.assertEqual(floor_rate(16, q, 4096, False, 2048), (q-Q(1, 16))/4096)
        self.assertEqual(floor_rate(100, q, 32, False, 10),
                         sum(q-Q(x, 100) for x in [1, 11, 56])/32)
        with self.assertRaises(ValueError):
            floor_rate(1_000_000, q, 4096, False, 10)
        with self.assertRaises(ValueError):
            Visit(16, 123, 8, 1, True)
        with self.assertRaises(ValueError):
            Streak(16, 100000, 8, 20, False)


if __name__ == "__main__":
    unittest.main()
