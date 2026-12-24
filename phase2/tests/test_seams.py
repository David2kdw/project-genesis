import itertools
import unittest

import numpy as np

from phase2.models import seams as s
from phase2.models.seam_exam import answer_rates, exam, scenes


def brute(a, b, u, v, echo, possible):
    results = []
    for order in itertools.permutations(range(len(a))):
        for target in possible:
            first = max(order, key=a.__getitem__)
            j = max(order, key=b.__getitem__)
            tied = a.count(a[first]) > 1
            ask = b[j] + echo*tied > a[first]
            final = a.copy()
            if ask:
                final[j] += u if j == target else v
            actual = max(order, key=final.__getitem__)
            results.append([actual == target, ask, first == target])
    return np.mean(results, axis=0)


class Seams(unittest.TestCase):
    def test_all_ties(self):
        for a, b in itertools.product(itertools.product((0, 1), repeat=3), repeat=2):
            for u, v, echo in itertools.product((-1, 0, 1), repeat=3):
                for target in ((0,), (1, 2)):
                    state = (list(a), list(b), u, v, echo, target)
                    values = answer_rates(*state)
                    self.assertLess(np.max(np.abs(values - brute(*state))), 1e-10)

    def test_reordered_actions(self):
        rng = np.random.default_rng(80)
        w = rng.integers(-2, 3, size=(11, s.DIM), dtype=np.int16)
        w = np.vstack((w, s.pair()))
        for board in scenes(6):
            small = board.as_board(list(itertools.permutations(range(6))))
            a = s.choose(w, small.codes())
            actual = s.check(a, small.posterior())
            identity = board.as_board([list(range(6))])
            p = identity.codes()[0]
            for i, weights in enumerate(w):
                l, r = s.score_tables(weights[None, :])
                expected = answer_rates(l[0, p].tolist(), r[0, p].tolist(),
                                        *map(int, weights[s.YES:]), board.possible)
                for pred, name in zip(expected, ("hit", "ask", "untested")):
                    self.assertAlmostEqual(actual[name][i].mean(), pred)

    def test_constructed_histories(self):
        # All mask/sign combinations, truths, and tie orders on a 4-place line.
        for j, mask, sign in itertools.product(range(4),
                                             itertools.product((0, 1), repeat=3),
                                             (-1, 1)):
            x = s.flashes(np.array([j]), np.array([sign]), 4)
            x[0, 1:-1] *= mask
            order = np.array(list(itertools.permutations(range(4))))
            sea = s.Boards(np.tile(x, (len(order), 1)),
                           np.full(len(order), j), order)
            a = s.choose(s.pair(), sea.codes())
            for values in (a.direct, a.ask, a.positive, a.negative):
                np.testing.assert_array_equal(values[0], values[1])
            np.testing.assert_array_equal(a.test[0, a.ask[0]], a.test[1, a.ask[1]])
            self.assertTrue(np.all(sea.posterior()[np.arange(len(order)), sea.truth()] > 0))
        for i, w in enumerate(s.pair()):
            result = exam(w, 16, True)
            self.assertEqual(result["clear_net"], 1)
            self.assertEqual(result["blur_net"], 13/16)
            self.assertEqual(result["two_net"], (8+5*i)/16)

    def test_analytic_ceiling(self):
        for n, q in itertools.product(range(2, 7), (0, 1/5, 1/2, 0.91, 1)):
            sums = np.zeros(n)
            for bits in itertools.product((0, 1), repeat=n-1):
                size = sum(bits)
                p = q**size * (1-q)**(n-1-size) / n
                visible = np.flatnonzero([1, *bits, 1])
                for j in range(n):
                    lo = visible[visible <= j].max()
                    hi = visible[visible > j].min()
                    sums[hi-lo-1] += p
            for fee in (0, 2, 3, 8):
                ref = s.oracle(n, q, fee)
                np.testing.assert_allclose(ref["mass"], sums, atol=1e-14)
                self.assertAlmostEqual(ref["passive"], (1+(n-1)*q)/n)
                self.assertAlmostEqual(ref["gain"], sum(
                    sums[i-1]*max(1/i-fee/16, 0) for i in range(2, n+1)))

    def test_trial_outcomes(self):
        rng = np.random.default_rng(585)
        w = rng.integers(-8, 9, size=(20, s.DIM), dtype=np.int16)
        for kind in ("seam", "yoked", "blur", "two"):
            for allow in (False, True):
                sea = s.boards(rng, 128, 16, .5, kind)
                a = s.choose(w, sea.codes(), allow=allow)
                if not allow:
                    self.assertFalse(a.ask.any())
                p = sea.posterior()
                self.assertTrue(np.all(p[np.arange(128), sea.truth()] > 0))
                if kind == "yoked":
                    np.testing.assert_allclose(p, 1/16)
                expected = s.check(a, p)
                self.assertTrue((expected["regret"] > -1e-12).all())
                # Turn the conditional scoring rule into a realized return.
                true = (np.arange(16) == sea.truth()[:, None])
                actual = s.earned(a, sea.truth())
                trial = s.check(a, true)["net"].sum(axis=1)
                np.testing.assert_allclose(actual, 16*trial)

    def test_local_bound_and_restricted_transfer(self):
        rng = np.random.default_rng(97)
        normal = rng.integers(-8, 9, size=(100, s.DIM), dtype=np.int16)
        good = normal.copy()
        near = 5+s.TERMS.index((1, 2))
        # Draw many restricted laws, including some near a competent one.
        good[:, 1:5] = 0
        good[:, 5:s.WIDTH] %= 3
        good[:, near] = -8
        good[:, 0] = 1
        good[:, s.WIDTH] = 0
        good[:, s.WIDTH+1:2*s.WIDTH] = good[:, 1:s.WIDTH]
        good[:, s.YES:] = [0, -3, 4]
        for n in (6, 10, 16):
            passed = 0
            for weights in np.vstack([normal, good]):
                t = exam(weights, n, False)
                self.assertLessEqual(t["two_ask"], 2*t["clear_e"]+1e-10)
                self.assertLessEqual(t["two_net"], .5+(5/16)*t["two_ask"]+1e-10)
                self.assertLessEqual((3/16)*t["clear_e"], 1-t["clear_net"]+1e-10)
            for weights in good:
                t = exam(weights, n, True)
                if t["clear_e"] == 0 and t["blur_gain"] > 1e-10:
                    passed += 1
                    self.assertEqual(t["interior_net"], 13/16)
            self.assertGreater(passed, 0)  # prevent vacuous implication

    def test_sign_sensitive_counterexample(self):
        w = s.pair()[1]
        w[[1, 4, 5+s.TERMS.index((1, 2))]] = [1, -1, -4]
        w[s.WIDTH:2*s.WIDTH] = w[:s.WIDTH]
        for n in (6, 16):
            t = exam(w, n, True)
            self.assertEqual(t["clear_e"], 0)
            self.assertGreater(t["blur_gain"], 0)
            self.assertEqual(t["interior_net"], .5)

    def test_paired_selection_and_mutation_constraints(self):
        seeds = [np.random.default_rng(77) for _ in range(8)]
        for rng, group in zip(seeds, ("", "E", "R", "L", "RL", "EL", "ER", "ERL")):
            setting = s.School(echo="E" in group, linked="L" in group,
                               relative="R" in group)
            winners = s.season(rng, s.blank(setting.parents), setting, 21)
            if setting.linked:
                np.testing.assert_array_equal(
                    winners[:, 1:s.WIDTH], winners[:, s.WIDTH+1:2*s.WIDTH])
            if setting.relative:
                self.assertFalse(winners[:, 1:5].any())
                self.assertFalse(winners[:, s.WIDTH+1:s.WIDTH+5].any())
            self.assertLessEqual(abs(winners).max(), 8)
            selected = s.representative(rng, winners, setting)
            self.assertTrue((selected == winners).all(axis=1).any())
        self.assertEqual(len(set(rng.bytes(64) for rng in seeds)), 1)
