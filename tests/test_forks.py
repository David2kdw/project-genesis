import unittest

import numpy as np

from experiments.convention_counts import continuation, transition
from experiments.convention_exact import exact
from genesis.conventions import Convention
from genesis.marks import SiteRule, MarkHistory


class ForkTest(unittest.TestCase):
    def test_permutation_preserves_winners_and_marks(self):
        for K in (1, 7, 223):
            for placement in ("matching", "collision"):
                parent = MarkHistory(SiteRule(Convention(change=.15), K, placement=placement), 3845)
                for _ in range(6):
                    alt = parent.fork(shuffle=True).step()
                    keep = parent.step()
                    for key in ("read", "working", "work", "delivered", "sent"):
                        np.testing.assert_array_equal(getattr(keep, key), getattr(alt, key))
                    for key in ("k", "m", "x", "writer_origin"):
                        np.testing.assert_array_equal(getattr(keep.after, key), getattr(alt.after, key))
                    a, b = alt.after, keep.after
                    np.testing.assert_array_equal(a.w>=0, b.w>=0)
                    def winners(frame):
                        s = frame.after
                        return sorted(zip(s.parent, s.origin, s.w, s.r, s.reserved))
                    self.assertEqual(winners(keep), winners(alt))
                    if K>100:
                        self.assertFalse(np.array_equal(a.parent, b.parent))

    def test_labeled_laws(self):
        rule = Convention(change=.07)
        n = 90000
        sites = [(0,1,1),(1,0,0),None]
        x = np.zeros((n,2,2,3), dtype=np.int64)
        for site in sites[:2]:
            x[(slice(None), *site)] = 1
        for shuffle in (False, True):
            for collide in (False, True):
                rng = np.random.default_rng(74)
                expected = exact(rule, sites, shuffle, collide)
                self.assertAlmostEqual(sum(expected.values()), 1., places=12)
                out = continuation(rng, rule, 3, x, [0,1], shuffle=shuffle,
                                   placement="collision" if collide else "matching")
                np.testing.assert_array_equal(x, out[:,0])
                view = out[:,1]
                if not shuffle and not collide:
                    same = transition(np.random.default_rng(74), rule, 3, x)
                    np.testing.assert_array_equal(view, same)
                vals, freq = np.unique(view.reshape(n, 12), axis=0, return_counts=True)
                prop = {tuple(np.repeat(np.arange(12), z)): m/n for z, m in zip(vals, freq)}
                self.assertTrue(prop.keys() <= expected.keys())
                tv = sum(abs(prob-prop.get(k, 0.)) for k, prob in expected.items())/2
                self.assertLess(tv, .016)

    def test_no_attempts_or_free_places(self):
        for success, remaining in [(0., 0.), (1., 1.)]:
            rule = Convention(local=1., success=success)
            x = np.zeros((8,2,2,3), dtype=np.int64)
            x[:,1,1,2] = 5
            for shuffle in (False, True):
                out = continuation(np.random.default_rng(95), rule, 5, x, [1, 51],
                                   mode="bypass", placement="collision", shuffle=shuffle)
                np.testing.assert_array_equal(out.sum(axis=(2,3,4)), 5*remaining)

    def test_schedule_contract(self):
        x = np.zeros((3,2,2,3), dtype=np.int64)
        for bad in ([1.5], [1,1], [-1], [3,2], [], [2**46]):
            with self.assertRaises(ValueError):
                continuation(np.random.default_rng(2), Convention(), 4, x, bad)
        with self.assertRaises(ValueError):
            SiteRule(Convention(), shuffle="False")
