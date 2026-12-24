import itertools
import unittest

import numpy as np

from phase2.experiments import listeners as l
from phase2.models import seams as m
from phase2.models.seam_exam import scenes


class Listeners(unittest.TestCase):
    def test_tied_choices(self):
        rng = np.random.default_rng(8431)
        w = rng.integers(-3, 4, (20, m.DIM), dtype=np.int16)
        reference = {}
        for board in scenes(6):
            sea = board.as_board(list(itertools.permutations(range(6))))
            result = m.choose(w, sea.codes())
            chance = sea.posterior()[np.arange(720), result.test]
            is_known = ((chance == 0) | (chance == 1)) & result.ask
            reference.setdefault(board.exam, []).append(is_known.mean(axis=1))
        for j, weights in enumerate(w):
            for name, rate in l.anchors(weights, 6, True).items():
                self.assertAlmostEqual(rate, np.mean(reference[name], axis=0)[j])

    def test_perfect_and_wasteful(self):
        w = m.pair()[1]
        perfect = l.mixtures(w, 16, True)
        for kind in ("blur", "two"):
            self.assertEqual(perfect[kind+"_old"], 1-l.C/2)
            self.assertEqual(perfect[kind+"_eight"], 0)
        w[m.WIDTH] = 1  # test even when a direct lift would always work
        waste = l.mixtures(w, 16, True)
        self.assertEqual(waste["two_old"], 1-l.C)
        self.assertEqual(waste["two_tau"], .5)
        self.assertEqual(waste["two_eight"], l.D*255/256)
        self.assertEqual(l.perfect(16, 0)["one"], 0)
        self.assertEqual(l.perfect(16, 1)["one"], 0)
        self.assertGreater(l.perfect(16, .5)["one"], 0)
