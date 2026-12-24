from collections import Counter
import unittest
from unittest.mock import patch

import numpy as np

from phase2.experiments import lessons, pupil, seams as study
from phase2.models import seams as m


class Lessons(unittest.TestCase):
    def test_replay(self):
        run = pupil.RUN
        original = m.boards
        log = []

        def measure(*args, **kwargs):
            sea = original(*args, **kwargs)
            log.append(lessons.counts(sea))
            return sea

        with patch.object(m, "boards", measure):
            w, _ = study.select(study.Case("E", "early"), run, False)
        self.assertEqual(len(log), study.ROUNDS+1)
        np.testing.assert_array_equal(w, pupil.coefficient())
        end = log.pop()
        total = Counter()
        for r in log:
            total.update(r)
        self.assertEqual(dict(run=run, **total, **{"final_"+k: n for k, n in end.items()}),
                         lessons.audit(run))
        self.assertEqual(total["clear"] + end["clear"], 0)
        self.assertEqual(total["local_visible"] + end["local_visible"], 9283)

    def test_extraction(self):
        rng = np.random.default_rng(545)
        w = pupil.coefficient()
        s = m.boards(rng, 2048)
        a, b, echoes = pupil.scores(s.light, w)
        code = s.codes()
        x, y = m.score_tables(w[None, :])
        np.testing.assert_array_equal(x[0, code], np.take_along_axis(a, s.order, axis=1))
        np.testing.assert_array_equal(y[0, code], np.take_along_axis(b, s.order, axis=1))
        choices = m.choose(w[None, :], code)
        np.testing.assert_array_equal(choices.ask[0], (echoes.max(axis=1) > a.max(axis=1)))
