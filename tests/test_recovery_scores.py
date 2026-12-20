import unittest

import numpy as np

from experiments.recovery import design,OBS
from experiments.recovery_sample import FIELDS
from experiments.recovery_score import hit_scores,time_scores,contrasts,errors


class ScoreTest(unittest.TestCase):
    def test_denominators_limits_and_censoring(self):
        cfg,cases = design()
        c = cases[0]
        x = {key:np.zeros((3,len(OBS))) for key in FIELDS}
        x["time"][:] = [[-1,-1,-1,-1,-1,10],[1,2,3,4,c.date,c.date],
                       [4,-1,-1,-1,c.date,c.cap]]
        x["complete"][1,:] = [c.targets[0],c.H,4*c.H,12*c.H,c.H,c.H]
        x["active"][2,-1] = 3
        x["origins"][1,:] = 1
        x["one_offset"][1,:] = 1
        x["aligned"][:] = x["complete"]
        x["all_square"][:] = x["complete"]**2
        x["all_fourth"][:] = x["complete"]**4
        x["cross"][0,-1] = 3
        x["cross"][1,4] = 2
        p = dict(threshold=c.H,loss=c.delta,hit=".34",rate="1",cc="1",
                 original_one=".8",original_common=".7",repeat="0",distinct=".22",reuse=".1")
        for k in ("origin","offset","matched","later","later_bad","age4","age32","age64"):
            p[k+"_low"],p[k+"_high"] = "0","1"
        for target in ("",".1"):
            p["reuse"] = target
            values = list(hit_scores(c,x,p,1))
            terms = {r["metric"]:r for r in values if r["method"]=="thinned"}
            self.assertEqual(terms["one_offset"]["count"],1)
            self.assertEqual(terms["hit"]["mean"],1/3)
            self.assertEqual(terms["censored"]["mean"],1/3)
            self.assertEqual(terms["normalized_reuse"]["lo"],.1 if target else None)
        p = {a:"0" for a in ("active_j","tilted","cross","compatible","gain","reuse")}
        tab = list(time_scores(c,x,[dict(method="thinned",**p)]))
        fixed = {k["metric"]:k for k in tab}
        self.assertAlmostEqual(fixed["cross"]["mean"],5/3)
        self.assertTrue(list(errors(tab)))
        self.assertFalse(list(contrasts(tab)))
