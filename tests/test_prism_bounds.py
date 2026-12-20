import unittest
from fractions import Fraction

from experiments.prism_bounds import (MOVING,PRISM,intervals,read_rows,
                                      stochastic_inputs,two_sided,num,SCALE)


class FormulaBounds(unittest.TestCase):
    def test_series(self):
        self.assertEqual(two_sided(num(0)).lo,SCALE)
        # NIST 2 * (1-Phi(1)) rounded toward zero in the last place.
        v = num(".3173105078629141028")
        q = two_sided(num(1))
        self.assertGreater(q.lo,v.hi)
        self.assertLess(q.hi,(v+num(".0000000000000000001")).lo)
        with self.assertRaises(ValueError):
            two_sided(num("1.74"))

    def test_deep_order(self):
        data = {(x["setting"],x["p"]):x for x in intervals()}
        for r in read_rows(MOVING/"deep.csv"):
            v = data[r["setting"],int(r["p"])]
            q = Fraction(r["probability"])*v["denominator"]
            self.assertTrue(v["prob_lo"]<q<v["prob_hi"])
            if r["setting"]==".13":
                w = data[".15",v["p"]]
                self.assertGreater(v["prob_lo"]-w["prob_hi"],v["denominator"]*4//100)

    def test_prism_predictions(self):
        index = {x["id"]:x for x in stochastic_inputs()}
        for r in read_rows(PRISM/"predictions.csv"):
            v = index.pop(r["id"])
            for x in (r["prediction"],r["target"] or r["prediction"]):
                p = Fraction(x)*v["denominator"]
                self.assertTrue(v["prob_lo"]<p<v["prob_hi"])
        self.assertFalse(index)
