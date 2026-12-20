import unittest
import numpy as np

from genesis.inventory import Inventory
from experiments.inspection_plan import design


class FiniteInventory(unittest.TestCase):
    def test_age_by_age(self):
        H = 41
        end = np.array([2,3,1,6,-1,41,1,9])
        v = Inventory(end,H)
        j = np.arange(H)[None,:]
        active = (end[:,None]==-1)|(end[:,None]>j)
        np.testing.assert_array_equal(v.alive(H),end<0)
        for extra in (0,4,100):
            trace = (end[:,None]==-1)|(end[:,None]+extra>j)
            for decay in (None,.7,12.,1.e18):
                weight = trace*(1. if decay is None else np.exp(-j/decay))
                for old in (0,4,22,89):
                    ratios = []
                    for h in range(1,H+1):
                        r = v.census(h,old,trace=extra,decay=decay)
                        w = (j<h)*weight
                        self.assertAlmostEqual(r.exposure,w.sum()/v.n)
                        young = w*(j<old)
                        ratios.append(1-young.sum()/w.sum())
                        self.assertAlmostEqual(r.fraction_old,ratios[-1])
                        self.assertAlmostEqual(r.after_loss,(w*(~active)).sum()/w.sum())
                        self.assertAlmostEqual(r.chance(10,h),1-np.exp(-10*w.sum()/(v.n*h)))
                    ages = v.half(old,trace=extra,decay=decay)
                    if ages is not None:
                        self.assertGreaterEqual(ratios[ages-1],.5-1.e-12)
                        if ages>1:
                            self.assertLessEqual(ratios[ages-2],.5+1.e-12)
                    else:
                        self.assertLessEqual(max(ratios),.5+1.e-12)

    def test_confidence(self):
        v = Inventory([1]*900+[-1]*100,1000)
        self.assertEqual(v.half(0),1)
        self.assertEqual(v.old_lower(6,0),1.)
        self.assertEqual(v.old_lower(4,4),0.)
        self.assertEqual(Inventory([1,2,3],10).old_lower(5,2),0.)
        self.assertGreater(v.old_lower(1000,4),.95)
        self.assertLess(v.old_lower(1000,4),v.census(1000,4).fraction_old)
        self.assertEqual(v.half(4),17)
        self.assertIsNone(v.half(4,decay=3.))

    def test_design(self):
        cfg,cases,p = design()
        self.assertEqual(sum(c.n for c in cases.values()),32768)
        for k,c in cases.items():
            self.assertEqual(c.times[-1],int(p[k]["max_time"]))
            self.assertAlmostEqual(float(p[k]["target"]),float(p[k]["prediction"]))
            self.assertTrue(c.units*cfg["old"] in c.times)

    def test_guard(self):
        for dates in ([0,1],[-2,1],[1.5,2],[3,4],[1]):
            with self.assertRaises(ValueError):
                Inventory(dates,3)
        with self.assertRaises(ValueError):
            Inventory([1,2],3).census(4,1)
        with self.assertRaises(ValueError):
            Inventory([1,2],3).census(2,1,decay=0.)
