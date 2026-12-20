import unittest
from decimal import Decimal,localcontext

import numpy as np

from genesis.prism import scales
from genesis.provision import Users
from genesis.regular_clock import graph
from experiments.moving_proof import quantities
from experiments.prism_certificate import exp_cover,D,enclose
from experiments.prism_plan import design,linear


class Prism(unittest.TestCase):
    def test_signed_map(self):
        for setting in (.13,.15):
            a = scales(setting)
            gap = .003
            p = Users(a.rule_at(gap),((0,0),)*6,service=a.critical.service)
            unit = np.array([1.,1.,1.,-1.,-1.,-1.])
            x = a.z.theta/6
            for s in (.013,.25,.94):
                history = p.path((1+unit*s)*x,np.full(6,x),graph("prism"),150)
                for i,n,m,v,w,B in a.curve(gap,s,stop=150):
                    self.assertAlmostEqual(history[i+1].sum(),n)
                    self.assertAlmostEqual(history[i]@unit/m,w)
                    self.assertAlmostEqual(history[i+1]@unit/n,v)

    def test_critical_variance(self):
        for setting in (.13,.15):
            a = scales(setting)
            self.assertAlmostEqual(linear(a,0,3200),a.sigma,places=7)
            self.assertLess(abs(a.net),.1)
            exact = quantities(3,1,str(setting))
            self.assertEqual(a.net>0,exact["net"].lo>0)
            from experiments.provision_proof import SCALE
            self.assertAlmostEqual(a.border,exact["border"].lo/SCALE,places=9)
            self.assertAlmostEqual(a.net,exact["net"].lo/SCALE,places=9)

    def test_series(self):
        with localcontext() as ctx:
            ctx.prec = 80
            for x in (0,1,D//200,3*D//10,D,2*D):
                y = (1-(-Decimal(x)/D).exp())*D
                self.assertLessEqual(exp_cover(x,False),y)
                self.assertGreaterEqual(exp_cover(x,True),y)

    def test_forecast(self):
        cfg,cases,rows = design()
        self.assertEqual(len(rows),48)
        self.assertEqual(sum(c.n for c in cases.values()),49152)
        for k,c in cases.items():
            q = rows[k]
            if q["target"]:
                self.assertAlmostEqual(float(q["target"]),float(q["prediction"]),places=8)
            self.assertLess(float(q["pred_low"]),float(q["prediction"]))
            self.assertGreater(float(q["pred_high"]),float(q["prediction"]))
            self.assertLess(c.level,2./3.)
            self.assertGreater(c.level,.5)
            self.assertEqual(c.times[-1],4*int(q["base_time"]))
        row = rows["x15_64000_half"]
        cert = enclose(row["setting"],row["same"],float(row["cut"]))
        self.assertTrue(0<cert["collapse"]<5000)
        self.assertGreater(cert["effective_margin"],0)

    def test_response_monotone(self):
        a = scales()
        c = [a.cut(q) for q in [.002,.005,.01,.02]]
        self.assertTrue((np.diff(c)>0).all())
        self.assertAlmostEqual(a.predicted(10**5,a.initial(10**5,.7)),.7)
        with self.assertRaises(ValueError):
            a.reference(0.)
