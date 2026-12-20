import itertools
from fractions import Fraction as F
import unittest

import numpy as np

from experiments.mixture import (RULES,coefficients,design,slope,theory,update,weights)


class MixtureChecks(unittest.TestCase):
    def test_weights_and_moments(self):
        self.assertEqual(weights("half",5),[F(1,d) for d in (16,16,8,4,2)])
        self.assertEqual(weights("equal",5),[F(1,5)]*5)
        table = {(r["rule"],r["step"]):r for r in theory(8)}
        for n in range(1,8):
            a = table["half",n]
            b = table["reflected",n]
            self.assertEqual(a["v"],b["v"])
            for rule in RULES:
                w = np.array(weights(rule,n),float)
                x = np.array(list(itertools.product([-1.,1.],repeat=n)))
                y = x@w
                r = table[rule,n]
                self.assertAlmostEqual(np.mean(y**4),r["fourth_binary"])
                self.assertAlmostEqual(np.mean(x[:,0]*y),r["weight"])
                self.assertAlmostEqual(np.mean(y**2),r["v"])
            if n>=3:
                self.assertNotEqual(a["fourth_binary"],b["fourth_binary"])

    def test_sequence_products_and_response(self):
        q = design(3,4)
        self.assertEqual(q.tolist(),[list(v) for v in itertools.product(range(3),repeat=4)])
        x = np.array([[-1.,2.],[4.,0.],[0.,-1.]])
        for rule in RULES:
            z = x[q[:,0]]
            for t in range(1,4):
                a = float(update(rule,t))
                z = a*z+(1-a)*x[q[:,t]]
            np.testing.assert_allclose(z,coefficients(rule,4,q,3)@x,atol=1.e-14)
            self.assertAlmostEqual(slope(x[q[:,0]],z),float(weights(rule,4)[0]))

    def test_limit_and_mixed_schedules(self):
        end = weights("reflected",32)[0]
        for r in theory(20):
            if r["rule"]=="reflected":
                self.assertLess(F(r["limit_lower_num"],r["limit_lower_den"]),end)
                self.assertGreater(r["weight"],float(end))
        for seq in itertools.product(("half","reflected"),repeat=6):
            v = F(1)
            for i,rule in enumerate(seq,1):
                w = update(rule,i)
                v = v*w*w+(1-w)**2
            self.assertEqual(v,(1+2*F(1,4**6))/3)
