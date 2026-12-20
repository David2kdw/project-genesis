from fractions import Fraction as Q
from itertools import product
import json
import unittest

import numpy as np

from experiments.visit_grid import OUT,partitions
from experiments.visit_integer import first_bounds,return_value
from experiments.visit_optimum import bound,worst,SCALE
from experiments.visit_streams import Survey
from genesis.horizons import power,first_hits,second_hits
from genesis.visit_risk import first_worst
from tools.check_visit_certificate import verify,direct


class SurveyChecks(unittest.TestCase):
    def test_schedule_certificate(self):
        doc = json.loads((OUT/"optimum.json").read_text())
        count,kept,n,r = verify(doc)
        self.assertEqual((count,kept),(41959382089,11))
        self.assertEqual(n,(18,18,18,17,14,13,11,10,9))
        self.assertEqual(worst(n)[0],r)
        self.assertLess(r,Q(1,48))

    def test_dynamic_lower(self):
        b = 11
        for j in range(1,8):
            law = [(Q(1,3),Q(1,3),True),(Q(2,3),Q(5,6),False)]
            dp = bound(j,law,b)
            values = {}
            for size in range(1,b+1):
                for n in partitions(size):
                    if len(n)!=j:
                        continue
                    oracle = direct(n)
                    self.assertEqual(worst(n)[0],oracle)
                    self.assertAlmostEqual(first_worst(n,power(b,1)).risk.mse,float(oracle))
                    values[n] = dp.offset+sum(dp.cost[i,u] for i,u in enumerate(n))
                    self.assertLessEqual(Q(int(values[n]),SCALE),oracle)
            self.assertEqual(dp.lower,min(values.values()))
            for limit in (dp.lower,dp.lower+SCALE//50):
                self.assertEqual(set(dp.under(limit)),{n for n,y in values.items() if y<=limit})

    def test_packed_polynomials(self):
        p = Q(3,4)
        for n,k in ((3,2),(5,3),(7,8)):
            exact = first_bounds([n]*k,p,n)
            q = p*k/(k+1)
            risk = q*(1-q)/n+(p-q)**2
            self.assertEqual(exact,(risk,risk))
            lower,upper = first_bounds([n]*k,p,8)
            self.assertTrue(lower<=risk<=upper)
        self.assertEqual(return_value(1,3,p),first_bounds([3],p,3)[0])
        self.assertEqual(return_value(7,1,p),first_bounds([1],p,1)[0])

    def test_compact_schedules(self):
        for method in ("equal","nested"):
            a = Survey("uniform",16,method)
            n = a.counts
            x = np.array(list(product(*(range(1,int(t)+2) for t in a.maxima))))
            y = a.records(x)
            for row,result in zip(x,y):
                t = first_hits(n,lambda i,j:row[i]==j)
                np.testing.assert_allclose(result[1:],[t.estimate,t.visits,t.fields,t.positives])
        for b in range(1,10):
            a = Survey("uniform",b,"return")
            v = np.array(list(product(range(a.cap+1),repeat=a.n)))
            for row,result in zip(v,a.records(v)):
                t = second_hits(b,a.cap,lambda i,j:row[i]>0 and j in (1,row[i]+1))
                np.testing.assert_allclose(result[1:],[t.estimate,t.visits,t.fields,t.positives])

    def test_pulse_distribution(self):
        # Integrate over the period k and phase directly. Every k gives
        # mass P(K=k)/k at each eligible first date up to k.
        v = Survey("periodic",128,"nested")
        q = Survey("periodic",128,"return")
        self.assertAlmostEqual(float(q.cdf[0]),.8)
        for j in range(1,11):
            first = .4*sum(2/(k*(k+1)*(k+2)) for k in range(j,100))
            first += .4/(100*101)
            self.assertAlmostEqual(first,v.cdf[j-1]-(v.cdf[j-2] if j>1 else 0.))
            self.assertAlmostEqual(first,1.-q.cdf[j-1])
        for mode in ("uniform","once","rare01","rare001"):
            np.testing.assert_allclose(v.cdf,Survey(mode,128,"nested").cdf)
