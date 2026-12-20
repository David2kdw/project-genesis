"""Offline field-data checks and moment identities."""
import unittest

import numpy as np
from scipy.stats import binom

from tools.count_visits import parse_literal
from experiments.field_fit import VisitCount, read_data, rounded_check
from experiments.field_bounds import maximum, records, tangent, evaluate
from experiments.field_envelope import basis, mixture_objective
from experiments.field_floor import finite, cap, floor_ceiling, mass_upper
from experiments.field_moments import endpoints, moments, verify_rounded, witness
from experiments.provision_proof import num, SCALE


def avg(x):
    return .5*(x.lo+x.hi)/SCALE


class Field(unittest.TestCase):
    def test_extraction_and_rounding(self):
        self.assertEqual(parse_literal("rep(0,5),rep(2,3)",3),[5,0,3,0])
        for bad in ("rep(0,5),rep(0,2)","rep(0,3)+0","rep(9,1)"):
            with self.assertRaises(ValueError):
                parse_literal(bad,3)
        data = read_data()
        self.assertEqual(data["songsparrow"].sum(),48)
        self.assertEqual(data["songsparrow"][0],24)
        self.assertEqual(sum(y.sum() for y in data.values()),712)
        for name,y in data.items():
            r = rounded_check(name,y,VisitCount(len(y)-1))
            self.assertLess(abs(r["difference"]),.05)

    def test_gradient_and_total_probability(self):
        y = read_data()["catbird"]
        model = VisitCount(len(y)-1)
        for z in (np.array([.15,.92,.45,.7]),np.array([.2,.01,.1,.4])):
            val,g = model.nll(z,y,None)
            self.assertTrue(np.isfinite(val))
            for v,expected in zip(1e-6*np.eye(4),g):
                fd = (model.nll(z+v,y,None)[0]-model.nll(z-v,y,None)[0])/2e-6
                self.assertAlmostEqual(expected,fd,5)
        for q,b in ((.3,0.),(1.,.1),(.99,12.),(.1,.37)):
            p,jac = model.conditional((.12,b,q))
            self.assertAlmostEqual(sum(p),1.,12)
            np.testing.assert_allclose(jac.sum(axis=1),0.,atol=1.e-12)

    def test_envelope(self):
        # Bernstein coefficients of 4u(1-u)
        b,n = maximum([0,2*SCALE,0])
        self.assertEqual(b,SCALE)
        self.assertEqual(n,2)
        y = np.array([11, 7, 3])
        u = np.linspace(0.,1.,11)
        for row,x in zip(basis(2,u),u):
            np.testing.assert_allclose(row,binom.pmf(np.arange(3),2,x),atol=1.e-14)
        top,_,_ = tangent(y,[num(".5"),num(".3"),num(".2")])
        for z in ([.6,.4,.2,.6],[.7,.3,.35,.75]):
            z = np.array(z)
            loss,g = mixture_objective(z,y)
            self.assertLessEqual(-loss,top/SCALE)
            for v,expected in zip(1.e-6*np.eye(4),g):
                fd = (mixture_objective(z+v,y)[0]-mixture_objective(z-v,y)[0])/2.e-6
                self.assertAlmostEqual(expected,fd,6)

    def test_independent_histogram_likelihood(self):
        for r in records("candidates.csv"):
            y = read_data()[r["name"]]
            exact = evaluate(y,r)
            self.assertLess(abs(float(r["nll"])+avg(exact)),3e-7)
            self.assertLessEqual(exact.hi,0)

    def test_two_visit_floor_by_hand(self):
        s = [num(x) for x in (1,".3",".15")]
        lower,floor = endpoints(s)
        self.assertAlmostEqual(avg(lower),.6)
        self.assertAlmostEqual(avg(floor),.15/.7)
        self.assertAlmostEqual(avg(cap(s)),.5)
        self.assertAlmostEqual(avg(mass_upper(s,num(".1"))),1.)
        self.assertAlmostEqual(avg(mass_upper(s,num(".3"))),.8)
        self.assertAlmostEqual(avg(mass_upper(s,num(".5"))),.6)

    def test_constructive_alternatives(self):
        for r in records("candidates.csv"):
            s = moments(r)
            x = witness(s,"min_positive")
            self.assertEqual(float(x[0][0]),0.)
            self.assertGreater(float(x[0][1]),0.)
            y = witness(s,"max_floor")
            self.assertGreater(float(y[0][0]),0.)
            for pairs in x,y:
                for u,w in pairs:
                    self.assertTrue(0 <= float(u) <= 1. and float(w) > 0)
                verify_rounded(pairs,s)

    def test_sampling_bounds(self):
        # For one positive field with m=2, Pr(Y=1|Y>0)=2(1-e)/(2-e).
        for alpha in (.1,.01):
            self.assertAlmostEqual(floor_ceiling(2,1,1,alpha),2*(1-alpha)/(2-alpha))
        for y in list(read_data().values())+[np.array([10,0,0]),np.array([0,0,10])]:
            b = [finite(y,v) for v in (0.,.01,.1,.5)]
            self.assertTrue(all(l["upper"] >= r["upper"] for l,r in zip(b,b[1:])))
            self.assertTrue(all(r["lower"] >= r["positive_lower"] for r in b))
