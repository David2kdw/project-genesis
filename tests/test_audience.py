import unittest
from collections import Counter
from dataclasses import replace
from math import sqrt

import numpy as np
from scipy.special import ndtr
from scipy.stats import binom,exponnorm

from genesis.conventions import Convention
from genesis.audience import Audience,allocation_noise,growing,label_test,mix_integral,stable
from genesis.traffic import Blind
from experiments.audience import simulate
from experiments.audience_plan import cases
from experiments.audience_reference import tiny,explicit,seats


def model():
    return Audience(Convention(12,.98,.09,.99,.995,0.,0.),3,.66,.51,Blind(.5))


class AudienceTest(unittest.TestCase):
    def test_geometry(self):
        for bad in (dict(visibility=1.),dict(k=True),dict(k=33),dict(delta=-1.),
                    dict(rule=Convention()),dict(service=.5)):
            with self.assertRaises(ValueError):
                replace(model(),**bad)
        a = model()
        b = replace(a,delta=-.99)
        n = a.constants()["N"]
        p = np.full(3,n/3)
        d = np.array([-.06,.025,.035])
        y = d/np.linalg.norm(d)
        for m in (a,b,a.as_neutral()):
            c = m.constants()
            np.testing.assert_allclose(m.access.mean(axis=0),m.visibility)
            np.testing.assert_allclose(m.deterministic(p,p),p,atol=2.e-15)
            dy = (m.deterministic(p,p+d)-p)@d/(d@d)
            self.assertAlmostEqual(dy,c["C"],places=12)
            old,current = p+d,p+.5*d
            z = n*(m.a+m.b*m.visibility*n)+m.b*m.delta*.5*(d@d)
            self.assertAlmostEqual(m.deterministic(current,old).sum(),m.service.cover(z))
            self.assertAlmostEqual(m.deterministic(p+d,p)@y,d@y)
            self.assertEqual(c["V"],a.constants()["V"])
            self.assertEqual(c["U"],a.constants()["U"])
            self.assertGreater(c["J_ticket"],c["J_people"])
        self.assertGreater(a.constants()["r"],1.)
        self.assertLess(b.constants()["alpha"],0.)

    def test_density_integral(self):
        for s in (.0001,.3,2.,32.):
            f = growing(s,2)
            self.assertAlmostEqual(ndtr(f["cut"]),f["specificity"])
            law = exponnorm(2*s)
            self.assertAlmostEqual(law.sf(f["cut"]),f["sensitivity"],places=8)
            self.assertAlmostEqual(law.pdf(f["cut"]),
                                   np.exp(-.5*f["cut"]**2)/np.sqrt(2*np.pi),places=8)
            for y in (-1.,0.,3.):
                self.assertAlmostEqual(law.cdf(y),mix_integral(y,s,2),places=8)
        for df in (1,4,31):
            for s in (1.e-8,.1,1.e4):
                self.assertGreater(growing(s,df)["accuracy"],.5)
        self.assertEqual(stable(0.)["accuracy"],.5)
        self.assertAlmostEqual(stable(-2)["accuracy"],ndtr(1.))
        # Three labels give a chi-square with two degrees of freedom.
        # Check the scale by iterating a covariance matrix and the risk
        # by the corresponding exponential CDF.
        def variance(m,t):
            c = m.constants()
            A = np.array([[1,c["C"]],[1,0]])
            S = np.zeros((2,2))
            for _ in range(t):
                S = A@S@A.T+np.diag([c["D"],0.])
            return S[0,0]
        for t in (8,16):
            for m in (model(),replace(model(),delta=-.99)):
                a = label_test(m,t)
                x,y = variance(m.as_neutral(),t),variance(m,t)
                self.assertAlmostEqual(a["null_scale"],x)
                self.assertAlmostEqual(a["alt_scale"],y)
                s,u = (np.exp(-a["cut"]/(2*v)) for v in (x,y))
                self.assertAlmostEqual(s/x,u/y)
                self.assertAlmostEqual(a["accuracy"],(1+abs(s-u))/2.)

    def test_occupancy_constants(self):
        # Exact recurrence at a fixed viable total. Also sum over retries
        # independently with the binomial law for a small configuration.
        p,r = 7,5
        for h in (0.,.5,1.):
            tab = np.zeros(r+1)
            for n,w in seats(p,r,4,h):
                tab[n] += w
            alt = np.zeros(r+1)
            for a in range(5):
                for n,w in seats(p,r,a,1.):
                    alt[n] += binom.pmf(a,4,h)*w
            np.testing.assert_allclose(tab,alt)
            eta = Blind(h)
            z = .75
            var,bias = allocation_noise(eta,z)
            # Condition on first count. Use binomial empty-site moments;
            # extrapolate from K and 2K with no simulation.
            def values(K):
                pool = round(z*K)
                E = E2 = 0.
                for first,w in seats(K,K,pool,1.):
                    e = (1-h/K)**(pool-first)
                    pair = (1-2*h/K)**(pool-first)
                    q = K-first
                    E += w*q*e
                    E2 += w*(q*e+q*(q-1)*pair)
                return np.array([(E2-E*E)/K,K-E-K*eta.cover(z)])
            np.testing.assert_allclose(2*values(640)-values(320),[var,bias],atol=3.e-6)

    def test_tiny(self):
        m = Audience(Convention(4,.88,.32,.75,.83,0.,0.),2,.54,-.78,Blind(.65))
        x,w,K = [2,1],[1,3],5
        p = tiny(m,K,x,w)
        self.assertAlmostEqual(sum(p.values()),1.)
        n = 100000
        a,z = simulate(np.random.default_rng(1),m,K,n,[1],current=x,previous=w,scores=False)
        counts = Counter(zip(a["viable"][:,0],a["first"][:,0],*z[:,0].T))
        self.assertFalse(set(counts)-p.keys())
        tv = sum(abs(counts[b]/n-v) for b,v in p.items())/2
        self.assertLess(tv,.018)
        self.assertLess(max(abs(counts[b]/n-v)/sqrt(max(v,1/n)/n) for b,v in p.items()),5.5)
        n0 = np.array(x)/K
        target = n0@(m.a+m.b*m.access@(np.array(w)/K))
        self.assertLess(abs(a["viable"].mean()/K-target),.004)

    def test_observation(self):
        for c in (z for z in cases()[1] if z.n==8192 and z.K==1024):
            for neutral in (False,True):
                m = c.model
                rule = m.as_neutral() if neutral else m
                T = 38
                K = c.K
                data,z = simulate(np.random.default_rng(17),rule,K,1,range(1,T+1),observer=m)
                a = {k:v[0] for k,v in data.items()}
                counts = np.vstack([m.initial(K)]*2+[z[0]])
                diffs = (counts-counts.mean(1,keepdims=True))/sqrt(K)
                lag = (diffs[1:-1]*diffs[:-2]).sum(-1)
                np.testing.assert_allclose(a["lag"],lag,atol=1.e-13)
                np.testing.assert_allclose(a["mean_lag"],np.cumsum(lag)/np.arange(1,T+1),atol=1.e-13)
                np.testing.assert_allclose(a["contrast"],(diffs[2:]**2).sum(-1),atol=1.e-13)
                pop = counts.sum(1)
                np.testing.assert_array_equal(a["previous"],pop[:-2])
                np.testing.assert_array_equal(a["current"],pop[1:-1])
                np.testing.assert_array_equal(a["winners"],a["first"]+a["second"])
                v,u,b = np.array([m.centre(i/K,j/K,K) for i,j in zip(pop[1:],pop)])[:T].T
                for key,x,s in (("ticket",a["viable"]-v,"V"),("raw",pop[2:]-u,"U"),
                                ("people",pop[2:]-b,"U")):
                    r = m.constants().get("r",1.)
                    w = r**(2*np.arange(T))
                    y = np.cumsum(w*x)/np.sqrt(np.cumsum(w*w)*K*m.constants()[s])
                    np.testing.assert_allclose(a[key],y,atol=1.e-11)

    def test_empty_and_errors(self):
        r = np.random.default_rng(14)
        m = model()
        a,z = simulate(r,m,512,12,[1,2,10],current=[0,0,0])
        self.assertFalse(z.any())
        self.assertFalse(a["people"].any())
        for t in ([],[0],[4,4],[1.,2.],[-1,4]):
            with self.assertRaises(ValueError):
                simulate(r,m,512,1,t)
        with self.assertRaises(ValueError):
            simulate(r,m,512,1,[1],current=[512,0,1])
        with self.assertRaises(ValueError):
            simulate(r,m,512,1,[1],observer=replace(m,delta=.35))
        q = explicit(r,m,96,[3,20,8],[19,15,30],7)
        self.assertEqual(q[-1]["counts"].sum(),q[-1]["winners"])
