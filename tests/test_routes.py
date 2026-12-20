import itertools
import math
import os
import shutil
import unittest

import numpy as np

from experiments.observer import compile_library,draw,make_graph
from scipy.sparse import csr_matrix
from genesis.near import first_masses,refine,thresholds,binomial_band
from genesis.routes import Exposure,Moments,conditional_band,private_null,upper


def enumerate_maps(n,edges,mode,p):
    """Reachability via transitive closure on every retained graph."""
    pairs = sorted(edges)
    marks = list(range(1,n)) if mode=="sites" else pairs
    if mode=="split":
        marks = pairs+[(j,i) for i,j in pairs]
    probs = [p[x] if mode=="sites" else p[x[0]] for x in marks]
    hist,phi = np.zeros(n),np.zeros(n-1)
    for mask in itertools.product((0,1),repeat=len(marks)):
        opens = set(itertools.compress(marks,mask))
        weight = math.prod(a if b else 1-a for a,b in zip(probs,mask))
        full = np.eye(n,dtype=bool)
        for i,j in pairs:
            if mode=="sites":
                full[i,j]=full[j,i]=(i==0 or i in opens) and j in opens
            elif mode=="bonds":
                full[i,j]=full[j,i]=(i,j) in opens
            else:
                full[i,j] = (i,j) in opens
                full[j,i] = (j,i) in opens
        for i in range(n):
            full |= full[:,i,None] & full[i,None,:]
        reach = full[1:,0]
        hist[reach.sum()] += weight
        phi += weight*reach
    return Exposure(hist),phi


class TestMaps(unittest.TestCase):
    def test_enumeration(self):
        pairs = list(itertools.combinations(range(4),2))
        for mask in itertools.product((0,1),repeat=len(pairs)):
            edges = list(itertools.compress(pairs,mask))
            matrix = np.zeros((4,4))
            for i,j in edges:
                matrix[i,j] = matrix[j,i] = 1.
            g = csr_matrix(matrix)
            d = np.bincount(np.ravel(edges).astype(int),minlength=4)
            for mode in ("sites","bonds","split"):
                p = -np.expm1(-.7/d.clip(min=1)) if mode=="split" else np.full(4,.3)
                e,phi = enumerate_maps(4,edges,mode,p)
                a = math.prod(1-p[j] for i,j in edges if i==0)
                self.assertAlmostEqual(e.probabilities[0],a)
                np.testing.assert_allclose(e.probabilities[:3],first_masses(g,p,mode=="sites"),atol=1e-13)
                self.assertAlmostEqual(e.mean,phi.sum())
                m = Moments(3,e.mean,a)
                for f in (0.,.1,.7,1.):
                    s,r = e.null(f),private_null(f,phi)
                    self.assertGreaterEqual(s+1e-12,r)
                    self.assertGreaterEqual(s+1e-12,m.shared(f)[0])
                    self.assertLessEqual(s,m.shared(f)[1]+1e-12)
                    self.assertGreaterEqual(r+1e-12,m.private(f)[0])
                    self.assertLessEqual(r,m.private(f)[1]+1e-12)
                    self.assertAlmostEqual(e.gate(.4).null(f),.6+.4*s)

    def test_sharpness(self):
        a = .3
        m = Moments(5,1.75,a)
        for f in np.linspace(0.,1.,11):
            lower,upper_b = m.shared(f)
            self.assertAlmostEqual(lower,Exposure([a,0,.35,.35,0,0]).null(f))
            self.assertAlmostEqual(upper_b,Exposure([a,.4375,0,0,0,.2625]).null(f))
            lower,upper_b = m.private(f)
            self.assertAlmostEqual(lower,private_null(f,[.7,.7,.35,0.,0.]))
            self.assertAlmostEqual(upper_b,private_null(f,[.35]*5))

    def test_band(self):
        raw = [500,400,40,60,0]
        band = conditional_band(raw,.5,gamma=.001)
        self.assertAlmostEqual(band.epsilon,math.sqrt(math.log(2000)/1000))
        for f in np.arange(.0,1.01,.05):
            self.assertGreaterEqual(band.small.null(f)+1e-14,band.empirical.null(f))
            self.assertGreaterEqual(band.empirical.null(f)+1e-14,band.large.null(f))
        b = conditional_band([2,0,0,0],.8)
        self.assertIsNone(b.empirical)
        self.assertAlmostEqual(b.small.mean,.2)
        self.assertAlmostEqual(b.large.mean,.6)
        self.assertAlmostEqual(conditional_band([2],1.).empirical.null(.8),1.)
        for raw,a in [([0,0,1],1.),([1,1],0.),([1],.8),([2,-1],.5)]:
            with self.assertRaises(ValueError):
                conditional_band(raw,a)

    def test_tail(self):
        self.assertEqual(list(thresholds(3)),[])
        self.assertEqual(list(thresholds(51)),[*range(3,17),24,32,48])
        lo,hi = binomial_band(12,np.arange(13),.01)
        np.testing.assert_allclose(lo,1.-hi[::-1],atol=1e-15)
        self.assertAlmostEqual(hi[0],1-.005**(1/12))
        for q in np.arange(.001,.999,.009):
            coverage = sum(math.comb(12,k)*q**k*(1-q)**(12-k)
                           for k in range(13) if lo[k]<=q<=hi[k])
            self.assertGreaterEqual(coverage,.99-1e-14)
        rng = np.random.default_rng(2082)
        for v in (3,4,20,1500):
            h = rng.integers(1,9,v+1)
            x = refine(h,[.2,.03,.08])
            for lower,higher in [(x.dkw_long,x.dkw_short),(x.bin_long,x.bin_short)]:
                for f in (.001,.03,.50,.80,1.):
                    self.assertLessEqual(x.long.null(f),lower.null(f)+1e-12)
                    self.assertLessEqual(lower.null(f),x.empirical.null(f)+1e-12)
                    self.assertLessEqual(x.empirical.null(f),higher.null(f)+1e-12)
                    self.assertLessEqual(higher.null(f),x.short.null(f)+1e-12)

    def test_gateway(self):
        for a in (0.,.02,.05,.9):
            for n in (1,3,5000):
                p = Exposure([a]+[0.]*(n-1)+[1.-a])
                u = 1.-((.05-a)/(1.-a))**(1/n) if a<.05 else 1.
                self.assertAlmostEqual(upper(p.null),u)
                v = min(1.,(1.-.05**(1/n))/(1.-a))
                self.assertAlmostEqual(upper(lambda f:private_null(f,[1.-a]*n)),v)

    def test_empty(self):
        self.assertEqual(Moments(0,0,1).shared(.4),(1.,1.))
        self.assertEqual(Moments(1,.25,.75).private(1.),(.75,.75))
        self.assertEqual(upper(Exposure([1.]).null),1.)
        with self.assertRaises(ValueError):
            Moments(1,.8,.3)
        with self.assertRaises(ValueError):
            Exposure([0.,1.2])
        with self.assertRaises(ValueError):
            private_null(.5,[1.3])

    @unittest.skipUnless(shutil.which(os.environ.get("CXX","c++")), "C++ compiler not installed")
    def test_sampler(self):
        lib = compile_library()
        g = make_graph(np.array([[0.],[.75],[1.],[1.6]]),1.)
        pairs = list(zip(*g.nonzero()))
        edges = [(i,j) for i,j in pairs if i<j]
        for mode in ("sites","bonds","split"):
            p = -np.expm1(-.9/np.diff(g.indptr)) if mode=="split" else np.full(4,.45)
            e,_ = enumerate_maps(4,edges,mode,p)
            f = draw(lib,g,p,mode=="sites",882,200000)/200000.
            np.testing.assert_allclose(f,e.probabilities,atol=.005)
            for value in (0.,1.):
                degenerate = draw(lib,g,np.full(4,value),mode=="sites",2,10)
                self.assertEqual(degenerate[int(value)*3],10)


if __name__=="__main__":
    unittest.main()
