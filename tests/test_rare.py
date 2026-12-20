import itertools
from math import comb, exp, log2
import unittest

import numpy as np

from experiments import rare,rare_check,rare_kernel,stopping
from genesis.epochs import finite


class Rare(unittest.TestCase):
    def test_count_recursion(self):
        for m,p in ((4,0.),(4,1.),(11,.29),(256,1/64),(2**40,2.**-30)):
            n,w = rare.counts(m,p)
            self.assertAlmostEqual(w.sum(),1.,places=14)
            self.assertAlmostEqual(n@w,m*p,places=11)
            self.assertAlmostEqual((n-m*p)**2@w,m*p*(1-p),places=10)
            if m<100:
                np.testing.assert_allclose(w,[comb(m,j)*p**j*(1-p)**(m-j)
                                                for j in range(m+1)],rtol=1.e-13)
        n,w = rare.counts(None,3.125)
        self.assertAlmostEqual(w[0],exp(-3.125),places=15)
        self.assertAlmostEqual((n*w).sum(),3.125,places=14)

    def test_joint_information_by_enumeration(self):
        m,p,s = 7,.27,.3
        for k in range(1,5):
            scans = {}
            all_messages,partial_messages = {},{}
            all_cond = partial_cond = 0.
            for bits in itertools.product((0,1),repeat=m):
                fresh = tuple(i for i,e in enumerate(bits) if e)
                f = len(fresh)
                prob = p**f*(1-p)**(m-f)
                chosen = fresh[:k]
                scans[chosen] = scans.get(chosen,0.)+prob
                options = tuple(itertools.combinations(fresh,min(k,f)))
                for entry in options:
                    wt = prob/len(options)
                    partial_messages[entry] = partial_messages.get(entry,0.)+wt
                    msg = entry if f>=k else ()
                    all_messages[msg] = all_messages.get(msg,0.)+wt
                partial_cond += prob*log2(len(options))
                if f>=k:
                    all_cond += prob*log2(len(options))
            def h(q):
                return sum(-w*log2(w) for w in q.values())
            actual,blank = rare.index_cost(m,p,k)
            scan,_,_,partial = stopping.partial(m,p,k,s)
            self.assertAlmostEqual(h(scans),scan,places=12)
            self.assertAlmostEqual(h(all_messages)-all_cond,actual,places=12)
            self.assertAlmostEqual(h(partial_messages)-partial_cond,partial,places=12)
            self.assertAlmostEqual(blank,all_messages.get((),0.),places=14)

    def test_exact_oracle_and_upper(self):
        m = 9
        for n in range(m+1):
            mask = np.where(np.arange(m)<n,-1.,1.)
            for s in (.01,.5,5.):
                _,v = finite(np.cos(np.arange(m)),mask,s)
                self.assertAlmostEqual(v,rare.exact_ages(m,n,s),places=13)
                self.assertLessEqual(rare.g(n,s),v+1.e-13)
        for s,k in itertools.product((.01,.5,5.),(1,2,4)):
            row = rare.curve(256,1/64,k,s)
            mu,var = rare_check.moments(256,1/64,s,k,float(row["revealer"]))
            np.testing.assert_allclose(mu[:2],[row["indexed"],row["independent"]],rtol=1.e-13)
            self.assertTrue(np.all(var>0))
            for key in ("indexed","independent","nominal","unmarked_mean"):
                self.assertGreaterEqual(row[key],row["dates"]-1.e-13)

    def test_joint_scan_matches_expected_information(self):
        for m in (256,4096):
            p = m**(-.75)
            for k in (1,2,4):
                target,_ = rare.index_cost(m,p,k)
                j,a,loss,n,_,fixed = stopping.match(m,p,.125,target)
                lo = stopping.partial(m,p,j,.125)
                hi = stopping.partial(m,p,j+1,.125)
                self.assertAlmostEqual((1-a)*lo[0]+a*hi[0],target,places=12)
                self.assertAlmostEqual(n*rare.entropy(p),target,places=12)
                self.assertAlmostEqual((1-a)*lo[2]+a*hi[2],loss)
                self.assertLess(loss,fixed)

    def test_cap_and_saturation(self):
        for lam in (.5,3.,16.):
            for k in (0.,.1,.5,1.,2.,3.,7.,16.,20.):
                ind,joint,full,j,alpha = stopping.poisson_limits(lam,k,1.)
                self.assertGreaterEqual(joint,full-1.e-13)
                self.assertLessEqual(joint,ind+1.e-13)
                if 0<k<lam:
                    self.assertLess(joint,ind)
                    n,w = rare.counts(None,lam)
                    x = np.minimum(n,j)
                    self.assertAlmostEqual(w@(x+alpha*(n>j)),k,places=13)
                elif k>=lam:
                    self.assertAlmostEqual(ind,joint)

    def test_adaptive_chain_and_spectrum(self):
        x,ref = rare_kernel.product_law(5,.25)
        rng = np.random.default_rng(20261220)
        for _ in range(12):
            q = rng.dirichlet(np.full(len(ref),.25))
            base = rare_kernel.relative(q,ref)
            for a in (0.,.2,.5,.95):
                cost,res,left,visits = rare_kernel.tree(q,x,.25,a)
                self.assertAlmostEqual(cost+res,base,places=12)
                self.assertLessEqual(left,visits+1.e-12)
                self.assertLessEqual(left,q@x.sum(axis=1)+1.e-12)
            for c in (.1,1.,3.):
                spec = rare_kernel.spectral(q,5,.25,c)
                self.assertAlmostEqual(rare_kernel.direct(q,x,c)/spec.sum(),1.,places=12)
