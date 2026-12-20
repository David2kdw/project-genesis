import unittest
from itertools import product
from math import log

import numpy as np
from scipy.special import softmax

from genesis.clock import exponent,isolated,optimize,short
from genesis.contacts import contacts,graph,timing,reference,subset_loss,transfer,geometric_set
from genesis.reserve import Cycle,renyi,tilt
from genesis.thermal import (action,expansion,fisher,interpolate,operating_point,
                             optimum,scan)


class ScheduleTests(unittest.TestCase):
    def test_fisher(self):
        a=[.55,.31,.14]
        b=[.1,.2,.7]
        path=interpolate(a,b,12)
        dist=fisher(a,b)
        self.assertAlmostEqual(dist,2*np.arccos(np.sqrt(a)@np.sqrt(b)))
        for x,y in zip(path,path[1:]):
            self.assertAlmostEqual(12*fisher(x,y),dist)

    def test_gradient(self):
        rng=np.random.default_rng(986)
        q=rng.normal(size=(7,4))
        for z in (0.,1.e-11,.5,2.):
            cost,g=action(softmax(q,axis=1),z)
            self.assertGreater(cost,0)
            for j,k in product(range(1,6),range(3)):
                e=np.zeros_like(q)
                e[j,k]=1.e-5
                a,b=[action(softmax(q+t*e,axis=1),z)[0] for t in (-1,1)]
                self.assertAlmostEqual((b-a)/2.e-5,g[j-1,k],places=8)

    def test_optimum(self):
        p=[.96,.015,.015,.01]
        for z in (0.,.5,2.):
            prev=0
            for n in (1,5,13,129):
                s=optimum(p,n,z)
                ratio=s.path[:,0]/s.path[:,1]
                self.assertTrue(np.all(np.diff(ratio)<0))
                np.testing.assert_allclose(s.path[:,1],s.path[:,2],atol=2.e-11)
                self.assertGreater(s.work,prev)
                self.assertAlmostEqual(s.cycle(.05).value(z)+.05,s.work,places=12)
                prev=s.work
                self.assertLess(np.max(abs(action(s.path,z)[1])),3.e-12)

    def test_weak_perturbation_and_multistart(self):
        p=[.52,.26,.22]
        for z in (0.,.3):
            a=optimum(p,10,z)
            b=optimum(p,10,z+1.e-10,initial=np.full((10,3),1/3))
            np.testing.assert_allclose(a.path,b.path,atol=1.e-9)
        p=[.25]*4
        for z in (0.,3.):
            self.assertAlmostEqual(optimum(p,9,z).work,0.)
            self.assertEqual(expansion(p,z),(0.,0.))

    def test_geometry(self):
        p=[.97,.01,.01,.01]
        z0=log(97)/(2*log(3))-1
        for z,sign in ((0.,-1),(z0,0),(z0+.2,1)):
            lead,second=expansion(p,z)
            if sign==0:
                self.assertAlmostEqual(second,0)
            else:
                self.assertEqual(np.sign(second),sign)
            m=256
            value=optimum(p,m-1,z).loss
            self.assertLess(abs(m*(m*value-lead)-second),.003)
            q=tilt(p,1/(1+z))[0]
            self.assertAlmostEqual(second,-lead*(1+2*z)*log(.25*.75/(q*(1-q)))/6)

    def test_operating(self):
        p=[.9,.1]
        i=renyi(p,1.)
        rows=scan(p,.5*i,.01*i)
        self.assertEqual([max(rows,key=lambda r:getattr(r,x)).mean.contacts
                          for x in ('net','power','rate')],[10,3,8])
        best=max(rows,key=lambda r:r.rate)
        self.assertAlmostEqual(best.exponent.cycle(best.load).exponent,best.rate)
        self.assertIsNone(operating_point(p,3,.5).exponent)
        with self.assertRaises(ArithmeticError):
            scan(p,.5*i,.01*i,max_contacts=2)


class ResetTests(unittest.TestCase):
    def test_timings(self):
        for waits in ([0.],[0.,.15,4.,1.,0.],[np.inf]*7,[1.,3.,1.]):
            t,k=timing(waits)
            w=graph(waits)
            err=(w*(t[None,:]-t[:,None])**2).sum()
            self.assertAlmostEqual(err,1/k)
            lap=np.diag(w.sum(0)+w.sum(1))-w-w.T
            np.testing.assert_allclose(lap@t,np.r_[-1/k,np.zeros(len(waits)),1/k],atol=1.e-13)

    def test_subsets(self):
        p=[.6,.35,.05]
        for z in (0.,.5,2.):
            t=[.05,1.3,.95,0.,np.inf]
            levels=reference(p,t,z)
            f=renyi(p,1/(1+z))
            v=transfer(p,levels,t,z)
            u=subset_loss(p,levels,t,z)
            lower,geom,k=geometric_set(p,levels,t,z)
            self.assertAlmostEqual(f-v,u)
            self.assertLessEqual(lower,u+1.e-13)
            self.assertLessEqual(geom,lower+1.e-13)
            self.assertAlmostEqual(transfer(p,levels,[0.]*5,z),0)
            full=Cycle.finite(p,levels,.01)
            self.assertAlmostEqual(transfer(p,levels,[np.inf]*5,z),full.value(z)+.01)

    def test_invalid(self):
        for t in ([],[-1.],[np.nan]):
            with self.assertRaises(ValueError):
                contacts(t)
        with self.assertRaises(ValueError):
            transfer([.5,.5],[[0.,1.]],[1.])
        with self.assertRaises(ValueError):
            action([[.6,.4],[.2,.5]])
        with self.assertRaises(ValueError):
            optimum([.6,.4],5,-1.)
        with self.assertRaises(ValueError):
            optimum([.6,.4],5,initial=np.array([.5,.5]))


class ClockTests(unittest.TestCase):
    def test_short_time(self):
        for d,p,z in product((2,4),(.65,.91),(0.,.5,2.)):
            slope,x=short(p,1/d,z)
            s=optimum([p]+[(1-p)/(d-1)]*(d-1),1,z)
            self.assertAlmostEqual(x,s.path[1,0],places=10)
            self.assertAlmostEqual(slope,-np.expm1(-z*s.work)/z if z else s.work)
            self.assertEqual(optimize(p,1/d,slope,z).duration,0.)

    def test_continuous_return(self):
        p,q=.9,.5
        for z in (0.,1.e-9,.5,2.):
            e=optimize(p,q,.01,z)
            self.assertTrue(q<e.final<e.initial<p)
            self.assertGreater(e.net,isolated(p,q,.01,z)[0])
            a,t=e.steps(256)
            self.assertAlmostEqual(t.sum(),e.duration)
            v=transfer([p,1-p],np.stack([a,1-a],axis=1),t,z)
            self.assertTrue(0<e.work-v<1.e-5)

    def test_exponents(self):
        p,q=.9,.5
        cost=.5*renyi([p,1-p],1.)
        fee=.01*short(p,q)[0]
        z=exponent(p,q,cost,fee)
        self.assertGreater(z,0.)
        self.assertAlmostEqual(optimize(p,q,fee,z).net,cost)
        self.assertEqual(exponent(p,q,cost,10*fee),0.)
        with self.assertRaises(ValueError):
            optimize(p,q,0.)
