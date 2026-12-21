import math
import unittest

import numpy as np

from genesis.centered import completed
from genesis.horizons import first_hits,second_hits
from genesis.randomness import stream
from experiments.visit_sharp import run,key,FAMILIES,TRIALS,choices,original


def direct(family,rng,fraction):
    def responses():
        if rng.random()>=fraction:
            while True:
                yield 0
        if family in ("once","renewal","periodic"):
            if family=="periodic":
                period = math.floor(2/(1-rng.random())-1)
                first = 1+math.floor(period*rng.random())
            else:
                first = math.floor(1/(1-rng.random()))
            while True:
                for _ in range(first-1):
                    yield 0
                if family=="once":
                    yield 1
                    while True:
                        yield 0
                elif family=="renewal":
                    u = 1-rng.random()
                    # Tail probability 2/(k(k+1)), inverted by direct
                    # comparisons instead of the quadratic formula.
                    first = 1
                    while u<=2/((first+1)*(first+2)):
                        first+=1
                else:
                    first = period
                yield 1
        else:
            u = 1-rng.random()
            mass = {"mixed":.01,"mix003":.003,"mix001":.001}.get(family,0.)
            stop = mass>0. and rng.random()<mass
            while True:
                x = rng.random()<u
                yield int(x)
                if x and stop:
                    while True:
                        yield 0

    active = {}
    def bit(i,j):
        if j==1:
            active[i] = responses()
        return next(active[i])
    return bit


def reference(family,method,b,p,n,seed):
    label = key(family,method,b,p)
    a = stream(seed,label,"design")
    z = stream(seed,label,"signals")
    out = []
    mode,k,d = choices(method)
    for _ in range(n):
        probe = direct(family,z,p)
        if mode in ("nested","return"):
            h = original(b)
            q = (first_hits(h.counts,probe) if mode=="nested" else second_hits(b,h.cap,probe))
            r = q.estimate,q.visits,q.fields,0
        else:
            q = completed(b,mode,probe,a,starts=k,waits=d)
            r = q.raw,q.visits,q.completed,q.discarded_visits
        out.append(r)
    return np.array(out)


class VisitSharp(unittest.TestCase):
    def test_native_replay(self):
        for f in FAMILIES:
            for m in TRIALS:
                for b,p,r in ((128,.4,8),(291,.92,5)):
                    with self.subTest(family=f,method=m,budget=b):
                        params = f,m,b,p,r,3451299
                        y = run(*params)
                        x = reference(*params)
                        if m=="nested":
                            y[:,0] = np.minimum(1.,y[:,0])
                        np.testing.assert_allclose(x,y,rtol=2.e-14,atol=2.e-14)

    def test_no_positive(self):
        for m in TRIALS:
            self.assertFalse(run("uniform",m,64,0.,200)[:,0].any())

    def test_first_order_moments(self):
        # Same first law and different repeat laws. Every one of the
        # stationary examples should agree with the clipped-wait identity.
        for f in FAMILIES:
            a = run(f,"nested",128,.4,4096,432138840)
            self.assertLess(abs(a[:,0].mean()-.4*original(128).J/(1+original(128).J)),.014)
            b = run(f,"return",128,.4,4096,19388162)
            if f=="once":
                self.assertGreater(b[:,0].mean(),.94)
            elif f!="mixed":
                self.assertLess(abs(b[:,0].mean()-.4*original(128).cap/(1+original(128).cap)),.016)


if __name__=="__main__":
    unittest.main()
