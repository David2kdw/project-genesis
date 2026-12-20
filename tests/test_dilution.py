from decimal import Decimal,localcontext
from fractions import Fraction
import itertools
import os
import shutil
import unittest

import numpy as np

from experiments.reach import Graph,Reach,compile_library
from genesis.dilution import Chain,S,_negative_exp,directed_reach


class CounterexampleTests(unittest.TestCase):
    def test_geometry(self):
        for s,e in itertools.product((2,3,4),(.001,.2)):
            g = Chain(s,e)
            x = g.positions()[:,0]
            b,k,l,m = g.dimensions
            for r,side in [(1.,l),(1+e,k-l)]:
                for j in range(b):
                    off = j*(k+2)
                    stop = off+k+1
                    for i in range(off,stop+1):
                        if i==off:
                            expected = list(range(off-int(j>0),off+side+1))
                        elif i==stop:
                            expected = list(range(stop-side,stop+1+int(j+1<b)))
                        else:
                            a = off+int(i>off+side)
                            z = stop-int(i<stop-side)
                            expected = list(range(a,z+1))
                        self.assertEqual(np.flatnonzero(np.abs(x-x[i])<=r).tolist(),expected)

    def test_certified_exp(self):
        with localcontext() as context:
            context.prec = 170
            for j in (0,1,237,2777,318000,319999,321599,321600,500000):
                x = Fraction(j,804)
                lo,hi = _negative_exp(x)
                actual = (-Decimal(x.numerator)/x.denominator).exp()*S
                self.assertLessEqual(lo,actual)
                self.assertLessEqual(actual,hi)
                self.assertLessEqual(hi-lo,10000)

    def test_dilution(self):
        for s in (2,3,7,100):
            g=Chain(s)
            short,long,keep,ignore = (g.contracted(p) for p in ("short","long","preserve","ignore"))
            for row in (short,long,keep,ignore):
                self.assertTrue(Decimal(0)<=Decimal(row["lower"])<=Decimal(row["upper"])<=1)
            self.assertGreater(Decimal(short["lower"]),Decimal(long["upper"]))
            self.assertEqual(short["lower"],ignore["lower"])
            self.assertGreaterEqual(Decimal(keep["upper"]),Decimal(short["upper"]))


@unittest.skipUnless(shutil.which(os.environ.get("CXX","c++")), "C++ compiler not installed")
class ClosureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.library = Reach(compile_library())

    def test_all_four(self):
        edges = list(itertools.permutations(range(4),2))
        graph = Graph.from_arcs(4,edges,np.ones(12),[1])
        for mask in itertools.product((0,1),repeat=12):
            marks = np.where(mask,.5,1.)
            self.assertEqual(int(self.library.solve(graph,marks,[3.])[0,0]),
                             directed_reach(4,itertools.compress(edges,mask)))

    def test_random(self):
        rng = np.random.default_rng(4290)
        for n in (2,7,63,64,65,130):
            edges = rng.integers(0,n,size=(5*n,2))
            d = rng.integers(0,6,size=5*n)
            limits = [0.,1.,5.]
            budgets = [0.,1.,2.,np.inf]
            graph = Graph.from_arcs(n,edges,d,limits)
            order = np.lexsort((edges[:,1],d,edges[:,0]))
            marks = rng.exponential(size=len(edges))
            result = self.library.solve(graph,marks[order],budgets)
            for i,r in enumerate(limits):
                degree = np.bincount(edges[d<=r,0],minlength=n)
                for j,m in enumerate(budgets):
                    keep = (d<=r)&(marks*degree[edges[:,0]]<m)
                    self.assertEqual(result[i,j],directed_reach(n,edges[keep]))

    def test_long_chain(self):
        n = 8192
        edges = np.column_stack((np.arange(n-1),np.arange(1,n)))
        g = Graph.from_arcs(n,edges,np.ones(n-1),[1])
        self.assertEqual(self.library.solve(g,np.ones(n-1),[2])[0,0],n*(n+1)//2)


if __name__=="__main__":
    unittest.main()
