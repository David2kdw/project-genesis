"""Independent checks on geometry, using generated positions only."""
import math
import unittest

import numpy as np
from scipy.spatial.distance import cdist

from experiments import cns5
from genesis.connectivity import connectivity, grouped


def brute(points):
    """Small dense oracle using transitive closure instead of trees."""
    n = len(points)
    d = cdist(points,points)
    h = d.copy()
    for k in range(n):
        h = np.minimum(h, np.maximum(h[:,k,None], h[None,k,:]))
    np.fill_diagonal(d,np.inf)
    grid = np.r_[0.,np.unique(d[np.isfinite(d)]),np.linspace(.1,4.,17)]
    counts = (h[:,:,None] <= grid[None,None,:]).sum(axis=1)
    return grid,counts,np.min(d,axis=1)


class ComponentTests(unittest.TestCase):
    def test_closure(self):
        rng = np.random.default_rng(118)
        for n in (2,3,5,9,17,33):
            for rep in range(5):
                pts = rng.integers(0,5,size=(n,3)).astype(float)
                if rep == 0:
                    pts *= 0
                g,c,d = brute(pts)
                a = connectivity(pts, g)
                np.testing.assert_array_equal(a.nearest,d)
                np.testing.assert_array_equal(a.largest,c.max(axis=0)/n)
                np.testing.assert_array_equal(a.accessible,c.sum(axis=0)/n**2)
                self.assertEqual(a.r50,min(g[c.max(axis=0)*2>=n]))
                self.assertEqual(a.r90,min(g[c.max(axis=0)*10>=9*n]))

    def test_search_growth(self):
        x = np.r_[np.zeros(30),np.ones(10),np.full(10,100)]
        p = np.column_stack([x,x*0,x*0])
        a = connectivity(p,[0,.1,1.])
        self.assertEqual((a.r50,a.r90),(0.,99.))
        np.testing.assert_allclose(a.largest,[.6,.6,.8])
        np.testing.assert_array_equal(grouped(p,1.)[:,0],[.25,100.])
        with self.assertRaises(ValueError):
            connectivity(p,[100.],max_edges=3)

    def test_invalid(self):
        for bad in ([1,2], [[1,2,3]], [[0,1,2],[np.nan,1,2]]):
            with self.assertRaises(ValueError):
                connectivity(bad,[])
        for grid in (3.,[0.,np.nan],[1.,-1.]):
            with self.assertRaises(ValueError):
                connectivity(np.ones((2,3)),grid)


class CatalogueTests(unittest.TestCase):
    @staticmethod
    def sample():
        return ("#Name: "+cns5.TABLE+"\n"+"\t".join(cns5.FIELDS)+"\n"
                + "\t".join(cns5.UNITS)+"\n"+"\t".join("-"*k for k in range(1,12))+"\n"
                + "121\t \t0\t0\t0\t2000\t50\t.2\t1000\t50\t\n"
                + "0\t \t0\t \t \t \t \t \t \t \t \n"
                + "19\t3\t1\t90\t0\t1999\t100\t1\t0\t0\t10\n").encode()

    def test_epochs(self):
        a, digest = cns5.decode(self.sample())
        np.testing.assert_array_equal(a[:,0],[0,19,121])
        p = cns5.coordinates(a[1:])
        q = cns5.coordinates(a[1:],2001.)
        np.testing.assert_allclose(p,[[0.,10.,0.],[20.,0.,0.]],atol=1e-14)
        self.assertAlmostEqual(q[0,1]-10., 20*1.022712165e-6, 12)
        np.testing.assert_allclose((q-p)[1],[0.,20.*math.pi/648000,math.pi/648000])
        self.assertEqual(len(digest),64)
        with self.assertRaises(ValueError):
            cns5.verify(self.sample())

    def test_bad_table(self):
        for pair in ((b"RAJ2000",b"RAdeg"),(b"mas/yr",b"deg/yr"),(b"50\t.2",b"-1\t.2"),
                     (b"121\t",b"19\t"),(b"0\t0\t2000",b"0\t \t2000")):
            with self.assertRaises(ValueError):
                cns5.decode(self.sample().replace(*pair))


if __name__ == "__main__":
    unittest.main()
