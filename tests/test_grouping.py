import unittest

import numpy as np

from genesis.connectivity import connectivity, grouped
from genesis.grouping import Partition


def line(x):
    return np.column_stack([x,np.zeros((len(x),2))])


class TestGroups(unittest.TestCase):
    def test_random(self):
        rng = np.random.default_rng(4107)
        for n in (2,7,15,50):
            for _ in range(30):
                p = rng.normal(size=(n,3))
                link = rng.uniform(.05,2.5)
                g = Partition.build(p,link)
                bounds = g.bounds()
                truth = connectivity(p,[link])
                for value,a,b in zip([truth.r50,truth.r90],bounds["lower"],bounds["upper"]):
                    self.assertLessEqual(a-1e-12,value)
                    self.assertLessEqual(value,b+1e-12)

    def test_weights(self):
        p = line([0.,1.,2.,20.,20.,20.,80.,80.,80.])
        part = Partition.build(p,.1)
        b = part.bounds()
        self.assertEqual(b["lower"][0],18.)
        self.assertEqual(b["upper"][0],18.)
        self.assertEqual(connectivity(p,[]).r50,18.)
        self.assertEqual(connectivity(grouped(p,.1),[]).r50,1.)
        # Even with weights, centroids alone need not preserve the answer.
        q = line([0.,.1,1.,1.1,10.,10.1])
        part = Partition.build(q,.12)
        b = part.bounds()
        self.assertAlmostEqual(connectivity(q,[]).r50,.9)
        self.assertAlmostEqual(b["centroid"][0],1.)
        self.assertAlmostEqual(b["lower"][0],.9)

    def test_conditional_null(self):
        # Two independent points on the unit sphere have uniform squared
        # distance on [0,4]. Condition that two groups remain separated.
        p = line([-1.,1.])
        part = Partition.build(p,np.sqrt(2.))
        rng = np.random.default_rng(261244)
        x,proposals = [],0
        for _ in range(4096):
            q,tries,collisions = part.rotate(rng)
            self.assertEqual(tries,collisions+1)
            proposals += tries
            d2 = ((q[0]-q[1])**2).sum()
            self.assertGreater(d2,2.)
            x.append(d2)
        self.assertAlmostEqual(np.mean(x),3.,delta=5./np.sqrt(3.*len(x)))
        self.assertLess(abs(proposals-2*len(x)),5*np.sqrt(2.*len(x)))
        self.assertLess(abs(np.mean(np.asarray(x)<=2.5)-.25),5*np.sqrt(.1875/len(x)))
        with self.assertRaises(RuntimeError):
            part.rotate(rng,max_proposals=0)


if __name__=="__main__":
    unittest.main()
