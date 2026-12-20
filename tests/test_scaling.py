import math
import shutil
import unittest

import numpy as np

from experiments.renewal import Kernels
from experiments.scaling import designs, describe, exponent, founder_mean
from genesis.finite import CountChain
from genesis.lifetime import mean_time
from genesis.records import Rule


class TestScaling(unittest.TestCase):
    def test_controls(self):
        ps={d.name:describe(d) for d in designs()}
        self.assertAlmostEqual(ps["external"]["growth"],ps["equal_growth"]["growth"])
        self.assertAlmostEqual(ps["external"]["mean_accuracy"],ps["equal_accuracy"]["mean_accuracy"])
        for p in ps.values():
            if p["regime"]=="critical":
                self.assertAlmostEqual(p["y_bad"],1.)
            if p["regime"]=="polynomial":
                a,b=p["p_gg"],p["p_bb"]
                y=np.array([p["y_good"],p["y_bad"]])
                mat=np.array([[a,1-a],[1-b,b]])
                power=p["predicted_power"]
                self.assertGreater(power,0.)
                ev=np.linalg.eigvals(np.diag(y**(-power))@mat)
                self.assertAlmostEqual(max(abs(ev)),1.,places=10)

    def test_known_root(self):
        # y is two with probability 2/3 and 1/2 otherwise.
        self.assertAlmostEqual(exponent(np.array([2.,.5]),np.array([[2/3,1/3]]*2)),1.)

    @unittest.skipUnless(shutil.which("c++"),"C++17 compiler required for fast count calculation")
    def test_independent_count_kernel(self):
        params=[(Rule(write=w),x) for w in ("output","external","uniform") for x in (0.,.27,1.)]
        kernels=Kernels()
        for k in [1,2,5,18,43]:
            for (r,x),fast in zip(params,kernels.build(k,params,0.)):
                count=CountChain(r,k)
                slow=count.transition(x)
                np.testing.assert_allclose(fast.active,slow.active,atol=2.e-14,rtol=1.e-11)
                np.testing.assert_allclose(fast.death,slow.death,atol=2.e-14,rtol=1.e-11)
                m=mean_time(fast)
                self.assertAlmostEqual(founder_mean(k,r,m)/(1+count.initial.active[0]@m),1.)


if __name__=="__main__":
    unittest.main()
