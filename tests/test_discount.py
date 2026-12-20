import unittest

import numpy as np

from experiments.discount import design,block,RATES
from experiments.saddle import simulate
from genesis.passage_law import discounted_table,passage
from genesis.randomness import stream


class Discount(unittest.TestCase):
    def test_plan(self):
        cfg,cells = design()
        self.assertEqual((len(cells),sum(c.n for c in cells)),(46,47104))
        self.assertEqual(len({c.name() for c in cells}),46)

    def test_same_events(self):
        cfg,cells = design()
        cfg.update(bins=256)
        for case in ("once","partial","again"):
            c = next(c for c in cells if c.K==1000 and c.case==case)
            x,y,z = block((cfg,c,16))
            g = stream(cfg["seed"],"discount",c.name(),"16")
            a,b,d = simulate(g,c.rule,c.service,c.B,c.K,c.init,c.init,c.cut,cfg["block"],
                             lam=c.lam,bins=cfg["bins"])
            np.testing.assert_array_equal(x,a)
            np.testing.assert_array_equal(z,d)
            np.testing.assert_array_equal(y[:,0],b)
            self.assertTrue((y[:,1:].std(0)>0).all())

    def test_integrate_derivative(self):
        for lam in (0.,.5,-1.):
            bins = 8192
            u = np.linspace(-1.,1.,bins+1)
            data = discounted_table(lam,bins)
            # Change of variable x=t/(1-|t|)
            delta = data/((1.-abs(u))**2+u*u)
            # Larger radius makes ±15 interior points, hence an independent tail check.
            targets = passage(lam,[np.inf,0.,-15.,15.],s=RATES,radius=16.)
            for end,q in zip([bins,bins//2,256,bins-256],targets):
                exact = np.array(q.laplace)
                num = 1.+np.trapezoid(delta[:,:end+1],u[:end+1],axis=1)
                np.testing.assert_allclose(num,exact,atol=2.e-7,rtol=0.)
            np.testing.assert_allclose(data[:,0],[-.1,-.5],rtol=1.e-10)
        with self.assertRaises(ValueError):
            discounted_table(0.,s=(1.,-2.))
