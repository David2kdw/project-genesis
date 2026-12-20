import unittest

import numpy as np
from scipy.integrate import quad, solve_ivp

from experiments.exchange import samples, step_check
from genesis.exchange import Competition, scaled_slope, rapid


class DiffusionTest(unittest.TestCase):
    def test_slopes(self):
        grid = np.exp2(np.arange(-60.,61.5,1.5))
        value = scaled_slope(grid)
        self.assertTrue(np.all((value>=0) & (value<=1)))
        for q in (3.,22.,511.99,512.,2300.,1.e8):
            answer = quad(lambda s: np.exp(-s)/(1+s/q),0,np.inf,epsabs=1.e-13,epsrel=1.e-13)[0]
            self.assertAlmostEqual(float(scaled_slope(q)),answer,places=13)
        m = Competition.limit(.3)
        z = step_check(np.random.default_rng(9),m,(0.,.9),32117,.53)
        target = scaled_slope(np.exp2(-60.+120.*np.arange(len(z))/len(z)))
        np.testing.assert_allclose(target,z[:,4],rtol=3.e-7,atol=2.e-15)

    def test_split_drift(self):
        m = Competition.limit(.32)
        rng = np.random.default_rng(36)
        for pair in [(5.,1.),(.25,.25),(.1,3.),(0.,5.)]:
            errors=[]
            for dt in (.1,.05,.025):
                z = step_check(rng,m,pair,1,dt)[0,:2]
                ans = solve_ivp(lambda t,y:m.drift(y),(0,dt/2),pair,
                                method="DOP853",rtol=1.e-13,atol=1.e-14).y[:,-1]
                errors.append(np.linalg.norm(z-ans))
            if errors[0]>1.e-12:
                self.assertTrue(6.9<errors[0]/errors[1]<8.2)
                self.assertTrue(7.4<errors[1]/errors[2]<8.2)
            else:
                self.assertLess(max(errors),1.e-12)

    def test_branch_moments_and_zero_atom(self):
        m = Competition.limit(.06)
        dt = .35
        z = step_check(np.random.default_rng(8121),m,(.17,.043),140000,dt)
        scale = m.v*dt
        for i in range(2):
            y = z[0,i]
            draw = z[:,i+2]
            self.assertLess(abs(draw.mean()-y),4*np.sqrt(scale*y/len(draw)))
            self.assertAlmostEqual(draw.var()/(scale*y),1.,delta=.04)
            atom = np.exp(-2*y/scale)
            self.assertLess(abs((draw==0).mean()-atom),4*np.sqrt(atom*(1-atom)/len(draw)))
        self.assertLess(abs(np.corrcoef(z[:,2:4].T)[0,1]),.01)

    def test_scalar_and_grid_alignment(self):
        m = Competition.limit(0.)
        self.assertAlmostEqual(m.scalar(single=True),32.046671866,places=7)
        self.assertAlmostEqual(m.scalar(),14.70263960,places=7)
        self.assertAlmostEqual(rapid("fair"),.54724888534,places=10)
        self.assertAlmostEqual(rapid("aligned"),1.881396574,places=7)
        rng = np.random.default_rng(321)
        for b,e,pair in ((0.,4.,(.23,.35)),(m.b,0.,(1.,0.))):
            model = Competition(m.c,b,m.v,e)
            u,x = samples(rng,model,pair,4096,.04,checks=[.25,3.,10.,20.])
            target = model.scalar(sum(pair), single=b>0)
            self.assertLess(abs(u[:,2].mean()-target),4*u[:,2].std()/np.sqrt(len(u)))
            d = u[:,2]-model.scalar(sum(pair))-u[:,3]
            self.assertLess(abs(d.mean()),4*d.std()/np.sqrt(len(d)))
            self.assertTrue(np.all((u[:,1]-u[:,0])<=.040000001))
            if e==0:
                self.assertEqual(x[:,:,1].max(),0.)
            if b==0:
                self.assertEqual(u[:,3].max(),0.)

    def test_limits(self):
        m = Competition.limit(.8)
        for name in ("fair","aligned"):
            p,n,acc = m.entrance(name,1.e-6)
            self.assertAlmostEqual(n if name=="aligned" else p-n,
                                   .4/(m.c+m.b) if name=="aligned" else 0., places=5)
            self.assertTrue(acc>=0.)
        self.assertEqual(m.excess(0.,0.),0.)
        self.assertRaises(ValueError,Competition,1.,2.,1.,.4)
        self.assertRaises(ValueError,m.entrance,"opposed",.01)
        with self.assertRaises(ValueError):
            samples(np.random.default_rng(),m,(0.,0.),2,.01)
