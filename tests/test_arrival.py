import itertools
import unittest
from dataclasses import replace

import numpy as np

from genesis.arrival import Forward
from genesis.geometry import Sites,Disk
from genesis.profiles import Profile
from genesis.space import Dynamics,simulate


class ForwardObservation(unittest.TestCase):
    def test_ties_and_preference(self):
        s = Sites([[10,0,0]])
        d = Dynamics(100,0.,0.,.5,10.,1,30,1,((0,0),(11,0),(22,0)))
        h = simulate(s,d,(Profile.from_dict({"duration":10.}),),0)
        a = Forward(h)
        for t in range(100):
            for cut in (9.,10.,11.,None):
                r = a.snapshot(t,cut)
                self.assertEqual(r.values,h.snapshot(t,limit=cut))
                partition = r.partition(h)
                self.assertEqual(sum(partition[k] for k in ("empty","same","successor","other")),len(r.visible))
        at_12 = a.snapshot(12.)
        self.assertEqual(at_12.partition(h)["other"],1)
        self.assertEqual(at_12.partition(h)["ongoing"],0)
        at_23 = a.snapshot(23.)
        self.assertEqual(at_23.visible,{0:1})
        self.assertEqual(at_23.relics,{0:0})
        self.assertEqual(a.snapshot(44.).relics,{0:2})

    def test_moving(self):
        p = (Profile(4,(),((1.,2.),)),Profile(12,((2.,6.),(8.,9.)),((0.,.5),(5.,8.))),
             Profile(5,((1.,5.),),()))
        d = Dynamics(90,.04,.35,.6,5,7,14,0.)
        for seed in (34,54):
            s = Disk(100,10,4,1,.15).generate(seed)
            h = simulate(s,d,p,seed)
            origin = np.array([3.,4.,5.])
            f = Forward(h,origin)
            for t,radius in itertools.product((0.,8.,41.,88.25,90.),(None,.5,5.,15.)):
                x = f.snapshot(t,radius)
                self.assertEqual(x.values,h.snapshot(t,origin,radius))
                self.assertEqual(x.partition(h)["empty"],len(x.visible.keys()-x.active.keys()))

    def test_empty_and_no_delay(self):
        s = Sites([[10,0,0]])
        d = Dynamics(50,0.,0.,.4,10,2,3)
        p = (Profile(5,(),()),)
        h = simulate(s,d,p,1)
        self.assertEqual(Forward(h).snapshot(10.).values,h.snapshot(10.))
        h = simulate(s,replace(d,anchors=((1,0),)),(Profile.from_dict({"duration":10}),),1)
        self.assertEqual(Forward(h).snapshot(5.).signals,{})
        self.assertEqual(Forward(h,delay=False).snapshot(5.).signals,{0:0})
        self.assertEqual(Forward(h,delay=False).snapshot(5.,9.).signals,{})
        self.assertEqual(Forward(h,delay=False).snapshot(12.).relics,{0:0})


if __name__=="__main__":
    unittest.main()
