import unittest

import numpy as np

from genesis.measure import classify,history,ordering,trailing,windows


class TestMeasurements(unittest.TestCase):
    def test_complete_windows(self):
        x=np.arange(30).reshape(10,3)
        for length in (1,3,10,11):
            m=trailing(x,length)
            for i in range(len(x)):
                target=0 if i<length-1 else x[i+1-length:i+1].mean(axis=0)
                np.testing.assert_allclose(m[i],target)

    def test_use_and_reward(self):
        cut=dict(cue_gain=.04,record_effect=.10,record_gain=.02,deep_effect=.025)
        d={name:np.tile([value,value,-value],(8,1)) for name,value in cut.items()}
        d["record_effect"][:,2]*=-1
        d["n"]=np.ones((8,3))
        d["next_n"]=np.ones((8,3))
        d["n"][3]=0
        d["next_n"][2]=0
        a,b=windows(d,2)
        r=classify(a,b,cut)
        for t in (0,2,3,4):
            self.assertFalse(b[t].any())
        self.assertTrue(r["PMBD"][1,0])
        self.assertFalse(r["PMBD"][7,2])
        self.assertTrue(r["H"][7,2])
        self.assertFalse((r["H"]&r["B"]).any())
        self.assertFalse(classify(a,b,cut,2.)["M"].any())

    def test_history(self):
        x=np.array([[0,1,0,1],[1,1,0,0],[0,1,0,0],[1,1,0,0]],dtype=bool)
        active=x.copy()
        active[:,:3]=True
        r=history(x,active)
        np.testing.assert_array_equal(r["first"],[2,1,0,1])
        np.testing.assert_array_equal(r["loss_active"],[1,0,0,0])
        np.testing.assert_array_equal(r["any_loss"],[1,0,0,1])
        np.testing.assert_array_equal(r["recovered"],[1,0,0,0])
        p=np.array([1,0,2,0,2,3]);m=np.array([0,1,1,0,2,4])
        choices=ordering(p,m)
        self.assertEqual(sum(v.sum() for v in choices.values()),6)
        for label in choices:
            self.assertEqual(choices[label].sum(),1)


if __name__=="__main__":
    unittest.main()
