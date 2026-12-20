import unittest

import numpy as np

from experiments.assembly import as_dict, simulate
from genesis.assembly import Scheme
from genesis.assembly_trace import history


class ExtendedCensusTest(unittest.TestCase):
    def test_stop_remaining_losses(self):
        rule = Scheme(writer=.8,reader=.7,loss=.18)
        z = history(rule,64,201,30,freeze_at=1)
        t = z["freeze_round"]
        self.assertIsNotNone(t)
        self.assertTrue(all(o["time"]<=t for o in z["origins"]))
        self.assertTrue(all(c["acquisition_open"]==(c["time"]<t) for c in z["census"]))
        y = history(rule,64,201,30)
        for i in range(t):
            self.assertEqual(y["census"][i],z["census"][i])

    def test_first_trigger_and_labels(self):
        p = Scheme(writer=.67,reader=.52,loss=.16,local=.74)
        for freeze in (False,True):
            y = simulate(np.random.default_rng(802),p,100,512,35,thresholds=[3,8],
                         times=[2,10,17,28],halt=False,extra=True,freeze=freeze)
            q = as_dict(y)
            late = q["later_origins"]
            self.assertTrue((late<=q["origins"]).all())
            self.assertEqual(late[:,0].sum(),0.)
            self.assertTrue((q["later_age4"]<=q["later_age32"]).all())
            np.testing.assert_array_equal(q["later_age64"],late)
            self.assertEqual((q["later_count"]>0).sum(),(late>0).sum())
            check = q["time"]<q["time"][:,:1]
            self.assertFalse(late[check].any())
            self.assertTrue((q["later_largest"]<=q["largest"]).all())
            self.assertTrue((q["later_matched_count"]<=q["aligned"]).all())
            self.assertTrue((q["one_offset"]<=((q["early_offset"]>0)|(q["origins"]==late))).all())
            if freeze:
                self.assertFalse(late.any())
                np.testing.assert_array_equal(q["one_offset"],q["early_offset"]>0)
            else:
                self.assertGreater(late.sum(),100)
            # Requesting fewer columns cannot change simulated draws.
            a = simulate(np.random.default_rng(802),p,100,512,35,thresholds=[3,8],
                         times=[2,10,17,28],halt=False,freeze=freeze)
            np.testing.assert_array_equal(a,y[:,:,:a.shape[2]])

    def test_known_ages(self):
        # Every child of an initial writer adds a reader. No new acquisitions
        # can occur thereafter because all live children have both circuits.
        p = Scheme(writer=0.,reader=8.,reader_law=(1.,0.),local=1.)
        z = as_dict(simulate(np.random.default_rng(80),p,64,32,35,
            thresholds=[1],times=[0,1,4,5,32,33],extra=True,halt=False,
            initial=[[0,0,0,5],[0,-1,0,59]]))
        live = z["later_origins"]
        self.assertGreater(live[:,2].min(),0.)
        np.testing.assert_array_equal(live,z["later_matched_origins"])
        mask = live>0
        np.testing.assert_array_equal(z["later_age4"],live*(z["time"]<=4))
        np.testing.assert_array_equal(z["later_age32"],live*(z["time"]<=32))
        np.testing.assert_array_equal(z["later_oldest"][mask],z["time"][mask]-1)

    def test_reject(self):
        self.assertRaises(ValueError,simulate,np.random.default_rng(80),Scheme(),10,1,1,
                          freeze=True)
