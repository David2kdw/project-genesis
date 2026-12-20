import unittest

from genesis.arrival import Forward
from genesis.continuity import classify
from genesis.geometry import Sites
from genesis.profiles import Profile
from genesis.space import Dynamics,simulate


class ContinuityTests(unittest.TestCase):
    def history(self,blocked):
        # The root expires before any of its launches can arrive.
        loc = Sites([[0,0,0],[8,0,0]])
        anchors = ((0,0),(10,1)) if blocked else ((0,0),)
        d = Dynamics(40,0.,10.,.5,10.,1,0.,25.,anchors)
        return simulate(loc,d,(Profile(2.,((0.,1.),),((0.,1.),)),),9)

    def test_resume(self):
        h = self.history(False)
        fwd = Forward(h)
        status = lambda t:classify(h,fwd.snapshot(t))[0]
        self.assertEqual(status(1.).status,"active")
        self.assertEqual(status(2.).status,"return")
        self.assertTrue(status(12.).viable)
        self.assertEqual(status(17.).status,"active")
        self.assertGreater(status(17.).started,1)
        with self.assertRaisesRegex(ValueError,"extend"):
            status(24.)

    def test_failed(self):
        h = self.history(True)
        fwd = Forward(h)
        x = classify(h,fwd.snapshot(8.))[0]
        self.assertEqual(x.status,"failed")
        self.assertFalse(x.viable)
        self.assertGreater(x.pending,0)
        x = classify(h,fwd.snapshot(19.))[0]
        self.assertEqual(x.status,"ended")
        self.assertEqual(x.pending,0)
