import itertools
import math
import unittest

from experiments.pairing import matches,shared


class PairingTests(unittest.TestCase):
    def test_common_uniform(self):
        sets = [q for n in range(5) for q in itertools.permutations(range(4),n)]
        for a,b in itertools.product(sets,repeat=2):
            left,right = a or (-1,),b or (-1,)
            u,v = len(left),len(right)
            n = math.lcm(u,v)
            same = sum(left[j*u//n]==right[j*v//n] for j in range(n))
            self.assertAlmostEqual(shared(a,b),same/n)
            d = matches(a,b)
            self.assertTrue(d["rank"]<=d["maximum"]+1.e-12)
            self.assertTrue(d["site_id"]<=d["maximum"]+1.e-12)
            if d["same_set"]:
                self.assertEqual(d["site_id"],1.)

    def test_reverse(self):
        for n in range(1,10):
            a = list(range(n))
            self.assertAlmostEqual(shared(a,a[::-1]),(n%2)/n)
