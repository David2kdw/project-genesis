import unittest
from itertools import combinations
from math import exp

from genesis.survey import cadence_all, iid_upper, invert_null, joint_bounds, schedule_value, zero


class TestSurvey(unittest.TestCase):
    def test_inversion(self):
        for n in (1,30,1000):
            for efficiency in (0,.003,.9,1):
                expected = iid_upper(n,efficiency)
                found = invert_null(lambda x:zero([(n,efficiency)],x))
                self.assertAlmostEqual(found,expected,12)
                if found<1:
                    self.assertAlmostEqual(zero([(n,efficiency)],found),.05,11)
        self.assertEqual(zero([(1,1.),(2,.4)],1.),0.)

    def test_single_visit(self):
        for duty in [0.,.05,.5,.99,1.]:
            q = cadence_all(duty,1,k=1)
            self.assertAlmostEqual(q["full"],duty*exp(-5*(1-duty)))
            self.assertAlmostEqual(q["midpoint"],duty)
            self.assertAlmostEqual(q["any_part"],1-(1-duty)*exp(-5*duty))

    def test_conditional_by_inclusion_exclusion(self):
        # Direct joint probability of being off in a subset of the visits.
        for d in (.01,.2,.9):
            for tau in (.05,1,10,1000):
                for k in range(1,6):
                    never_missed = 1.
                    for size in range(1,k+1):
                        for sub in combinations(range(k),size):
                            missed = (1-d)*exp(-d*size*5/tau)
                            for a,b in zip(sub,sub[1:]):
                                missed *= 1-d+d*exp(-((b-a)*10-5)/tau)
                            never_missed += (-1)**size*missed
                    q = cadence_all(d,tau,k=k)
                    self.assertAlmostEqual(q["any_part"],never_missed,12)
                    self.assertLessEqual(q["full"],q["midpoint"]+1e-13)
                    self.assertLessEqual(q["midpoint"],q["any_part"]+1e-13)
                    lo,hi = joint_bounds(d,k)
                    self.assertLessEqual(lo,q["midpoint"]+1e-13)
                    self.assertLessEqual(q["midpoint"],hi+1e-13)

    def test_cyclic_phase(self):
        for slots in (3,6,9):
            for lit in range(slots+1):
                q = [sum(all((i-p)%slots<lit for i in triple)
                         for p in range(slots))/slots
                     for triple in combinations(range(slots),3)]
                self.assertAlmostEqual(sum(q)/len(q),schedule_value(slots,lit,3))
                self.assertAlmostEqual(min(q),joint_bounds(lit/slots)[0])

    def test_invalid(self):
        for fail in [lambda:iid_upper(0,.3),lambda:iid_upper(5,2),
                     lambda:invert_null(lambda f:f),lambda:cadence_all(.3,0),
                     lambda:cadence_all(.3,1,11,10),lambda:joint_bounds(-1),
                     lambda:schedule_value(4,-1,1),lambda:schedule_value(5,5,6)]:
            with self.assertRaises(ValueError):
                fail()
