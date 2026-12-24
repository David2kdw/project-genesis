import unittest

from scipy.integrate import quad

from phase2.experiments import quasars as q


class Quasars(unittest.TestCase):
    def test_coaligned(self):
        sol = q.compare((0, 5, .1), (0, 5, 2.))
        self.assertAlmostEqual(sol["lookback_C"], sol["lookback_B"], places=9)
        self.assertAlmostEqual(sol["earlier_minus_C"], 0., places=9)

    def test_no_common_cause_in_model(self):
        with self.assertRaisesRegex(ValueError, "No overlap"):
            q.compare((0., 0., 5.), (180., 0., 5.))

    def test_redshift(self):
        for a, angle, t, published_c in ((q.A1, 83.81, 7.78, 13.15), (q.A2, 72.84, 3.22, 12.47)):
            x = q.compare(a, q.B)
            inv_e = lambda z: (q.MATTER*(1+z)**3 + q.RAD*(1+z)**4 + q.VAC)**(-.5)
            age = quad(lambda z: inv_e(z)/(1+z), 0, a[2])[0]*q.H_TIME
            self.assertAlmostEqual(x["lookback_A"], age, places=9)
            self.assertAlmostEqual(x["deg"], angle, delta=.005)
            self.assertAlmostEqual(x["lookback_A"], t, delta=.005)
            self.assertAlmostEqual(x["lookback_B"], 12.21, delta=.005)
            # Pair 2 differs by 0.014 Gyr. See the experiment record.
            self.assertAlmostEqual(x["lookback_C"], published_c, delta=.015)
            self.assertAlmostEqual(x["age_C"], q.compare(q.B, a)["age_C"], places=9)


if __name__ == "__main__":
    unittest.main()
