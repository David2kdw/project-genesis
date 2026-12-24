import unittest
from fractions import Fraction as Q

from phase2.experiments import eclipses as e


class Eclipses(unittest.TestCase):
    def test_dates(self):
        self.assertEqual(sum((31, 29, 31, 30, 31, 30, 16)), e.LU[1])
        self.assertEqual(sum((31, 28, 31, 30)), e.BABYLON[1])
        self.assertEqual(e.days(), 5036)

    def test_first_polynomial(self):
        for table, (start, end, text) in e.FITS.items():
            row = list(map(Q, text.split()))
            self.assertEqual(e.value(table, start), row[0])
            with self.assertRaises(ValueError):
                e.value(table, end)
            for record in (e.LU, e.BABYLON):
                for shift in (-1, 0, 1):
                    y = e.date(record, shift)
                    x = (y-start)/(end-start)
                    explicit = sum(c*x**k for k, c in enumerate(row))
                    self.assertEqual(e.value(table, y), explicit)
                    if record is e.BABYLON:
                        self.assertEqual(explicit < 19950, table == 2020)
                    else:
                        self.assertTrue(20160 < explicit < 21100)
        self.assertTrue(e.value(2020, -694) > 19950)
        self.assertAlmostEqual(float(e.value(2020, -700)), 20050, delta=5)


if __name__ == "__main__":
    unittest.main()
