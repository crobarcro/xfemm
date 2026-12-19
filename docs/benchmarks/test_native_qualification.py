"""Run with python3 -B docs/benchmarks/test_native_qualification.py."""
import unittest

import numpy as np

from native_qualification import compare, schedule


class QualificationTests(unittest.TestCase):
    def test_drive(self):
        self.assertEqual(len(schedule(6, "loads")), 6)
        self.assertEqual(len(schedule(1, "loads")), 7)
        self.assertEqual(schedule(1, "loads")[3], (5.25, 1.25, -.625, -.625, -1.25))
        self.assertEqual(len(schedule(1, "positions")), 17)
        self.assertEqual(schedule(6, "positions")[2][0], 5.25)

    def test_compare(self):
        ref = dict(A=1., B=2., C=3., fx=0., fy=0., torque=1.)
        for j in range(3):
            ref.update({f"name{j}": str(j + 1), f"current{j}": j + 1,
                        f"flux{j}": 1., f"voltage{j}": 2.})
        field = np.array([[0., 1.], [0., 0.], [1., 2.]])
        baseline = ([ref], field)
        trial = dict(ref, torque=1.0001)
        compare(([trial], field), baseline)
        compare(([trial], field), ([trial], field))
        self.assertAlmostEqual(trial["torque_error"], .0001)
        for key in ("name0", "current0", "flux1", "voltage2", "fx", "fy", "torque"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                compare(([dict(ref, **{key: 12})], field), baseline)
        for i in range(3):
            wrong = field.copy()
            wrong[i, 0] += .001
            with self.assertRaises(ValueError):
                compare(([dict(ref)], wrong), baseline)


if __name__ == "__main__":
    unittest.main()
