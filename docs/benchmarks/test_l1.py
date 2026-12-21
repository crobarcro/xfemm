"""Optional offline tests for the L1 analysis (requires NumPy and SciPy)."""
import unittest

import numpy as np

from l1 import classify, factor, interface_nnz, stencils


class SurveyTests(unittest.TestCase):
    def test_ownership(self):
        # Three owners meet only at 0. A global triangle touches 6.
        tri = np.array([[0, 1, 2], [0, 3, 4], [0, 5, 6], [6, 7, 8]])
        flags = np.array([0, 0, 0, 8, 1, 0, 0, 0, 0])
        owner = np.array([0, 1, 2, -1])
        for sign in (-1, 1):
            pairs = np.array([[2, 5, sign]])
            np.testing.assert_array_equal(classify(tri, owner, flags, pairs),
                                          [-1, 0, -1, -1, -1, -1, -1, -1, -1])
            with self.assertRaises(ValueError):
                classify(tri, owner[:-1], flags, pairs)
            with self.assertRaises(ValueError):
                classify(tri, owner, np.r_[flags, 0], pairs)

    def test_constraints(self):
        outside = np.empty((0, 3), int)
        age = np.empty((0, 10), int)
        for sign in (-1, 1):
            # Two 2x2 cliques become a 4x4 graph missing just (0,3) and (3,0).
            nnz = interface_nnz(np.ones(4, bool), [np.array([0, 1]), np.array([2, 3])],
                                outside, age, np.array([[1, 2, sign]]))
            self.assertEqual(nnz, 14)

    def test_age_wrap(self):
        q = np.arange(16).reshape(4, 4)
        rows = stencils(q)
        np.testing.assert_array_equal(rows[0], [8, 0, 1, 5, 9, 10, 2, 3, 7, 11])
        np.testing.assert_array_equal(rows[-1], [4, 8, 9, 13, 5, 6, 10, 11, 15, 7])

    def test_unanchored_and_inverted(self):
        xy = np.array([[0., 0.], [1., 0.], [0., 1.]])
        with self.assertRaisesRegex(ValueError, "floating"):
            factor(xy, np.array([[0, 1, 2]]), np.ones(3, bool))
        with self.assertRaisesRegex(ValueError, "inverted"):
            factor(xy, np.array([[1, 0, 2]]), np.zeros(3, bool))


if __name__ == "__main__":
    unittest.main()
