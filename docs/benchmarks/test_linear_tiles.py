"""Run with python3 -B docs/benchmarks/test_linear_tiles.py."""
import unittest

import numpy as np
from scipy import sparse

from linear_tiles import Condensed


class BlockEliminationTests(unittest.TestCase):
    def test_shared_trace_and_repeated_loads(self):
        # Two interiors both incident to row 1, and a retained 2-4 edge.
        a = sparse.csr_matrix([[4., -1., -1., 0., 0.],
                               [-1., 5., 0., -2., 0.],
                               [-1., 0., 4., 0., -1.],
                               [0., -2., 0., 4., -1.],
                               [0., 0., -1., -1., 4.]])
        for owner in [[0, -1, -1, 1, -1], [-1]*5]:
            model = Condensed(a, np.array(owner), panel=1)
            for rhs in [np.arange(5.), np.array([-1., 0., 7., 2., -4.])]:
                original = rhs.copy()
                answer = model.solve(rhs)
                np.testing.assert_allclose(answer, np.linalg.solve(a.toarray(), rhs), atol=1.e-14)
                np.testing.assert_array_equal(rhs, original)

    def test_nonzero_prescribed_and_isolated(self):
        # The prescribed shift has already been made in the full RHS.
        model = Condensed(sparse.diags([1., 3., 1.], format="csr"), np.array([-1, 0, -1]))
        np.testing.assert_allclose(model.solve(np.array([2., 6., 1.])), [2., 2., 1.])

    def test_interface_update(self):
        a = sparse.csr_matrix([[2., -1., 0.], [-1., 3., -1.], [0., -1., 2.]])
        rhs = np.array([3., 0., 1.])
        model = Condensed(a, np.array([0, -1, 1]))
        with self.assertRaisesRegex(ValueError, "eliminated"):
            model.update_interface(a + sparse.eye(3))
        np.testing.assert_allclose(a @ model.solve(rhs), rhs, atol=1.e-14)
        changed = a + sparse.diags([0., 1., 0.])
        model.update_interface(changed)
        np.testing.assert_allclose(changed @ model.solve(rhs), rhs, atol=1.e-14)
        model.update_interface(a)
        np.testing.assert_allclose(a @ model.solve(rhs), rhs, atol=1.e-14)

    def test_singular_and_cross_domain(self):
        with self.assertRaisesRegex(ValueError, "domain 0"):
            Condensed(sparse.csr_matrix([[0., 0.], [0., 1.]]), np.array([0, -1]))
        with self.assertRaisesRegex(ValueError, "cross-domain"):
            Condensed(sparse.csr_matrix([[2., 1., 0.], [1., 3., 1.], [0., 1., 3.]]),
                      np.array([0, 1, -1]))


if __name__ == "__main__":
    unittest.main()
