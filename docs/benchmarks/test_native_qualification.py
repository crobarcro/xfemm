"""Run with python3 -B docs/benchmarks/test_native_qualification.py."""
import unittest

import numpy as np

from native_qualification import compare, schedule
from native_newton_qualification import check_work
from linear_sweep import sustained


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

    def test_sector_tooth_force_and_circuit(self):
        ref = dict(A=0., B=0., C=0., slot0=-5., fx=18., fy=6., torque=.5, sweep="tooth")
        for j, name in enumerate(("1", "2", "3", "test_tooth")):
            ref.update({f"name{j}": name, f"current{j}": -5. if j == 3 else 0.,
                        f"flux{j}": .001, f"voltage{j}": 10.})
        field = np.array([[0., 1.], [0., 0.], [1., 2.]])
        compare(([ref.copy()], field), ([ref], field))
        for key, wrong in (("name3", "local_slot0"), ("current3", 5.), ("fx", 18.1), ("flux3", .02)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                compare(([dict(ref, **{key: wrong})], field), ([ref], field))

    def test_newton_restart_accounting(self):
        row = dict(assemblies=4, iterations=38, seed=1, retry=0, rejected_iterations=0,
                   rejected_assemblies=0, domains=3, retained=762, corrections=1, full_residual=1e-12,
                   private_residual=1e-13, inner_residual=1e-12, budget=32, sets=2, restarts=1,
                   discarded=32, applications=38, products=42, builds=8, hits=0, symbolic_hits=0,
                   lagged_bytes=300, overlap_bytes=600, pc_setup_s=.4, discarded_s=.05)
        check_work(row, "short-triples", 1, False)
        for k, wrong in (("products", 41), ("applications", 6), ("discarded", 0), ("budget", 128),
                         ("builds", 4), ("overlap_bytes", 300), ("discarded_s", 0), ("hits", 1),
                         ("full_residual", 2e-5), ("private_residual", 1e-7), ("retry", 1)):
            with self.subTest(key=k), self.assertRaises(ValueError):
                check_work(dict(row, **{k: wrong}), "short-triples", 1, False)

    def test_newton_exact_reuse(self):
        row = dict(assemblies=4, iterations=100, seed=1, retry=0, rejected_iterations=0,
                   rejected_assemblies=0, domains=14, retained=29606, corrections=1, full_residual=1e-12,
                   private_residual=1e-13, inner_residual=1e-12, budget=0, sets=0, applications=0,
                   builds=14, hits=28, symbolic_hits=0, trace_s=.5, local_s=.1, discarded=0, restarts=0)
        check_work(row, "hybrid", 1, False)
        with self.assertRaises(ValueError):
            check_work(dict(row, hits=42, builds=0), "hybrid", 1, False)
        row.update(domains=7, retained=1198, builds=21, hits=0, symbolic_hits=14)
        check_work(row, "tiles", 0, False)
        with self.assertRaises(ValueError):
            check_work(row, "tiles", 1, False)
        row.update(symbolic_hits=21)
        check_work(row, "tiles", 1, False)

        row.update(domains=3, retained=762, builds=9, symbolic_hits=6)
        check_work(row, "triples-gamg", 0, False)
        with self.assertRaises(ValueError):
            check_work(row, "tiles-gamg", 0, False)

    def test_newton_exact_repeat(self):
        row = dict(assemblies=1, iterations=0, retry=0, rejected_iterations=0, rejected_assemblies=0,
                   domains=0, retained=1198, corrections=0, full_residual=0, private_residual=0,
                   inner_residual=0, budget=0, builds=0, hits=0, symbolic_hits=0, applications=0,
                   products=0, sets=0, trace_s=0, local_s=0, discarded=0, restarts=0)
        check_work(row, "tiles", 1, True)
        for key in ("assemblies", "iterations", "builds", "symbolic_hits", "restarts", "products"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_work(dict(row, **{key: 2}), "tiles", 1, True)

    def test_sustained_against_changing_control(self):
        best = np.minimum([4, 6, 10, 14], [5, 7, 9, 11])
        self.assertEqual(sustained([3, 6, 8, 10], best), 3)
        self.assertIsNone(sustained([3, 4, 7, 11], best))


if __name__ == "__main__":
    unittest.main()
