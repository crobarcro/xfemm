"""Run with python3 -B docs/benchmarks/history/test_history.py."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from native_outputs import check_pair
from replay import groups
from storage import sector_error
from report import DRIVES, controls, coupling, diagnostic, load_export, matched


class ReplayTests(unittest.TestCase):
    def test_native_outputs(self):
        row = dict.fromkeys(("sha256", "nodes", "rows", "assemblies", "seed", "residual",
                             "angle_deg", "stored_bytes", "A", "B", "C", "triangles", "air",
                             "steel_elements", "coils", "magnets", "iterations", "fx", "fy", "torque"), 0)
        for i in range(3):
            row[f"name{i}"] = str(i+1)
            for key in ("current", "voltage", "flux"):
                row[f"{key}{i}"] = 0.
        row.update(gram_patterns=42, post_s=.5)
        fields = np.ones((8, 3))
        direct = [dict(row, native_outputs=1, expansions=0) for i in range(6)]
        reference = [dict(row, native_outputs=0, expansions=i+1) for i in range(6)]
        check_pair((direct, fields), (reference, fields), False)
        other = fields.copy()
        other[-1, 1] = np.nextafter(1., 2.)
        with self.assertRaises(ValueError):
            check_pair((direct, fields), (reference, other), False)
        for key, value in (("expansions", 1), ("gram_patterns", 0), ("torque", 1.e-14),
                           ("voltage2", 1.e-7), ("flux1", 1.e-9), ("assemblies", 1)):
            with self.assertRaises(ValueError, msg=key):
                check_pair(([*direct[:-1], dict(direct[-1], **{key: value})], fields),
                           (reference, fields), False)

    def test_sector_size_pairs(self):
        self.assertEqual(list(groups(False)), list(matched.groups()))
        self.assertEqual(set(groups(True)), {(density, 6, steel) for density in ("coarse", "dense")
                                            for steel in ("linear", "nonlinear")})
        for density, div, _ in groups(True):
            (n, m), (tiled_n, tiled_m) = matched.COUNTS[density, div]
            self.assertLess(abs(tiled_n / n - 1), .0005)
            self.assertLess(abs(tiled_m / m - 1), .0005)

    def test_sector_permutation(self):
        with TemporaryDirectory() as tmp:
            reference, trial = Path(tmp) / "cm", Path(tmp) / "rcm"
            xy = np.array([[0., 1., 0.], [0., 0., 1.]])
            a = np.array([1., 2., 3.])
            xy.tofile(str(reference) + ".xy")
            a.tofile(reference)
            xy[:, ::-1].tofile(str(trial) + ".xy")
            a[::-1].tofile(trial)
            self.assertEqual(sector_error(reference, trial, 3), 0.)
            a.tofile(trial)
            with self.assertRaisesRegex(ValueError, "field mismatch"):
                sector_error(reference, trial, 3)
            xy[:, [0, 1, 1]].tofile(str(trial) + ".xy")
            with self.assertRaisesRegex(ValueError, "coordinate mismatch"):
                sector_error(reference, trial, 3)

    def test_selection(self):
        for _, div, steel in matched.groups():
            cases = {c[0]: c for c in matched.series_cases(steel, div)}
            historical, untiled, warm, condensed = controls(div, steel)
            self.assertEqual((historical, untiled), ("baseline", "current"))
            self.assertEqual(cases[warm][3:5], ("ordinary", "warm"))
            self.assertNotEqual(cases[condensed][3], "ordinary")
            self.assertEqual(cases[warm][5], steel == "nonlinear")

    def test_age_diagnostic_and_bad_inputs(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            rows = [dict(density="coarse", degrees=60, point=i, angle_deg=a, circuits=3,
                         torque=1, fx=0, fy=0) for i, (a, *_) in enumerate(DRIVES)]
            fields = np.ones((8, 4))
            sample = rows, fields
            for name, sign in (("raw", -1), ("baseline", 1)):
                (folder / (name + ".tri")).write_bytes(b"same")
                (folder / (name + ".age")).write_text("".join(
                    f"{i} {a} 0 0 0 1\n0 1 2 3 {sign} 1 1 1\n" for i, (a, *_) in enumerate(DRIVES)))
            changes = list(diagnostic(folder, sample, sample))
            self.assertEqual([p["changed_stencils"] for p in changes], [1] * 6)
            with self.assertRaisesRegex(ValueError, "mesh mismatch"):
                list(diagnostic(folder, sample, (rows, fields + 1)))
            path = folder / "raw.age"
            path.write_text(path.read_text().replace("5 0 0 0 1", "5 0 0.0 nan 1"))
            with self.assertRaisesRegex(ValueError, "bad coupling"):
                list(coupling(path))

    def test_historical_time_limit_is_opt_in(self):
        with TemporaryDirectory() as tmp:
            stem = Path(tmp) / "example"
            stem.with_suffix(".time").write_text("4201 100")
            stem.with_suffix(".log").write_text("qualification point=0\n")
            np.ones((3, 1)).tofile(stem.with_suffix(".bin"))
            with self.assertRaisesRegex(ValueError, "resource limits"):
                load_export(stem, 1, 1)
            load_export(stem, 1, 1, max_seconds=14400)
            stem.with_suffix(".time").write_text("4201 5242880")
            with self.assertRaisesRegex(ValueError, "resource limits"):
                load_export(stem, 1, 1, max_seconds=14400)


if __name__ == "__main__":
    unittest.main()
