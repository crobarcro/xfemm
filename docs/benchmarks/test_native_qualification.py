"""Run with python3 -B docs/benchmarks/test_native_qualification.py."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fixed_motion import (ANGLES, LIMIT, check_boundary, check_coordinates, check_pairs, check_preallocation,
                          check_settings, recipe, validate_curve)
from native_qualification import compare, schedule
import gamg_repeats
import gamg_sectors
import gamg_study
import gram_study
import local_replay
import matched
import precision_baseline
import sector_outputs
from trace_replay import report_case, write_csv
from native_newton_qualification import check_work
from linear_sweep import sustained
from matched import COUNTS, COLD_ORDERS, check_size, cold_cases, series_cases
from matched_report import compare_mesh, check_work as check_matched_work
from motion_cost import COARSE, check_point, summarize, check_anchor
from motion_pool import schedule as pool_schedule, totals as pool_totals


class QualificationTests(unittest.TestCase):
    def test_guard_paired_repeats(self):
        source = Path(__file__).parent
        with TemporaryDirectory() as directory:
            root = Path(directory)
            pairs = root / "gamg-repeats.csv"
            raw = (source / pairs.name).read_text()
            pairs.write_text(raw)
            gamg_repeats.summarize(root)
            summary = root / "gamg-repeats-summary.csv"
            self.assertEqual(summary.read_text(), (source / summary.name).read_text())
            for invalid in (raw.replace(",1,base,", ",1,guard,", 1),
                            raw.rsplit("\n", 2)[0]):
                pairs.write_text(invalid)
                with self.assertRaises(ValueError):
                    gamg_repeats.summarize(root)

    def test_guard_sector_models(self):
        def sector(gap, signed=False):
            return json.loads(gamg_sectors.model(("coarse", "nonlinear", 6, signed, gap)))
        original, narrow = sector(2000), sector(1475)
        self.assertEqual(original["tiles"][0], narrow["tiles"][0])
        self.assertEqual(original["materials"], narrow["materials"])
        self.assertEqual(original["overrides"], narrow["overrides"])
        ratio = (56500+1475)/58500
        for key in ("nodes", "labels"):
            before, after = [x["tiles"][1]["geometry"][key] for x in (original, narrow)]
            for a, b in zip(before, after):
                self.assertEqual(b, dict(a, x=a["x"]*ratio, y=a["y"]*ratio))
        gap = original["couplings"][0]
        self.assertEqual(narrow["couplings"][0], dict(gap, outerRadius=gap["outerRadius"]*ratio))
        with self.assertRaises(ValueError):
            sector(1000)
        signed = {b["format"] for b in sector(2000, True)["boundaries"]}
        self.assertTrue({5, 7}.issubset(signed))
        self.assertFalse(signed.intersection({4, 6}))

    def test_guard_sector_commands(self):
        group = ("dense", "linear", 6, False, 2000)
        with TemporaryDirectory() as directory:
            data = Path(directory)
            (data / matched.i1.TILED.name).write_bytes(gamg_sectors.model(group))
            case = ("guard", "base", "native", "ordinary", "warm", True)
            for global_order in (False, True):
                cmd, _ = matched.series_command(data, *group[:3], case, global_order=global_order,
                                                gamg_guard=True, benchmark=gamg_sectors.BENCH)
                self.assertEqual("--template-ordering" in cmd, not global_order)
                for arg in ("--guard-gamg", "--multigrid", "--stiffness-cache", "--batch-volume"):
                    self.assertIn(arg, cmd)

    def test_guard_view(self):
        def view(lo, hi):
            return f"eigenvalue targets used: min {lo}, max {hi}\nguard pose="
        active, automatic = view(.21, 2.31), view(.19, 2.09)
        records = [dict(active=1, upper=2.31), dict(active=0, upper=2.)]
        gamg_sectors.check_targets(active + automatic, records)
        self.assertEqual(records[1]["target_max"], 2.09)
        for bad in (active, active * 2, automatic * 2, view(.22, 2.31) + automatic,
                    active + view(.19, 2.1)):
            with self.assertRaises(ValueError):
                gamg_sectors.check_targets(bad, records)

    def test_guard_ring_coverage(self):
        for copies in (2, 3, 6):
            angle = np.arange(2*copies) * np.pi/copies
            ring = np.array([np.cos(angle), np.sin(angle), np.arange(2*copies) % 2])
            sector = ring[:, :3]
            _, delta = sector_outputs.map_ring(sector, ring, False, True, copies=copies)
            self.assertEqual(delta[0], 0)
            with self.assertRaises(ValueError):
                sector_outputs.map_ring(sector, ring[:, :-1], False, True, copies=copies)

    def test_gamg_guard(self):
        records = ("guard pose=0 step=0 active=1 upper=2.3 passes=5 bound_s=0.01\n"
                   "guard pose=0 step=1 active=1 upper=2.0 passes=1 bound_s=0.01\n"
                   "guard pose=1 step=0 active=0 upper=2.1 passes=2 bound_s=0.01\n")
        with TemporaryDirectory() as root:
            log = Path(root) / "guard.log"
            log.write_text(records)
            self.assertEqual(len(gamg_study.check_guard(log, [2, 1, 0])), 3)
            for old, new in (("step=1", "step=2"), ("passes=5", "passes=3"),
                             ("active=0", "active=1"), ("step=1 active=1", "step=1 active=0"),
                             ("upper=2.1", "upper=nan"), ("bound_s=0.01", "bound_s=-1")):
                log.write_text(records.replace(old, new))
                with self.assertRaises(ValueError, msg=old):
                    gamg_study.check_guard(log, [2, 1, 0])

    def test_local_replay(self):
        expected = [(0, 0, 0, part) for part in ("rotor", "stator")]
        rows = []
        for part, tiles, n in (("rotor", 6, 6408), ("stator", 36, 90036)):
            row = dict.fromkeys(local_replay.CLOCKS + local_replay.ERRORS, 0.)
            row.update(part=part, tiles=tiles, private_rows=n, analyses=tiles, point=0, step=0,
                       correction=0, factor_entries=1000, forward_entries=200, factor_s=.2, total_s=.5)
            rows.append(row)
        check = lambda data: local_replay.summarize(data, expected, "coarse", "metis-gram")
        self.assertEqual(check(rows)["factors"], 42)
        with self.assertRaises(ValueError):
            check(rows[:1])
        for key, bad in (("part", "rotor"), ("analyses", 0), ("private_rows", 90035),
                         ("residual", 1.e-7), ("load_error", float("nan")), ("total_s", .1),
                         ("forward_entries", 0)):
            with self.assertRaises(ValueError, msg=key):
                check([rows[0], dict(rows[1], **{key: bad})])

    def test_trace_replay(self):
        identity = (1, 0, 1, 3, 5, 9)
        expected = [(identity, True, True)]
        record = dict(pose=1, step=0, correction=1, rows=3, upper=5, reference_its=9,
                      iterations=0, analyses=1, factor_entries=5, factor_slots=6,
                      setup_s=.01, factor_s=.02, solve_s=.01, total_s=.04,
                      reference_residual=1e-12, residual=1e-14, max_scaled=1e-13, relative_l2=1e-10)
        with TemporaryDirectory() as root:
            prefix = Path(root) / "replay"
            prefix.with_suffix(".time").write_text("0.12 12000")
            write_csv(prefix.with_suffix(".csv"), [record])
            self.assertEqual(report_case(prefix, "amd", expected)[1]["analyses"], 1)
            # A tiny correction can pass an absolute test and still be wrong.
            for edit in (dict(relative_l2=1e-4), dict(residual=float("nan")), dict(analyses=0),
                         dict(correction=0), dict(reference_its=10)):
                write_csv(prefix.with_suffix(".csv"), [dict(record, **edit)])
                with self.assertRaises(ValueError):
                    report_case(prefix, "amd", expected)

    def test_outer_pool(self):
        cases = [(variant, slots) for _, variant, slots, _ in pool_schedule()]
        self.assertEqual(cases[:3], [("exact", 4), ("paired", 2), ("paired", 4)])
        self.assertEqual(cases[:3], cases[:2:-1])
        clocks = dict(wall_s=20., cpu_s=60., cpus=[0, 1, 2, 3])
        result = pool_totals(1, "paired", 2, clocks, [10.] * 4)
        self.assertEqual(result["max_solver_workers"], 4)
        self.assertEqual(result["sweeps_per_hour"], 720.)
        self.assertEqual(result["mean_busy_cpus"], 3.)
        self.assertEqual(result["cpu_s_per_sweep"], 15.)
        for durations in ([10.] * 3, [11.] * 4, [2., 2., 2., 21.]):
            with self.assertRaises(ValueError):
                pool_totals(1, "paired", 2, clocks, durations)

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

    def test_gram_comparison_schedule(self):
        for candidate, code in (("fused-reach", "F"), ("two-pass", "U")):
            orders = {}
            for name, mode in gram_study.comparison_schedule(candidate):
                orders.setdefault(name, []).append(mode)
            self.assertEqual(list(orders)[0], "CS" + code)
            self.assertEqual(len(set(map(tuple, orders.values()))), 6)
            for seq in orders.values():
                self.assertCountEqual(seq, ("control", "reach", candidate))

    def test_gram_study(self):
        self.assertEqual([m for _, m in gram_study.schedule(True, "reach")],
                         ["control", "reach", "reach", "control"])
        order = list(gram_study.schedule(False))
        self.assertEqual([m for run, m in order if run == "forward"],
                         [m for run, m in reversed(order) if run == "reverse"])
        row = dict.fromkeys(gram_study.CLOCKS, 1.)
        row.update(dict.fromkeys(("sha256", "nodes", "rows", "stored_bytes", "angle_deg", "seed",
                                 "corrections", "residual", "fx", "fy", "torque", "triangles"), "0"))
        for k in ("current", "flux", "voltage"):
            row.update({k + str(i): "0" for i in range(3)})
        row.update(extract_s=3., gram_s=2., iterations=0, assemblies=2, builds=42,
                   forward_entries=5, gram_products=6, visits=8, layout_builds=1,
                   layout_hits=0, layout_bytes=100, native_outputs=1, expansions=0)
        fields = np.ones((3, 2))
        trial = [row], fields
        gram_study.verify(trial, trial, "combined", False)
        for key, value in (("layout_hits", 1), ("expansions", 1), ("visits", 4),
                           ("product_s", 2.), ("boundary_s", 0.), ("flux0", "1")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                gram_study.verify(([dict(row, **{key: value})], fields), trial, "combined", False)
        with self.assertRaises(ValueError):
            gram_study.verify(([row], -fields), trial, "combined", False)

        fused = dict(row, layout_bytes=0, layout_builds=0, forward_s=0., product_s=0., gram_products=0)
        gram_study.verify(([fused], fields), trial, "fused-reach", False)
        for key, value in (("visits", 4), ("product_s", 1.), ("gram_products", 6)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                gram_study.verify(([dict(fused, **{key: value})], fields), trial, "fused-reach", False)

        plain = dict(fused, visits=0, forward_entries=0)
        gram_study.verify(([plain], fields), trial, "two-pass", False)
        for key in ("visits", "forward_entries", "gram_products", "forward_s", "product_s"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                gram_study.verify(([dict(plain, **{key: 1})], fields), trial, "two-pass", False)

    def test_precision_clocks(self):
        row = dict.fromkeys(precision_baseline.PHASES, 0.)
        row.update(local_s=12., extract_s=4., insert_s=1., convert_s=1., analyse_s=1.,
                   numeric_s=2., factor_s=3., gram_s=6., forward_entries=1234, gram_patterns=42)
        result = {}
        precision_baseline.profile([row, row], result, True)
        self.assertEqual(result["gram_s"], 12.)
        plain = dict(row, forward_entries=0)
        precision_baseline.profile([plain], {}, True, count_forward=False)
        with self.assertRaises(ValueError):
            precision_baseline.profile([plain], {}, True)
        with self.assertRaises(ValueError):
            precision_baseline.profile([row], {}, True, count_forward=False)
        for key, value in (("numeric_s", 0.), ("analyse_s", 3.), ("gram_patterns", 41),
                           ("local_s", 10.), ("extract_s", 0.), ("insert_s", float("nan"))):
            with self.subTest(key=key), self.assertRaises(ValueError):
                precision_baseline.profile([dict(row, **{key: value})], {}, True)

    def test_precision_outputs(self):
        ref = dict(A=1., B=2., C=3., fx=0., fy=0., torque=1., iterations=0, assemblies=3,
                   residual=1e-13, native_outputs=0, expansions=1)
        for j in range(3):
            ref.update({f"name{j}": str(j + 1), f"current{j}": j + 1,
                        f"flux{j}": 1., f"voltage{j}": 2.})
        direct = dict(ref, native_outputs=1, expansions=0)
        fields = np.zeros((3, 4))
        baseline = ([ref], fields)
        precision_baseline.direct_check(([direct], fields.copy()), baseline)
        for key, value in (("iterations", 1), ("expansions", 1), ("flux1", 1.00000001)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                precision_baseline.direct_check(([dict(direct, **{key: value})], fields), baseline)
        with self.assertRaises(ValueError):
            precision_baseline.direct_check(([direct], -fields), baseline)

    def test_matched_mesh(self):
        ref = dict(A=1., B=2., C=3., fx=0., fy=0., torque=1., air=5, steel_elements=3, coils=4, magnets=1)
        for j in range(3):
            ref.update({f"name{j}": str(j + 1), f"current{j}": j + 1,
                        f"flux{j}": 1., f"voltage{j}": 2.})
        field = np.array([[0., 1.], [0., 0.], [1., 2.]])
        trial = field[:, ::-1].copy()
        trial[0, 0] += 1e-14
        compare_mesh(([dict(ref)], trial), ([ref], field))
        for axis in (0, 2):
            bad = trial.copy()
            bad[axis, 1] += 1e-4
            with self.assertRaises(ValueError):
                compare_mesh(([dict(ref)], bad), ([ref], field))
        with self.assertRaises(ValueError):
            compare_mesh(([dict(ref, air=4)], trial), ([ref], field))

    def test_matched_hybrid_lifetime(self):
        work = dict(domains=14, assemblies=6, corrections=1, builds=14, hits=56,
                    symbolic_hits=0, inner_residual=1e-12, private_residual=1e-12, full_residual=1e-12)
        for i in (0, 1):
            check_matched_work(work, "nonlinear", 6, "hybrid", "warm", i)
        with self.assertRaises(ValueError):
            check_matched_work(dict(work, builds=0, hits=70), "nonlinear", 6, "hybrid", "warm", 1)

    def test_order_balance(self):
        for div in (1, 6):
            orders = ["".join(m[0].upper() for m, v, load, _ in cold_cases(div, run)
                              if v == "legacy" and load == "loaded")
                      for run in range(1, len(COLD_ORDERS) + 1)]
            self.assertEqual(tuple(orders), COLD_ORDERS)
            self.assertEqual(len(set(orders)), 6)
            self.assertTrue(all(sorted(order) == list("CMN") for order in orders))

    def test_pairs(self):
        for (density, div), (drawing, tiled) in COUNTS.items():
            self.assertLess(abs(tiled[0] / drawing[0] - 1), .0005)
            self.assertLess(abs(tiled[1] / drawing[1] - 1), .006)
            row = dict(nodes=tiled[0], triangles=tiled[1])
            check_size(row, density, div, "native")
            with self.assertRaises(ValueError):
                check_size(row, density, div, "conventional")
            for steel in ("linear", "nonlinear"):
                seen = set()
                for name, parent, *_ in series_cases(steel, div):
                    if name != "untiled":
                        self.assertIn(parent, seen)
                    self.assertNotIn(name, seen)
                    seen.add(name)

    def test_motion_flux_limit(self):
        ref = dict(A=1., B=2., C=3., fx=0., fy=0., torque=1.)
        for j in range(3):
            ref.update({f"name{j}": str(j + 1), f"current{j}": j + 1,
                        f"flux{j}": 0., f"voltage{j}": 2.})
        field = np.array([[0., 1.], [0., 0.], [1., 2.]])
        trial = ([dict(ref, flux2=5e-9)], field)
        compare(trial, ([ref], field))
        with self.assertRaises(ValueError):
            compare(trial, ([ref], field), flux_limits=(1e-9, 1e-5))

    def test_motion_check(self):
        row = dict(variant="exact", petsc=0, point=1, repeat=0, angle_deg=5.5,
                   A=5., B=-2.5, C=-2.5, seed=1, retries=0, nodes=240906, rows=6120,
                   orders=1, views=2, materializations=0, stored_bytes=2000, peak_T=2.88,
                   assemblies=6, iterations=1000, factors=210, hits=0, symbolic=210,
                   symbolic_builds=0, schur=210, loads=210, residual=1e-14, full_R=1e-10,
                   private_R=1e-10, trace_R=1e-10, reject_check_s=0, mesh_s=0, setup_s=0,
                   validation_s=0, edit_s=.1, factor_s=.5, local_s=1, expand_s=.1,
                   post_s=.2, solve_s=3, assembly_s=1, linear_s=1.5, point_s=3.4)
        check_point(row, "exact", 1)
        for key, wrong in (("seed", 0), ("retries", 1), ("angle_deg", 5.25), ("hits", 1),
                           ("symbolic", 168), ("private_R", 1e-7), ("post_s", .5),
                           ("peak_T", float("nan")), ("orders", 2), ("repeat", 1)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_point(dict(row, **{key: wrong}), "exact", 1)
        with self.assertRaises(ValueError):
            check_anchor(dict(fx=-46.39524813))

        moved = dict(row, angle_deg=3.75, views=3, seed=0)
        check_point(moved, "exact", 1, angles=ANGLES, moving=True)
        amd = dict(moved, variant="amd", iterations=0, trace_factors=5, trace_analyses=1,
                   corrections=1, trace_slots=20000, trace_convert_s=.01, trace_analyse_s=.02,
                   trace_factor_s=.1, trace_solve_s=.01, trace_s=.15)
        check_point(amd, "amd", 1, angles=ANGLES, moving=True)
        for bad in (dict(trace_factors=4), dict(trace_analyses=2), dict(iterations=1),
                    dict(corrections=0), dict(trace_s=.12), dict(trace_slots=0)):
            with self.assertRaises(ValueError):
                check_point(dict(amd, **bad), "amd", 1, angles=ANGLES, moving=True)
        coarse = dict(moved, nodes=101784, rows=5340)
        check_point(coarse, "exact", 1, angles=ANGLES, moving=True, mesh=COARSE)
        with self.assertRaises(ValueError):
            check_point(coarse, "exact", 1, angles=ANGLES, moving=True)
        for bad in (dict(seed=1), dict(views=2)):
            with self.assertRaises(ValueError):
                check_point(dict(moved, **bad), "exact", 1, angles=ANGLES, moving=True)

    def test_fixed_coordinates(self):
        origin = np.array([[.04, .0567, .1], [0., 0., 0.]])
        shift = 50e-6 * np.array([np.cos(np.pi/6)-1., -.5])
        moved = origin + np.outer(shift, [1., .7, 0.])
        check_coordinates(origin, moved, 30.)
        for i in range(3):
            wrong = moved.copy()
            wrong[0, i] += 1e-6
            with self.assertRaises(ValueError):
                check_coordinates(origin, wrong, 30.)
        with self.assertRaises(ValueError):
            check_coordinates(origin, origin, 30.)

    def test_steel(self):
        bh = json.loads(recipe())["materials"][2]["bh"]
        self.assertGreater(validate_curve(bh), 600.)
        bh[2][1] = bh[1][1] + .01  # increasing knots, non-monotone interpolant
        with self.assertRaisesRegex(ValueError, "non-monotone"):
            validate_curve(bh)
        with self.assertRaises(ValueError):
            validate_curve(bh[:-1])

    def test_fixed_controls(self):
        p = dict(variant="global", petsc=1, reusable_gamg=1, h1_reuses=50, batches=3,
                 volume_s=.1, assembly_s=.5, trial_peak_T=2.3, peak_T=2.1,
                 min_area_ratio=.85, clearance_m=.0005)
        p["global"] = 1
        check_settings(p)
        for key in ("global", "reusable_gamg", "h1_reuses", "batches", "min_area_ratio",
                    "clearance_m", "trial_peak_T", "peak_T"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_settings(dict(p, **{key: LIMIT+.01 if key.endswith("_T") else 0}))

    def profile_point(self):
        p = dict.fromkeys(("iterations", "residual", "fx", "fy", "torque", "peak_T",
                           "trial_peak_T", "h1_reuses", "batches", "current0", "current1",
                           "current2", "flux0", "flux1", "flux2", "voltage0", "voltage1",
                           "voltage2", "periodic_pairs", "mat_mallocs"), "0")
        p.update(variant="gamg", assemblies="1", mat_assemblies="721", prescribed="720",
                 assembly_s=.5, age_s=.1, volume_s=.2, prescribed_s=.1, periodic_s=0., mat_end_s=.02)
        return p

    def test_segment_elimination(self):
        p = dict(self.profile_point(), variant="packed", full_R="0", trace_R="0", private_R="0",
                 segment_s=.001, segment_values="720", bandwidth="212476", mat_assemblies="0", mat_end_s=0.)
        fields = np.zeros((1, 3, 2))
        before = ([dict(p, segment_s=.09)], fields)
        check_boundary(([p], fields), before)
        coarse = dict(p, bandwidth="91665")
        check_boundary(([coarse], fields), ([dict(coarse, segment_s=.09)], fields), mesh=COARSE)
        with self.assertRaises(ValueError):
            check_boundary(([p], fields), before, mesh=COARSE)
        with self.assertRaises(ValueError):
            check_boundary(([coarse], fields), ([coarse], fields))
        for key, value in (("bandwidth", "0"), ("segment_values", "719"), ("prescribed", "719"),
                           ("segment_s", .2), ("residual", "1e-16"), ("full_R", "1e-16")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_boundary(([dict(p, **{key: value})], fields), before)

    def test_air_gap_preallocation(self):
        p = self.profile_point()
        fields = np.zeros((1, 3, 2))
        before = ([dict(p, mat_mallocs="1440")], fields)
        check_preallocation(([p], fields), before)
        for key, value in (("mat_mallocs", "1440"), ("mat_assemblies", "720"),
                           ("age_s", .4), ("iterations", "1"), ("voltage2", "1e-14")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_preallocation(([dict(p, **{key: value})], fields), before)
        with self.assertRaises(ValueError):
            check_preallocation(([p], -fields), before)

    def test_paired_newton(self):
        control = dict.fromkeys(("iterations", "residual", "full_R", "trace_R", "private_R",
                                 "fx", "fy", "torque", "peak_T", "trial_peak_T", "flux0", "flux1",
                                 "flux2", "angle_deg"), "0")
        control["assemblies"] = "2"
        p = dict(control, pairs="21", caller_s=1., helper_s=.8, imbalance_s=.3, local_s=1.2)
        fields = np.zeros((1, 3, 2))
        serial = ([control], fields)
        check_pairs(([p], fields), serial)
        for key, value in (("pairs", "20"), ("imbalance_s", 0.), ("helper_s", 0.),
                           ("caller_s", 1.3), ("residual", "1e-16")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_pairs(([dict(p, **{key: value})], fields), serial)
        changed = fields.copy()
        changed[0, 2, 0] = -0.
        with self.assertRaises(ValueError):
            check_pairs(([p], changed), serial)

    def test_motion_cost_excludes_repeat_and_rejection(self):
        def series(prefix):
            return ([dict(run=1, setup_s=1, point_s=1, process_s=200, peak_KiB=100,
                          assemblies=1, iterations=0, factors=0, symbolic=0,
                          cumulative_s=value, reject_check_s=99) for value in prefix], None)
        totals = list(summarize(dict(packed=series([4, 6, 10, 10]), gamg=series([5, 8, 9, 9]),
                                     exact=series([3, 6, 8, 100]))))
        self.assertEqual(totals[-1]["total_s"], 8)
        self.assertEqual(totals[-1]["assemblies"], 3)
        self.assertEqual(totals[-1]["vs_best"], 3)
        self.assertEqual(totals[-1]["vs_gamg"], 1)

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
