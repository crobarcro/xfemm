"""Matched post-precision controls. See performance-guide.md for the run order."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess

import numpy as np

import fixed_motion
import matched
from matched_report import compare_mesh, physical, series, summarize
from native_qualification import compare_outputs, write_tables

# Minimum angle, forced template size (m), expected nodes and triangles.
# Keep the original untiled drawings so the historical comparator stays fixed.
TILES = {
    ("coarse", 6): (15.006, .001260825, (19047, 37302)),
    ("dense", 6): (29.966, None, (40330, 79760)),
    ("coarse", 1): (15.03, .001440225, (101736, 200484)),
    ("dense", 1): (29.99, None, (240948, 478548)),
}
# Motion uses the original fixed-offset study's controls on both paths.
MOVING = {"coarse": (102462, 5430), "dense": (243108, 6048)}


def cases(steel, div):
    yield next(matched.series_cases(steel, div))
    yield "seed", "untiled", "native", "ordinary", "warm", False
    yield "gamg-seed", "seed", "native", "ordinary", "warm", True
    if steel == "linear":
        plan = "implicit" if div == 6 else "tiles"
        yield plan, "seed", "native", plan, "warm", False
        yield "linear-outputs", plan, "native", plan, "warm", False
    elif div == 1:
        yield "tiles-amd", "seed", "native", "tiles", "warm", False
        yield "tiles-gram", "tiles-amd", "native", "tiles", "warm", False
        yield "tiles-outputs", "tiles-gram", "native", "tiles", "warm", False
    else:
        yield "tiles-seed", "seed", "native", "tiles", "warm", False
        yield "gamg-outputs", "gamg-seed", "native", "ordinary", "warm", True
        yield "tiles-amd", "tiles-seed", "native", "tiles", "warm", False
        yield "amd-outputs", "tiles-amd", "native", "tiles", "warm", False


def inputs(root, group, case):
    density, div, steel = group
    if case[0] == "untiled":
        return root / "main", {}, matched.COUNTS[density, div][0]
    angle, size, counts = TILES[density, div]
    return root / "tiles", dict(tiled_input=matched.tiled(angle, steel == "linear"), tile_size=size), counts


def run_series(root, subset):
    for group in matched.groups():
        density, div, steel = group
        for case in cases(steel, div):
            label = case[0]
            lane = ("main" if label == "untiled" else
                    "ordinary" if label in ("gamg-seed", "seed") else "condensed")
            if subset == lane:
                folder, options, _ = inputs(root, group, case)
                matched.run_series(folder, *group, case, **options)


def motion(root, mesh, variant, run, *, gram_study=None, gamg_estimate_steps=None,
           gamg_guard=False, automatic_estimates=False):
    folder = root / "motion" / mesh / variant
    source = folder / "stator.json"
    model = fixed_motion.recipe()
    petsc = variant in ("gamg", "global")
    backend = "petsc" if petsc else "legacy"
    method = variant if petsc else "amd"
    stem = folder / ("1-" + method)
    mode = "--coarse-fixed-cost" if mesh == "coarse" else "--fixed-cost"
    if run:
        folder.mkdir(parents=True, exist_ok=True)
        source.write_bytes(model)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   XFEMM_SOLVER_BACKEND=backend, XFEMM_LEGACY_PCG_STORAGE="packed",
                   PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000")
        if automatic_estimates:
            env["PETSC_OPTIONS"] += " -xfemm_gamg_guard false"
        if gamg_estimate_steps is not None:
            if not petsc or gamg_estimate_steps <= 0:
                raise ValueError("need a positive estimator limit and PETSc control")
            env["PETSC_OPTIONS"] += (f" -pc_gamg_esteig_ksp_max_it {gamg_estimate_steps}"
                                     f" -mg_levels_ksp_chebyshev_esteig_steps {gamg_estimate_steps}")
        cmd = ["cfemm/bin/native_machine_g5_5_test", source, mode, method, stem.with_suffix(".bin")]
        if gamg_guard:
            if not petsc or gamg_estimate_steps is not None:
                raise ValueError("the spectral guard needs the standard PETSc control")
            cmd[0] = "cfemm/bin/native_gamg_study"
            cmd.append("--guard-gamg")
        if variant == "gram":
            cmd.append("--local-gram")
        if variant == "outputs":
            cmd.append("--gram-study=" + gram_study if gram_study else "--gram-native-outputs")
        print(stem, flush=True)
        with stem.with_suffix(".log").open("w") as log:
            subprocess.run([os.getenv("TIME_BIN", "/usr/bin/time"), "-o", stem.with_suffix(".time"),
                            "-f", "%e %M", "timeout", "-k", "30s", "70m", *cmd],
                           stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
    if source.read_bytes() != model:
        raise ValueError("unexpected steel or fixture")
    result = fixed_motion.read_fixed(folder, 1, method, mesh=MOVING[mesh])
    for p in result[0]:
        p.update(density=mesh, variant=variant, sha256=hashlib.sha256(model).hexdigest())
    return result


MOTION_CASES = ("gamg", "global", "amd", "gram", "outputs")


# These clocks sit inside local_s except extraction. Analysis and numeric
# are the two parts of factor_s for the CHOLMOD Gram path.
PHASES = ("extract_s", "convert_s", "analyse_s", "numeric_s", "load_s", "panel_s",
          "update_s", "gram_s", "forward_entries", "insert_s", "stage_s")


def profile(points, summary, gram, *, count_forward=True):
    for p in points:
        t = {k: float(p[k]) for k in PHASES}
        if not all(np.isfinite(x) for x in t.values()) or min(t.values()) < 0 or not t["extract_s"] or not t["insert_s"]:
            raise ValueError("missing extraction or trace insertion")
        if gram:
            if (min(t[k] for k in ("convert_s", "numeric_s", "gram_s")) <= 0
                    or (t["forward_entries"] > 0) != count_forward
                    or abs(t["analyse_s"] + t["numeric_s"] - float(p["factor_s"])) > 1e-8
                    or int(p["gram_patterns"]) != 42):
                raise ValueError("incomplete local Gram profile")
        elif not t["panel_s"] or not t["update_s"] or t["gram_s"]:
            raise ValueError("incomplete panel profile")
        subtotal = sum(t[k] for k in PHASES if k not in ("extract_s", "forward_entries"))
        if not gram:
            subtotal += float(p["factor_s"])
        if subtotal > float(p["local_s"]) + 1e-8:
            raise ValueError("overlapping local clocks")
    for key in PHASES:
        summary[key] = sum(float(p[key]) for p in points)


def historical(group, digest, field_digest):
    density, div, steel = group
    archive = Path(__file__).parent / "history" / "history-summary.csv"
    with archive.open() as f:
        entries = [p for p in csv.DictReader(f) if (p["density"], int(p["degrees"]), p["steel"],
                   p["variant"]) == (density, 360 // div, steel, "baseline")]
    if (len(entries) != 2 or {p["order"] for p in entries} != {"forward", "reverse"}
            or any((p["sha256"], p["bin_sha256"]) != (digest, field_digest) for p in entries)):
        raise ValueError(f"historical drawing or full field export changed for {group}")
    return sum(float(p["total_s"]) for p in entries) / 2, max(int(p["peak_KiB"]) for p in entries)


def direct_check(trial, reference):
    rows, fields = trial
    controls, expanded = reference
    if not np.array_equal(fields.view(np.uint64), expanded.view(np.uint64)):
        raise ValueError("switching output methods changed the fields")
    # Preserve the independent solver error columns. Check the output-only
    # switch separately at the tighter native scalar tolerances.
    paired = [{k: v for k, v in p.items() if not k.startswith("max_") and not k.endswith("_error")}
              for p in rows]
    compare_outputs(paired, controls)
    for i, (a, b, check) in enumerate(zip(rows, controls, paired)):
        if (check["max_current"] or check["max_flux"] > 1e-10 or check["max_voltage"] > 1e-9
                or ("peak_T" in a and abs(float(a["peak_T"]) - float(b["peak_T"])) > 1e-10)):
            raise ValueError("different winding results or peak B")
        a.update(output_flux_error=check["max_flux"], output_voltage_error=check["max_voltage"])
        expected = i + 1 + int(len(rows) == 10 and i >= 8)
        if (int(a["expansions"]) or not int(a["native_outputs"]) or int(b["expansions"]) != expected
                or any(a[k] != b[k] for k in ("assemblies", "iterations", "residual", "torque", "fx", "fy"))):
            raise ValueError("unexpected expansion or changed operating point")


def concentric(root, group):
    density, div, steel = group
    costs, variants = {}, {}
    for case in cases(steel, div):
        label, prev = case[:2]
        folder, options, counts = inputs(root, group, case)
        data = matched.directory(folder, *group, read_only=True, tiled_input=options.pop("tiled_input", None))
        result = series(data, *group, case, counts=counts, matching_seams=True, **options)
        points, fields = result
        variants[label] = result
        digest = hashlib.sha256((data / (label + ".bin")).read_bytes()).hexdigest()
        if label == "untiled":
            baseline, rss = historical(group, points[0]["sha256"], digest)
            redraw = points
        else:
            if abs(counts[0] / int(redraw[0]["nodes"]) - 1) > .0005:
                raise ValueError("unmatched node counts")
            if label != "seed":
                compare_mesh(result, variants["seed"])
            physical(points, redraw)
            if label.endswith("-outputs"):
                direct_check(result, variants[prev])
        costs[label] = [p["cumulative_s"] for p in points]
        summary = summarize(points, costs, prev)
        summary.update(bin_sha256=digest, historical_s=baseline, historical_peak_KiB=rss,
                       input_sha256=points[0]["sha256"])
        for k in ("trace_assembly_s", "h1", "batches"):
            summary[k] = sum(float(p[k]) for p in points)
        if label.endswith("-outputs") and any(
                int(p["gap_copies"]) != div or int(p["gap_anti"]) for p in points):
            raise ValueError("unexpected sector closure")
        if label in ("tiles-amd", "amd-outputs", "tiles-gram", "tiles-outputs") and (
                summary["iterations"] or any(int(p["rejected_assemblies"]) for p in points)):
            raise ValueError("unexpected iterative solver or discarded work")
        if steel == "nonlinear" and case[3] == "tiles":
            profile(points, summary, label in ("tiles-gram", "tiles-outputs"))
        yield points, summary


def moving(root, mesh):
    trials = {}
    for variant in MOTION_CASES:
        result = motion(root, mesh, variant, False)
        points, fields = result
        trials[variant] = result
        if variant != "gamg":
            fixed_motion.compare_fixed(result, trials["gamg"])
        if variant == "outputs":
            direct_check(result, trials["gram"])
        # Exclude the unchanged repeat and the rejected edit from the totals.
        measured = points[:-1]
        summary = {k: points[0][k] for k in ("density", "variant", "nodes", "rows", "stored_bytes",
                                            "peak_KiB", "process_s", "sha256")}
        summary["total_s"] = measured[-1]["cumulative_s"]
        for k in ("setup_s", "mesh_s", "edit_s", "validation_s", "order_s", "solve_s",
                  "assembly_s", "volume_s", "age_s", "prescribed_s", "periodic_s", "linear_s",
                  "local_s", "factor_s", "trace_assembly_s", "trace_s", "recovery_s", "post_s",
                  "iterations", "assemblies", "h1_reuses", "batches", "factors", "symbolic",
                  "expand_s"):
            summary[k] = sum(float(p[k]) for p in measured)
        for k in ("peak_T", "trial_peak_T"):
            summary[k] = max(float(p[k]) for p in measured)
        if variant not in ("gamg", "global"):
            profile(measured, summary, variant != "amd")
            for k in ("trace_convert_s", "trace_analyse_s", "trace_factor_s", "trace_solve_s",
                      "trace_analyses", "trace_factors"):
                summary[k] = sum(float(p[k]) for p in measured)
        if variant != "gamg":
            for k in ("max_A", "torque_error", "fx_error", "fy_error", "max_flux", "max_voltage"):
                summary[k] = max(p[k] for p in measured)
        yield points, summary


def report(root, output):
    output.mkdir(parents=True, exist_ok=True)
    tables = []
    for name, source, groups in (("precision-series", concentric, matched.groups()),
                                 ("precision-motion", moving, MOVING)):
        details, summaries = [], []
        for group in groups:
            for points, summary in source(root, group):
                details.extend(points)
                summaries.append(summary)
        tables.append((name, details, summaries))
    for table in tables:
        write_tables(output, *table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["main", "ordinary", "condensed", "motion", "report"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    if args.action == "motion":
        for mesh in MOVING:
            for variant in MOTION_CASES:
                motion(args.root, mesh, variant, True)
    elif args.action == "report":
        report(args.root, args.output)
    else:
        run_series(args.root, args.action)


if __name__ == "__main__":
    main()
