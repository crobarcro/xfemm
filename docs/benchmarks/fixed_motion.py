"""Prepare and validate the fixed-eccentricity extension of the N6 ring."""

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy.interpolate import CubicSpline

from motion_cost import COARSE, DENSE, read_series, summarize
from native_qualification import compare, write_tables

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "mfemm/testing/radial_machine/data/radial_machine_tiled.json"
STEEL = "Carbon steel forgings, annealed"
MAGNET = "NdFeB 10 MGOe (Bonded)"
LIMIT = 2.4130442131136016
ANGLES = tuple(i * 3.75 for i in range(9))
CONTROLS = ("packed", "gamg", "global")


def material(library, name):
    """Read just the two named DC records. No curve fitting or extrapolation."""
    text = library.read_text(encoding="latin1")
    blocks = [b.split("<EndBlock>")[0] for b in text.split("<BeginBlock>")[1:]
              if f'<BlockName> = "{name}"' in b.split("<EndBlock>")[0]]
    if len(blocks) != 1:
        raise ValueError(f"expected a single {name} in {library}")
    block = blocks[0]
    fields = dict(re.findall(r"<(\w+)>\s*=\s*(.+)", block))
    if (float(fields["LamFill"]) != 1. or
            any(float(fields[key]) for key in ("H_cAngle", "J_re", "J_im", "d_lam", "Phi_h",
                                                "Phi_hx", "Phi_hy", "LamType", "NStrands", "WireD"))):
        raise ValueError("unexpected lamination, bias or winding")
    props = dict(name=name, muX=float(fields["Mu_x"]), muY=float(fields["Mu_y"]),
                 Hc=float(fields["H_c"]), sigma=float(fields["Sigma"]), lamD=0,
                 phiH=0., phiHx=0, phiHy=0, lamType=0, lamFill=1, strands=0, wireD=0)
    points = [list(map(float, row.split())) for row in block.splitlines()
              if row.strip() and not row.strip().startswith("<")]
    if len(points) != int(fields["BHPoints"]):
        raise ValueError("incomplete material record")
    if points:
        props["bh"] = points
    return props


def validate_curve(points):
    bh = np.array(points, dtype=float)
    if (bh.shape != (29, 2) or not np.isfinite(bh).all() or bh[0].any()
            or np.any(np.diff(bh, axis=0) <= 0) or bh[-1, 0] != LIMIT):
        raise ValueError("invalid DC B-H table")
    # Check the full natural spline, including each quadratic derivative's
    # interior extremum, independently of xfemm's slope calculation.
    b, h = bh.T
    curve = CubicSpline(b, h, bc_type="natural")
    critical = curve.derivative(2).roots(extrapolate=False)
    test = np.r_[b, critical[np.isfinite(critical)]]
    if not np.all(curve(test, 1) > 0.) or not np.allclose(curve(b), h, rtol=1e-12):
        raise ValueError("non-monotone steel interpolation")
    return float(curve(test, 1).min())


def recipe():
    if hashlib.sha256(FIXTURE.read_bytes()).hexdigest() != (
            "5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08"):
        raise ValueError("unexpected ring fixture")
    data = FIXTURE.read_text()
    for old, new in (("NdFeB 40 MGOe", MAGNET), ("1117 Steel", STEEL)):
        data = data.replace(json.dumps(old), json.dumps(new))
    model = json.loads(data)
    for index, name in enumerate((MAGNET, STEEL), 1):
        props = material(ROOT / "mfemm/matlib.dat", name)
        if props != material(ROOT / "cfemm/femmcli/release/matlib.dat", name):
            raise ValueError(f"material library mismatch for {name}")
        if model["materials"][index]["name"] != name:
            raise ValueError("unexpected material order")
        model["materials"][index] = props
    points = model["materials"][2]["bh"]
    minimum = validate_curve(points)
    digest = hashlib.sha256(json.dumps(points, separators=(",", ":")).encode()).hexdigest()
    if digest != "f17a7cea7ee27247ba8db600e8c9b740104e90fe48b0ab44732df71620b7d4bb":
        raise ValueError("unrecognised steel table")
    print(f"{STEEL}, {len(points)} points, minimum dH/dB {minimum:.6f} A/(m T)")
    data = json.dumps(model).encode()
    if hashlib.sha256(data).hexdigest() != (
            "e4370c53e86cdd147040233fc5ec9d4c59884b970cde91872b772b1979e8067b"):
        raise ValueError("unexpected ring materials or encoding")
    return data


def check_coordinates(origin, current, degrees):
    """Check the world-fixed vector in the co-rotating drawing."""
    angle = np.deg2rad(degrees)
    shift = 50e-6 * np.array([np.cos(angle)-1., -np.sin(angle)])
    # Leave a margin for the offset and ovality on either side of the collar.
    radius = np.hypot(*origin)
    solid = radius < .0563
    fixed = radius > .0572
    if not solid.any() or not fixed.any():
        raise ValueError("missing rotor or stator")
    delta = current - origin
    # In the taper the change is some fraction of the same vector.
    scale = np.clip((shift @ delta) / (shift @ shift), 0., 1.)
    scale[solid] = 1.
    scale[fixed] = 0.
    if np.max(np.abs(delta - shift[:, None] * scale)) > 1e-12:
        raise ValueError("unexpected stator-fixed motion")


def check_settings(p):
    if (int(p["global"]) != (p["variant"] == "global")
            or p["reusable_gamg"] != p["petsc"]
            or int(p["h1_reuses"]) <= 0 or int(p["batches"]) <= 0
            or not 0 < float(p["volume_s"]) <= float(p["assembly_s"])
            or not 0 < float(p["trial_peak_T"]) <= LIMIT or float(p["peak_T"]) > LIMIT
            or float(p["min_area_ratio"]) <= 0 or float(p["clearance_m"]) <= 0):
        raise ValueError("unexpected solver, steel range or mesh quality")


def read_fixed(root, run, name, *, mesh=DENSE):
    points, fields = read_series(root, run, name, angles=ANGLES, moving=True, mesh=mesh)
    for i, p in enumerate(points):
        check_settings(p)
        if 0 < i < len(ANGLES):
            check_coordinates(fields[0, :2], fields[i, :2], ANGLES[i])
    if not np.array_equal(fields[-1], fields[-2]):
        raise ValueError("changed geometry or field after rejection")
    return points, fields


def compare_fixed(trial, control):
    points, fields = trial
    reference, arrays = control
    for i, p in enumerate(points):
        compare(([p], fields[i]), ([reference[i]], arrays[i]), flux_limits=(1e-9, 1e-5))


def check_pairs(trial, serial):
    points, fields = trial
    reference, arrays = serial
    if not np.array_equal(fields.view(np.uint64), arrays.view(np.uint64)):
        raise ValueError("non-deterministic paired coordinates or field")
    for p, ref in zip(points, reference):
        # The trace insertion sequence and every subsequent operation
        # are serial. Reject even a small change to the Newton trajectory.
        for key in ("assemblies", "iterations", "residual", "full_R", "trace_R", "private_R",
                    "fx", "fy", "torque", "peak_T", "trial_peak_T", "flux0", "flux1", "flux2"):
            if p[key] != ref[key]:
                raise ValueError(f"paired {key} changed at {p['angle_deg']} degrees")
        pairs = int(p["pairs"])
        a, b, imbalance, wall = (float(p[key]) for key in
                                  ("caller_s", "helper_s", "imbalance_s", "local_s"))
        if (pairs != 21 * (int(p["assemblies"]) - 1) or max(a, b) > wall
                or (pairs and min(a, b) <= 0) or (not pairs and (a or b or imbalance))
                or not abs(a-b)-1e-9 <= imbalance <= a+b+1e-9):
            raise ValueError("invalid paired work")


PROFILE_TIMES = ("age_s", "prescribed_s", "periodic_s", "residual_s", "mat_begin_s", "mat_end_s")
PROFILE_COUNTS = ("prescribed", "periodic_pairs", "mat_assemblies", "mat_mallocs")


def check_trajectory(trial, before):
    """An assembly optimisation must preserve even the residual-only repeat."""
    points, fields = trial
    reference, arrays = before
    if not np.array_equal(fields.view(np.uint64), arrays.view(np.uint64)):
        raise ValueError("assembly changed geometry or field")
    for p, ref in zip(points, reference):
        for key in ("variant", "assemblies", "iterations", "residual", "fx", "fy", "torque",
                    "peak_T", "trial_peak_T", "h1_reuses", "batches", "mat_assemblies",
                    "current0", "current1", "current2", "flux0", "flux1", "flux2",
                    "voltage0", "voltage1", "voltage2"):
            if p[key] != ref[key]:
                raise ValueError(f"assembly changed {key}")


def check_preallocation(trial, before):
    check_trajectory(trial, before)
    for p, ref in zip(trial[0], before[0]):
        for q in (p, ref):
            parts = sum(float(q[k]) for k in ("volume_s", "age_s", "prescribed_s", "periodic_s"))
            if (parts > float(q["assembly_s"]) + 1e-9 or int(q["periodic_pairs"])
                    or int(q["prescribed"]) != 720 * int(q["assemblies"])
                    or int(q["mat_assemblies"]) != int(q["prescribed"]) + int(q["assemblies"])
                    or float(q["age_s"]) <= 0 or float(q["mat_end_s"]) <= 0):
                raise ValueError("inconsistent PETSc ring profile")
        if not 0 <= int(p["mat_mallocs"]) < int(ref["mat_mallocs"]):
            raise ValueError("no reduction in matrix reallocations")


def check_boundary(trial, before, *, mesh=DENSE):
    check_trajectory(trial, before)
    bandwidth = {DENSE: 212476, COARSE: 91665}[mesh]
    for p, ref in zip(trial[0], before[0]):
        for key in ("full_R", "private_R", "trace_R", "bandwidth", "segment_values"):
            if p[key] != ref[key]:
                raise ValueError(f"segment elimination changed {key}")
        for q in (p, ref):
            if (int(q["bandwidth"]) != bandwidth or int(q["periodic_pairs"])
                    or int(q["segment_values"]) != 720 * int(q["assemblies"])
                    or q["segment_values"] != q["prescribed"]
                    or not 0 < float(q["segment_s"]) <= float(q["prescribed_s"]) <= float(q["assembly_s"])):
                raise ValueError("inconsistent packed boundary profile")


def report(root, output, *, paired=False, mesh=DENSE, profile=None):
    if (root / "stator.json").read_bytes() != recipe():
        raise ValueError("incorrect ring input")
    rows, totals = [], []
    previous = {}
    for run in (1, 2):
        series = {name: read_fixed(root, run, name, mesh=mesh) for name in (*CONTROLS, "exact")}
        if profile == "amd":
            series["amd"] = read_fixed(root, run, "amd", mesh=mesh)
            compare_fixed(series["amd"], series["exact"])
        elif paired or profile:
            series["paired"] = read_fixed(root, run, "paired", mesh=mesh)
            check_pairs(series["paired"], series["exact"])
            if previous:
                check_pairs(series["paired"], previous["paired"])
        if profile in ("assembly", "boundary"):
            names = ("gamg", "global") if profile == "assembly" else ("packed", "exact", "paired")
            for name in names:
                before = read_fixed(root / "before", run, name, mesh=mesh)
                if profile == "assembly":
                    check_preallocation(series[name], before)
                else:
                    check_boundary(series[name], before, mesh=mesh)
                    if name == "paired":
                        check_pairs(before, series["before-exact"])
                for p in before[0]:
                    p["variant"] = "before-" + name
                series["before-" + name] = before
        for name, trial in series.items():
            for control in CONTROLS:
                compare_fixed(trial, series[control])
            if previous:
                compare_fixed(trial, previous[name])
            rows.extend(trial[0])
        for result in summarize(series, controls=CONTROLS, moving=True):
            points = series[result["variant"]][0][:-1]
            for key in ("edit_s", "solve_s", "assembly_s", "volume_s", "linear_s", "local_s",
                        "factor_s", "trace_assembly_s", "trace_s", "recovery_s", "post_s"):
                result[key] = sum(float(p[key]) for p in points)
            if result["variant"] == "amd":
                for key in ("trace_analyses", "trace_factors", "corrections"):
                    result[key] = sum(int(p[key]) for p in points)
                result["trace_slots"] = max(int(p["trace_slots"]) for p in points)
                for key in ("trace_convert_s", "trace_analyse_s", "trace_factor_s", "trace_solve_s"):
                    result[key] = sum(float(p[key]) for p in points)
            if profile:
                for key in PROFILE_TIMES:
                    result[key] = sum(float(p[key]) for p in points)
                for key in PROFILE_COUNTS:
                    result[key] = sum(int(p[key]) for p in points)
            if profile == "boundary":
                result["segment_s"] = sum(float(p["segment_s"]) for p in points)
                result["segment_values"] = sum(int(p["segment_values"]) for p in points)
            if result["variant"] in ("paired", "before-paired"):
                result["pairs"] = sum(int(p["pairs"]) for p in points)
                for key in ("caller_s", "helper_s", "imbalance_s"):
                    result[key] = sum(float(p[key]) for p in points)
                if result["variant"] == "paired":
                    result["target_met"] = int(result["ratio_to_serial"] <= .9 and
                                               result["ratio_to_best"] < 1.)
            totals.append(result)
        previous = series
    if profile == "amd":
        # The runner ends with a fresh process at 30 degrees and its
        # unchanged repeat. Keep these out of all timed sweep summaries.
        fresh = read_series(root, 2, "amd-fresh", angles=(ANGLES[-1],), moving=True, mesh=mesh)
        for point in fresh[0]:
            check_settings(point)
        for name in ("amd", "exact", *CONTROLS):
            points, fields = previous[name]
            compare_fixed(fresh, (points[-2:], fields[-2:]))
        if not np.array_equal(fresh[1], previous["amd"][1][-2:]):
            raise ValueError("AMD endpoint depends on previous positions")
        rows.extend(fresh[0])
    prefix = ("coarse-paired-motion" if paired else "coarse-motion") if mesh == COARSE else (
        "paired-motion" if paired else "fixed-motion")
    prefixes = {"amd": "coarse-newton-amd" if mesh == COARSE else "newton-amd",
                "assembly": "petsc-assembly",
                "boundary": "coarse-packed-boundary" if mesh == COARSE else "packed-boundary"}
    write_tables(output, prefixes.get(profile, prefix), rows, totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["prepare", "report", "o2", "assembly", "boundary", "amd"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--coarse", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.mode == "prepare":
        data = recipe()
        print("stator.json SHA-256", hashlib.sha256(data).hexdigest())
        (args.root / "stator.json").write_bytes(data)
    else:
        profile = args.mode if args.mode in ("assembly", "boundary", "amd") else None
        if profile == "assembly" and args.coarse:
            parser.error("the PETSc assembly comparison uses the dense ring")
        report(args.root, args.output or args.root, paired=args.mode == "o2",
               mesh=COARSE if args.coarse else DENSE, profile=profile)
