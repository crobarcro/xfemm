"""Cross-check the 5 degree torque zero with an independently drawn sector."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import matched
from native_qualification import load_export

sys.path.insert(0, str(matched.DATA.parent.resolve()))
from refine_g5_5_fixture import refine

# Diameter cap near the gap in metres, maximum arc step in degrees.
LEVELS = [(0.0008, 0.25), (0.0004, 0.125), (0.0002, 0.0625), (0.0001, 0.03125)]
ANGLES = (4.75, 5., 5.25)


def geometry(diameter, arc, tiled):
    if not tiled:
        source = matched.drawing(6, angle=20).decode().splitlines()
        return refine(source, arc, diameter).encode()
    # Same radial bands and controls as refine_g5_5_fixture.refine.
    model = json.loads(matched.tiled(angle=20))
    area = math.pi * (diameter/2)**2
    for tile in model["tiles"]:
        geom = tile["geometry"]
        for edge in geom["arcs"]:
            node = geom["nodes"][edge["n0"]]
            if edge.get("boundary") == tile["airGapBoundary"]:
                edge["maxSegDegrees"] = arc
            elif .049 < math.hypot(node["x"], node["y"]) < .061:
                edge["maxSegDegrees"] = min(edge["maxSegDegrees"], arc)
        for label in geom["labels"]:
            if .048 < math.hypot(label["x"], label["y"]) < .060:
                prior = label["maxArea"]
                label["maxArea"] = min(prior, area) if prior > 0 else area
    return json.dumps(model).encode()


def measure(root, level, tiled, read_only):
    diameter, arc = LEVELS[level]
    method = "native" if tiled else "conventional"
    stem = root / f"{level}-{method}"
    source = stem.with_suffix(".json" if tiled else ".fem")
    data = geometry(diameter, arc, tiled)
    if not read_only:
        print(stem, flush=True)
        source.write_bytes(data)
        env = dict(os.environ, XFEMM_SOLVER_BACKEND="petsc", OMP_NUM_THREADS="1",
                   OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000")
        cmd = [matched.i1.BENCH, "--method", method, "--instance-divisor", "6",
               "--tiled" if tiled else "--redraw", str(source), "--torque-refinement",
               "--matched", "nonlinear", "ordinary", "cold", str(stem.with_suffix(".bin"))]
        with stem.with_suffix(".log").open("w") as log:
            subprocess.run([os.getenv("TIME_BIN", "/usr/bin/time"), "-o", str(stem.with_suffix(".time")),
                            "-f", "%e %M", "timeout", "-k", "30s", "70m", *cmd],
                           stdout=log, stderr=subprocess.STDOUT, check=True, env=env)
    if source.read_bytes() != data:
        raise ValueError(f"changed geometry for {stem}")
    # Two coordinate vectors followed by one potential per operating point.
    n = stem.with_suffix(".bin").stat().st_size // (8 * (2 + 2 * len(ANGLES)))
    rows, _, _, _ = load_export(stem, 6, n)
    for i, p in enumerate(rows):
        drive = (0., 0., 0.) if i < 3 else (1.25, -.625, -.625)
        if (int(p["point"]) != i or p["method"] != method or p["steel"] != "nonlinear"
                or p["mode"] != "cold" or int(p["seed"]) or not int(p["petsc"])
                or int(p["nodes"]) != n or int(p["age_intervals"]) < 60/arc-1.e-8
                or (tiled and not 0 <= float(p["residual"]) <= 1.e-12)
                or tuple(float(p[k]) for k in ("A", "B", "C")) != drive
                or float(p["angle_deg"]) != ANGLES[i % 3]
                or not all(math.isfinite(float(p[k])) for k in ("torque","flux0","flux1","flux2"))):
            raise ValueError(f"unexpected solve {stem} point {i}")
        p["sha256"] = hashlib.sha256(data).hexdigest()
    return rows


def study(root, output, read_only):
    root.mkdir(parents=True, exist_ok=True)
    rows = []
    for i, (diameter, arc) in enumerate(LEVELS):
        control, tiled = (measure(root, i, t, read_only) for t in (False, True))
        for x, y in zip(control, tiled):
            row = dict(diameter_m=diameter, arc_deg=arc, angle_deg=x["angle_deg"], A=x["A"], B=x["B"], C=x["C"])
            for label, p in (("drawing", x), ("tiled", y)):
                for key in ("nodes", "triangles", "age_intervals", "torque", "flux0", "flux1", "flux2", "sha256"):
                    row[label+"_"+key] = p[key]
            a, b = float(x["torque"]), float(y["torque"])
            row.update(torque_delta=abs(a-b), torque_limit=.02 + .15*max(abs(a), abs(b)))
            rows.append(row)
    matched.write(output / "torque-refinement.csv", rows)
    if any(r["torque_delta"] > r["torque_limit"] for r in rows[-6:]):
        raise ValueError("finest sector torque exceeds G5.8 AGE tolerance")


def independent(log, output):
    """Extract the existing G5.8 CTest comparisons without rerunning any solve."""
    rows = []
    states = {(0., 0.), (2.5, 0.), (5., 1.25), (5., -1.25)}
    quantities = {"A_Wb/m", "air_B_T", "air_H_A/m", "coil_B_rms_T", "circuit_Wbturn",
                  "winding_Wbturn", "energy_J", "coenergy_J", "AGE_torque_Nm",
                  "rotor_torque_Nm", "AGE_force_N", "rotor_force_N"}
    expected = {(a, i, path, q) for a, i in states
                for path in ("native", "materialized") for q in quantities}
    text = log.read_text()
    state = {}
    for line in text.splitlines():
        record = line.partition("G5.8 ")[2]
        if record.startswith("compare "):
            state = dict(w.split("=") for w in record.split()[1:])
        elif record.startswith("path="):
            row = dict(state, **dict(w.split("=") for w in record.split()))
            expected.remove((float(row["angle_deg"]), float(row["local_A"]),
                             row["path"], row["observable"]))
            if not 0 <= float(row["max_delta"]) <= float(row["initial_limit"]):
                raise ValueError(f"failed comparison {row}")
            rows.append(row)
    if expected or "G5.8 asymmetric_delta_B_T" not in text or "G5.5 PASS" not in text:
        raise ValueError(f"incomplete independent full-ring test {log}")
    matched.write(output / "tangle-full-redraw.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    parser.add_argument("--report-only", action="store_true")
    parser.add_argument("--independent-log", type=Path, help="verbose G5.8 CTest transcript")
    args = parser.parse_args()
    study(args.root, args.output, args.report_only)
    if args.independent_log:
        independent(args.independent_log, args.output)
