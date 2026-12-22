"""Check the N6 isolated motion exports before reporting cumulative times."""

import argparse
import csv
import math
from pathlib import Path
from statistics import median

import numpy as np

from linear_sweep import sustained
from native_qualification import compare, load_export, write_tables

ANGLES = (5.25, 5.5, 5.75)
CONTROLS = ("packed", "gamg")
NODES = 240906
DENSE = (NODES, 6120)
COARSE = (101784, 5340)


def check_point(p, variant, i, *, angles=ANGLES, moving=False, mesh=DENSE):
    """Enforce the N4 gates, including the one residual-only solve after rejection."""
    d = {k: float(v) for k, v in p.items() if k != "variant"}
    repeat = i == len(angles)
    paired = moving and variant == "paired"
    direct = moving and variant in ("amd", "amd-fresh")
    exact = variant == "exact" or paired or direct
    steps = d["assemblies"] - 1
    blocks = 42 * steps if exact else 0
    builds = 42 if exact and not i else 0
    if (not all(math.isfinite(x) for x in d.values())
            or p["variant"] != variant or d["petsc"] != (variant in ("gamg", "global"))
            or d["point"] != i or d["repeat"] != repeat
            or d["angle_deg"] != (angles[-1] if repeat else angles[i])
            or (d["A"], d["B"], d["C"]) != (5, -2.5, -2.5)
            or d["seed"] != (repeat if moving else i > 0) or d["retries"]
            or d["nodes"] != mesh[0] or d["rows"] != mesh[int(exact)]
            or d["orders"] != 1 or d["materializations"]
            or d["views"] != 2 + (min(i, len(angles)-1) if moving else 0)
            or d["stored_bytes"] <= 0 or d["peak_T"] <= 0):
        raise ValueError("unexpected motion or session state")
    if direct:
        parts = sum(d[key] for key in ("trace_convert_s", "trace_analyse_s", "trace_factor_s", "trace_solve_s"))
        if (d["iterations"] or d["trace_factors"] != steps or d["trace_analyses"] != int(not repeat)
                or d["corrections"] != int(not repeat) or (d["trace_slots"] > 0) == repeat
                or (parts > 0) == repeat or parts > d["trace_s"] + 1e-9):
            raise ValueError("incorrect Cholesky work")
    elif d["iterations"] < steps or (d["iterations"] == 0) != repeat:
        raise ValueError("incorrect iterative work")
    if (steps < 0 or (steps == 0) != repeat
            or d["hits"] or d["factors"] != blocks or d["schur"] != blocks
            or d["loads"] != blocks or d["symbolic_builds"] != builds
            or d["symbolic"] != blocks - builds
            or not 0 <= d["residual"] <= 1e-12 or not 0 <= d["full_R"] <= 1e-5
            or not 0 <= d["private_R"] <= 1e-8 or not 0 <= d["trace_R"] <= 1e-5):
        raise ValueError("invalid convergence, recovery or factor reuse")
    if (any(x < 0 for k, x in d.items() if k.endswith("_s"))
            or (d["reject_check_s"] > 0) != (i == len(angles)-1)
            or (d["mesh_s"] > 0) != (i == 0) or d["mesh_s"] > d["setup_s"]
            or (i and d["setup_s"]) or d["validation_s"] > d["edit_s"]
            or d["factor_s"] > (2 if paired else 1) * d["local_s"] or d["expand_s"] > d["post_s"]
            or d["solve_s"] <= 0 or d["post_s"] <= 0
            or d["assembly_s"] + d["linear_s"] > d["solve_s"]
            or d["point_s"] < d["edit_s"] + d["solve_s"] + d["post_s"]):
        raise ValueError("invalid motion timings")


def check_anchor(first):
    # Independent of the N6 process pair. Keep the archived N4 fresh point
    # as a guard against applying the wrong motion to all three variants.
    with Path(__file__).with_name("nonlinear-motion-ring.csv").open() as f:
        ref = next(p for p in csv.DictReader(f) if
                   (p["backend"], p["point"], p["path"]) == ("legacy", "oval", "fresh"))
    for key, absolute, relative in (("Fx", 1e-6, 1e-3), ("Fy", 1e-6, 1e-3),
                                    ("torque", 1e-7, 1e-3), ("flux0", 1e-9, 1e-5),
                                    ("flux1", 1e-9, 1e-5), ("flux2", 1e-9, 1e-5)):
        value = float(ref[key])
        if abs(float(first[key.lower()]) - value) > absolute + relative * abs(value):
            raise ValueError(f"first position disagrees with N4 {key}")


def read_series(root, run, variant, *, angles=ANGLES, moving=False, mesh=DENSE):
    stem = root / f"{run}-{variant}"
    points, fields, elapsed, peak = load_export(stem, len(angles)+1, mesh[0], moving=moving)
    total = 0.
    for i, p in enumerate(points):
        try:
            check_point(p, variant, i, angles=angles, moving=moving, mesh=mesh)
            if i:
                a = fields[:, 2] if moving else fields[2:]
                change = np.max(np.abs(a[i] - a[i-1]))
                if (i == len(angles) and change != 0) or (i < len(angles) and change < 1e-7):
                    raise ValueError("unexpected field change")
        except (KeyError, ValueError) as exc:
            raise ValueError(f"{stem} point {i}: {exc}") from exc
        if i < len(angles):
            total += float(p["setup_s"]) + float(p["point_s"])
        p.update(run=run, cumulative_s=total, process_s=elapsed, peak_KiB=peak)
    if not moving:
        check_anchor(points[0])
    if total + float(points[-1]["point_s"]) + float(points[-2]["reject_check_s"]) > float(elapsed) + .01:
        raise ValueError(f"{stem} inconsistent process time")
    return points, fields


def summarize(series, *, controls=CONTROLS, moving=False):
    # Prefixes charge preparation once. A rejected edit and an unchanged
    # repeat are diagnostic controls, never additional rotor positions.
    costs = {name: [p["cumulative_s"] for p in points[:-1]]
             for name, (points, _) in series.items()}
    best = [min(pair) for pair in zip(*(costs[name] for name in controls))]
    for name, (points, _) in series.items():
        first = points[0]
        moves = [float(p["point_s"]) for p in points[1:-1]]
        kind = "move" if moving else "warm"
        lengths = {f"{label}_{kind}_s": fn(moves)
                   for label, fn in (("median", median), ("min", min), ("max", max))}
        result = dict(run=first["run"], variant=name, setup_s=first["setup_s"],
                      first_s=first["point_s"], **lengths,
                      total_s=costs[name][-1], process_s=first["process_s"],
                      peak_KiB=first["peak_KiB"], reject_check_s=points[-2]["reject_check_s"],
                      repeat_s=points[-1]["point_s"])
        for key in ("assemblies", "iterations", "factors", "symbolic"):
            result[key] = sum(int(p[key]) for p in points[:-1])
        if name in ("exact", "paired", "amd"):
            for control in controls:
                result["vs_" + control] = sustained(costs[name], costs[control]) or "none"
            result["vs_best"] = sustained(costs[name], best) or "none"
            result["ratio_to_best"] = costs[name][-1] / best[-1]
        if name in ("paired", "amd"):
            result["vs_serial"] = sustained(costs[name], costs["exact"]) or "none"
            result["ratio_to_serial"] = costs[name][-1] / costs["exact"][-1]
        yield result


def report(root, output):
    rows, totals = [], []
    for run in (1, 2):
        series = {name: read_series(root, run, name) for name in (*CONTROLS, "exact")}
        for trial in series.values():
            for control in CONTROLS:
                compare(trial, series[control], flux_limits=(1e-9, 1e-5))
            rows.extend(trial[0])
        totals.extend(summarize(series))
    write_tables(output, "motion-cost", rows, totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report(args.root, args.output)
