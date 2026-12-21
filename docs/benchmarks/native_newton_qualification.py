"""Validate isolated M7 sector runs before comparing costs with ordinary controls."""

import argparse
import math
from pathlib import Path
from statistics import median

import numpy as np

from linear_sweep import sustained
from native_qualification import compare, load_export, write_tables

ORDINARY = ("packed", "global", "gamg")
CANDIDATES = ("tiles", "triples", "tiles-gamg", "triples-gamg", "hybrid", "hybrid-gamg",
              "lagged-tiles", "lagged-triples", "short-tiles", "short-triples")
MODES = ("cold", "warm")
LIGHT = (5.25, .125, -.0625, -.0625, 0)
DRIVES = {
    "phase": (LIGHT, LIGHT, (5.25, 5, -2.5, -2.5, 0), (5.25, -1.25, .5, .25, 0),
              (5.5, -1.25, .5, .25, 0), LIGHT),
    "tooth": ((5.25, 0, 0, 0, 5), (5.25, 0, 0, 0, -5)),
}


def check_work(d, path, i, repeat):
    """Check setup and discarded work independently of elapsed time."""
    solves = int(d["assemblies"]) - 1
    if (solves < 0 or (solves == 0) != repeat or d["iterations"] < solves or (d["iterations"] == 0) != repeat
            or d["retry"] or d["rejected_iterations"] or d["rejected_assemblies"]):
        raise ValueError("unexpected convergence or cold retry")
    if repeat and any(d[k] for k in ("corrections", "builds", "hits", "symbolic_hits", "restarts",
                                     "discarded", "applications", "products", "sets")):
        raise ValueError("unexpected linear work on exact repeat")
    if path in ORDINARY:
        if any(d[k] for k in ("builds", "hits", "retained", "domains", "sets", "applications",
                              "symbolic_hits", "budget", "restarts", "discarded")):
            raise ValueError("ordinary control used condensation")
        return
    path = path.removesuffix("-gamg")
    hybrid = path == "hybrid"
    domains, retained = (14, 29606) if hybrid else (3, 762) if path.endswith("triples") else (7, 1198)
    budget = 32 if path.startswith("short-") else 128 if path.startswith("lagged-") else 0
    if (d["budget"] != budget or d["retained"] != retained or d["domains"] != (0 if repeat else domains)
            or d["corrections"] != int(not repeat) or not 0 <= d["full_residual"] <= 1e-5
            or not 0 <= d["private_residual"] <= 1e-8 or not 0 <= d["inner_residual"] <= 1e-5):
        raise ValueError("wrong partition, correction or equation residual")
    if budget:
        if (d["sets"] != int(not repeat) + d["restarts"] or d["sets"] > solves
                or d["builds"] != (domains + 1) * d["sets"] or d["hits"] or d["symbolic_hits"]
                or d["discarded"] != d["restarts"] * budget or d["discarded"] > d["iterations"]
                or d["applications"] != d["iterations"]
                or d["products"] != d["iterations"] + solves + int(d["seed"] and not repeat)
                or bool(d["lagged_bytes"]) == repeat or bool(d["pc_setup_s"]) == repeat
                or bool(d["discarded_s"]) != bool(d["restarts"])
                or d["overlap_bytes"] != d["lagged_bytes"] * (2 if d["restarts"] else 1)):
            raise ValueError("invalid PCG restart, factor or product counts")
    else:
        builds = int(not repeat) if hybrid else solves
        symbolic = 0 if hybrid else (solves - int(i == 0)) * domains
        if (d["builds"] != domains * builds or d["hits"] != domains * (solves - builds)
                or d["symbolic_hits"] != symbolic or d["applications"] or d["sets"]
                or d["discarded"] or d["restarts"]
                or bool(d["trace_s"]) == repeat or bool(d["local_s"]) == repeat):
            raise ValueError("invalid exact factor or reuse counts")


def read_series(root, sweep, run, variant):
    path, mode = variant.rsplit("-", 1)
    stem = root / f"newton-{run}-{variant}-{sweep}"
    drives = DRIVES[sweep]
    points, arrays, elapsed, peak = load_export(stem, len(drives), 40329)
    plan = "ordinary" if path in ORDINARY else path.removesuffix("-gamg")
    petsc = path in ("global", "gamg") or path.endswith("-gamg")
    total = float(points[0]["setup_s"])
    for i, (p, drive) in enumerate(zip(points, drives)):
        d = {k: float(v) for k, v in p.items() if k not in ("plan", "mode", "sweep") and not k.startswith("name")}
        repeat = mode == "warm" and sweep == "phase" and i == 1
        if (not all(math.isfinite(v) for v in d.values())
                or any(v < 0 for k, v in d.items() if k.endswith("_s"))
                or (p["plan"], p["sweep"], p["mode"]) != (plan, sweep, mode)
                or d["point"] != i or d["nodes"] != 40329 or d["views"] != 1 or d["orders"] != 1
                or d["materializations"] or d["petsc"] != petsc or d["gamg"] != petsc
                or d["template"] != (path != "global") or d["seed"] != (mode == "warm" and i > 0)
                or d["batches"] <= 0 or d["h1_reuses"] <= 0 or not 0 <= d["residual"] <= 1e-12
                or tuple(d[k] for k in ("angle_deg", "A", "B", "C", "slot0")) != drive
                or ("name3" in p) != (sweep == "tooth") or math.hypot(d["fx"], d["fy"]) <= 1e-6
                or abs(d["torque"]) <= 1e-7 or d["point_s"] < d["solve_s"] + d["post_s"]
                or d["solve_s"] < d["assembly_s"] + d["linear_s"] or d["post_s"] <= 0
                or d["setup_s"] != float(points[0]["setup_s"]) or d["setup_s"] < d["mesh_s"] + d["sync_s"]):
            raise ValueError(f"{stem} invalid state at point {i}")
        try:
            check_work(d, path, i, repeat)
        except ValueError as e:
            raise ValueError(f"{stem} point {i}: {e}") from e
        if repeat and not np.array_equal(arrays[2], arrays[3]):
            raise ValueError(f"{stem} exact repeat changed field")
        total += d["point_s"]
        p.update(variant=variant, run=run, cumulative_s=total, process_s=elapsed, peak_KiB=peak)
    if total > float(elapsed) + .01:
        raise ValueError(f"{stem} series exceeds process time")
    return points, arrays


def measure(root, sweep, run):
    controls = [f"{path}-{mode}" for path in ORDINARY for mode in MODES]
    series = {f"{path}-{mode}": read_series(root, sweep, run, f"{path}-{mode}")
              for path in ORDINARY + CANDIDATES for mode in MODES}
    costs = {v: [p["cumulative_s"] for p in points] for v, (points, _) in series.items()}
    best = [min(values) for values in zip(*(costs[v] for v in controls))]
    for v, (points, fields) in series.items():
        for name in controls:
            compare((points, fields), series[name])
        first = points[0]
        result = dict(run=run, variant=v, sweep=sweep, setup_s=first["setup_s"], first_s=costs[v][0],
                      later_median_s=median(float(p["point_s"]) for p in points[1:]),
                      total_s=costs[v][-1], process_s=first["process_s"], peak_KiB=first["peak_KiB"])
        for k in ("solve_s", "post_s", "assembly_s", "linear_s", "local_s", "factor_s", "trace_assembly_s",
                  "trace_s", "recovery_s", "pc_setup_s", "snapshot_s", "discarded_s"):
            result[k] = sum(float(p[k]) for p in points)
        for k in ("assemblies", "iterations", "builds", "hits", "symbolic_hits", "sets", "restarts", "discarded"):
            result[k] = sum(int(p[k]) for p in points)
        for k in ("residual", "max_A", "max_flux", "max_voltage", "max_current", "fx_error", "fy_error",
                  "torque_error", "overlap_bytes"):
            result[k] = max(float(p[k]) for p in points)
        if v not in controls:
            for name in controls:
                result["vs_" + name] = sustained(costs[v], costs[name]) or "none"
            result["vs_best"] = sustained(costs[v], best) or "none"
        yield points, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows, summaries = [], []
    for run in (1, 2):
        for sweep in DRIVES:
            for points, result in measure(args.root, sweep, run):
                rows.extend(points)
                summaries.append(result)
    write_tables(args.output, "native-newton-qualification", rows, summaries)


if __name__ == "__main__":
    main()
