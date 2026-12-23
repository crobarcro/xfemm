"""Validate isolated linear series before comparing end-to-end prefix costs.

Usage: python3 native_qualification.py RESULTS OUTPUT_DIRECTORY [--sector-runs N]
Requires NumPy and SciPy. The field files are native double arrays from one build.
"""

import argparse
import csv
import math
from pathlib import Path
from statistics import median

import numpy as np

from linear_sweep import sustained


def schedule(divisor, sweep):
    if sweep == "positions":
        return [(angle, 1.25, -.625, -.625, 1.25) for angle in (0, 4, 5.25, *range(8, 61, 4))]
    drives = [(0, 0, 0, 0), (.125, -.0625, -.0625, .125), (1.25, -.625, -.625, 1.25)]
    if divisor == 1:
        drives.append((1.25, -.625, -.625, -1.25))
    drives.extend([(-1.25, .5, .25, -1.25), (5, -2.5, -2.5, 5), (0, 0, 0, 0)])
    return [(5.25, *drive) for drive in drives]


def load_export(stem, count, n, *, moving=False, max_seconds=4200):
    """Read one isolated process with shared or per-position coordinates."""
    elapsed, peak = stem.with_suffix(".time").read_text().split()
    if not (0 < float(elapsed) <= max_seconds and 0 < int(peak) < 5 * 1024**2):
        raise ValueError(f"{stem} exceeded resource limits")
    points = []
    for line in stem.with_suffix(".log").read_text().splitlines():
        if "benchmark failed" in line:
            raise ValueError(line)
        if line.startswith("qualification "):
            points.append(dict(word.split("=", 1) for word in line.split()[1:]))
    binary = stem.with_suffix(".bin")
    shape = (count, 3, n) if moving else (2 + count, n)
    if len(points) != count or binary.stat().st_size != 8 * math.prod(shape):
        raise ValueError(f"{stem} incomplete run")
    arrays = np.memmap(binary, dtype=np.float64, mode="r", shape=shape)
    if not np.isfinite(arrays).all():
        raise ValueError(f"{stem} non-finite field or coordinate")
    return points, arrays, elapsed, peak


def read_series(root, divisor, sweep, run, variant):
    path, mode = variant.split("-")
    stem = root / f"{divisor}-{run}-{variant}-{sweep}"
    expected = schedule(divisor, sweep)
    n = 240906 if divisor == 1 else 40329
    plan = "ordinary" if path in ("gamg", "packed") else path
    domains = 0 if plan == "ordinary" else (18 if plan == "triples" else 42) // divisor
    points, arrays, elapsed, peak = load_export(stem, len(expected), n)
    total = float(points[0]["setup_s"])
    for i, p in enumerate(points):
        data = {k: float(v) for k, v in p.items()
                if k not in ("plan", "mode", "sweep") and not k.startswith("name")}
        if (not all(math.isfinite(v) for v in data.values()) or p["sweep"] != sweep
                or p["plan"] != plan or p["mode"] != mode or data["point"] != i
                or tuple(data[k] for k in ("angle_deg", "A", "B", "C", "slot0")) != expected[i]
                or ("name3" in p) != (divisor == 1) or data["point_s"] < data["solve_s"] + data["post_s"]
                or data["nodes"] != n or data["views"] != 1 or data["orders"] != 1
                or data["materializations"] or data["domains"] != domains
                or data["petsc"] != (path == "gamg") or data["gamg"] != data["petsc"]
                or data["seed"] != (mode == "warm" and i > 0)
                or data["residual"] > 1e-5 or data["trace_residual"] > 1e-5
                or data["private_residual"] > 1e-8 or not data["batches"] or not data["h1_reuses"]
                or data["builds"] + data["hits"] != domains
                or data["builds"] != (domains if not i or mode == "fresh" else 0)
                or data["schur_builds"] != (0 if plan == "implicit" else data["builds"])
                or data["schur_hits"] != (0 if plan == "implicit" else data["hits"])
                or data["action_solves"] != domains * data["applications"]
                or (domains and not (data["factors"] > 0 and data["ii"] > 0))
                or (i and np.max(np.abs(arrays[i + 2] - arrays[i + 1])) < 1e-7)):
            raise ValueError(f"{stem} invalid state at point {i}")
        total += data["point_s"]
        p.update(variant=variant, run=run, cumulative_s=total, process_s=elapsed, peak_KiB=peak)
    return points, arrays


def compare(series, control, *, flux_limits=(1e-8, 1e-4)):
    points, fields = series
    ordinary, reference = control
    # L9 exports in template order and M7 in logical order. Require identical
    # coordinates before comparing every node with G5's global reference scale.
    if fields.shape != reference.shape or not np.array_equal(fields[:2], reference[:2]):
        raise ValueError("coordinate or ordering mismatch")
    for i, (p, ref) in enumerate(zip(points, ordinary)):
        scale = np.max(np.abs(reference[2+i]))
        error = np.max(np.abs(reference[2+i] - fields[2+i]))
        if scale < 1e-9 or error > 1e-7 + 1e-7 * scale:
            raise ValueError(f"point {i} field mismatch {error}")
        p["max_A"] = max(p.get("max_A", 0.), error)
    compare_outputs(points, ordinary, flux_limits=flux_limits)


def compare_outputs(points, ordinary, *, flux_limits=(1e-8, 1e-4)):
    if len(points) != len(ordinary):
        raise ValueError("different number of operating points")
    for i, (p, ref) in enumerate(zip(points, ordinary)):
        for k, absolute in (("fx", 1e-6), ("fy", 1e-6), ("torque", 1e-7)):
            delta = abs(float(p[k]) - float(ref[k]))
            if delta > absolute + 1e-3 * abs(float(ref[k])):
                raise ValueError(f"point {i} {k} mismatch {delta}")
            p[k + "_error"] = max(p.get(k + "_error", 0.), delta)
        fourth = "test_tooth" if ref.get("sweep") == "tooth" else "local_slot0"
        names = ["1", "2", "3"] + ([fourth] if "name3" in ref else [])
        for j, name in enumerate(names):
            if p[f"name{j}"] != name or abs(float(p[f"current{j}"]) - float(p[("A", "B", "C", "slot0")[j]])) >= 1e-12:
                raise ValueError(f"point {i} unexpected circuit {j}")
        for k, absolute, relative in (("current", 1e-12, 0), ("flux", *flux_limits), ("voltage", 1e-10, 1e-6)):
            deltas = []
            for j in range(len(names)):
                v = float(ref[f"{k}{j}"])
                delta = abs(float(p[f"{k}{j}"]) - v)
                if delta >= absolute + relative * abs(v):
                    raise ValueError(f"point {i} {k}{j} mismatch {delta}")
                deltas.append(delta)
            p["max_" + k] = max(p.get("max_" + k, 0.), *deltas)


def measure(root, divisor, sweep, run):
    modes = ("cold", "warm")
    controls = [f"{p}-{m}" for p in ("packed", "gamg") for m in modes]
    plans = ("tiles", "triples") if divisor == 1 else ("implicit",)
    candidates = [f"{p}-{m}" for p in plans for m in (*modes, "fresh")]
    series = {v: read_series(root, divisor, sweep, run, v) for v in controls + candidates}
    costs = {v: [p["cumulative_s"] for p in points] for v, (points, _) in series.items()}
    # Compare with the lower envelope at every prefix, including warm
    # controls. A winner may change with the length of the workload.
    best = [min(values) for values in zip(*(costs[v] for v in controls))]
    for v, (points, arrays) in series.items():
        # Keep worst errors across both backends and both seed policies.
        for name in controls:
            compare((points, arrays), series[name])
        later = [float(p["point_s"]) for p in points[1:]]
        first = points[0]
        result = dict(divisor=divisor, sweep=sweep, run=run, variant=v,
                      setup_s=first["setup_s"], first_s=first["point_s"],
                      median_s=median(later), min_s=min(later), max_s=max(later),
                      total_s=costs[v][-1], peak_KiB=first["peak_KiB"],
                      iterations=sum(int(p["iterations"]) for p in points),
                      retries=sum(int(p["retry"]) for p in points),
                      fill=float(first["factors"])/int(first["ii"]) if int(first["ii"]) else 0)
        if v in candidates:
            for name in controls:
                result["vs_" + name] = sustained(costs[v], costs[name]) or "none"
            result["vs_best"] = sustained(costs[v], best) or "none"
        yield points, result


def main(root, output, sector_runs):
    rows, summaries = [], []
    for divisor in (6, 1):
        for sweep in ("loads", "positions"):
            for run in range(1, 1 + (sector_runs if divisor == 6 else 2)):
                for points, summary in measure(root, divisor, sweep, run):
                    rows.extend(points)
                    summaries.append(summary)
    write_tables(output, "native-qualification", rows, summaries)


def write_tables(output, prefix, rows, summaries):
    for suffix, data in (("", rows), ("-summary", summaries)):
        with (output / f"{prefix}{suffix}.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for p in data for k in p)),
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sector-runs", type=int, choices=(2, 4), default=2)
    args = parser.parse_args()
    main(args.root, args.output, args.sector_runs)
