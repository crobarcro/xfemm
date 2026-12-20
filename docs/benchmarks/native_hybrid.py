"""Validate cold M4 and checked warm M5 trajectories and export paired sector results."""

import argparse
import csv
import math
from pathlib import Path

from native_newton import check_tooth, valid_step

DRIVES = [(5.25, .125, -.0625, -.0625), (5.25, 5, -2.5, -2.5), (5.25, -1.25, .5, .25)]


def warm_results(base, attempt, cold, i, repeat, retry, steps):
    """One successful trajectory, plus the cost of any discarded attempt."""
    a = {k: float(v) for k, v in attempt.items() if k not in ("plan", "point")}
    if (a["seed"] != (i != 0) or a["retry"] != retry or a["trace_seed"] != (i != 0 and not repeat)
            or a["rejected_steps"] != int(retry) or a["rejected_iterations"] < 0
            or bool(a["rejected_iterations"]) != retry
            or a["iterations"] != sum(s["iterations"] for s in steps)
            or a["initial"] < 0 or (a["initial"] <= 1e-12) != repeat
            or (not repeat and not retry and a["initial"] != steps[0]["nonlinear"])):
        raise ValueError(f"{base} invalid seed decision at point {i}")
    if bool(cold) != (i != 0 and not repeat):
        raise ValueError(f"{base} missing or extra cold control at point {i}")
    keys = ("assemblies", "iterations", "residual", "max_A", "max_flux_Wb", "max_voltage_V", "torque_error_Nm")
    if cold:
        if (any(float(cold[k]) < 0 for k in keys) or float(cold["residual"]) > 1e-12
                or int(cold["assemblies"]) < 2 or int(cold["iterations"]) <= 0
                or (retry and (int(cold["assemblies"]) != len(steps) + 1
                               or int(cold["iterations"]) != a["iterations"]))):
            raise ValueError(f"{base} invalid cold comparison at point {i}")
    return {**{k: attempt[k] for k in a}, **{"cold_" + k: cold.get(k, "") for k in keys}}


def compare(root, backend, plan, tooth, warm=False):
    workload = ("warm" if warm else "hybrid") + ("-tooth" if tooth else "")
    drives = [(5.25, 0, 0, 0)] * 2 if tooth else DRIVES
    if warm and not tooth:
        drives = [DRIVES[0], *DRIVES, (5.5, -1.25, .5, .25), DRIVES[0]]
    attempt, cold = {}, {}
    base = root / f"{backend}-{plan}-{workload}"
    survey = {}
    seconds, peak = base.with_suffix(".time").read_text().split()
    if not (0 < float(seconds) <= 4200 and 0 < int(peak) < 5 * 1024**2):
        raise ValueError(f"{base} exceeded resource limit")
    points, steps, current = [], [], []
    full = None
    for line in base.with_suffix(".log").read_text().splitlines():
        if "benchmark failed" in line:
            raise ValueError(line)
        if not line.startswith(("newton_step ", "newton_check ", "tooth_check ", "warm_attempt ", "cold_check ")):
            continue
        tag, *words = line.split()
        row = dict(word.split("=", 1) for word in words)
        d = {k: float(v) for k, v in row.items() if k != "plan"}
        i = len(points)
        hybrid = full is not None
        if (i >= len(drives) or not all(map(math.isfinite, d.values()))
                or row["plan"] != ("hybrid" if hybrid else plan)):
            raise ValueError(f"{base} unexpected record at point {i}")
        repeat = warm and not tooth and i == 1
        retry = warm and not tooth and i == len(drives) - 1
        if tag in ("warm_attempt", "cold_check"):
            if not warm or d["point"] != i or current or survey or cold or bool(attempt) != (tag == "cold_check"):
                raise ValueError(f"{base} misplaced attempt at point {i}")
            if attempt:
                cold = row
            else:
                attempt = row
            continue
        if warm and not attempt:
            raise ValueError(f"{base} missing attempt at point {i}")
        if tag == "tooth_check":
            if not tooth or survey:
                raise ValueError(f"{base} unexpected tooth survey")
            check_tooth(base, d, i, len(current) + int(warm and i != 0))
            survey = row
            continue
        if d["point"] != i or (survey and tag != "newton_check"):
            raise ValueError(f"{base} out of order at point {i}")
        if tag == "newton_step":
            if (not valid_step(d, len(current)) or d["trace_entries"] <= 0 or d["iterations"] < 0
                    or d["nonlinear"] < 0):
                raise ValueError(f"{base} invalid Newton equation at point {i}")
            current.append(d)
            steps.append(dict(backend=backend, control=plan, workload=workload, **row))
            continue

        if (bool(survey) != tooth or bool(current) == repeat
                or (current and (current[0]["correction"] or not current[-1]["correction"]))
                or d["assemblies"] != len(current) + 1 or d["nodes"] != 40329
                or not 0 <= d["residual"] <= 1e-12):
            raise ValueError(f"{base} invalid solution at point {i}")
        errors = ["max_A", "max_flux_Wb", "max_voltage_V", "torque_error_Nm"]
        if hybrid:
            errors.extend(["paired_A", "paired_flux_Wb", "paired_voltage_V", "paired_torque_Nm"])
        if any(d[k] < 0 for k in errors):
            raise ValueError(f"{base} invalid absolute error at point {i}")
        domains = d["domains"] if hybrid else (7 if plan == "tiles" else 3)
        for j, step in enumerate(current):
            hits = domains if hybrid and j else 0
            if (step["loads"] != domains or step["builds"] != domains - hits
                    or step["hits"] != hits or step["schur_hits"] != hits
                    or step["schur_builds"] != domains - hits
                    or step["symbolic_hits"] != (domains if not hybrid and (i or j) else 0)):
                raise ValueError(f"{base} unexpected reuse at point {i} step {j}")
        if warm:
            row.update(warm_results(base, attempt, cold, i, repeat, retry, current))
            attempt, cold = {}, {}
        current.clear()
        row.update({k: survey.get(k, "") for k in ("current", "B0", "B1", "B2", "mu_inc1")})
        survey = {}
        if not hybrid:
            if (tuple(d[k] for k in ("angle_deg", "A", "B", "C")) != drives[i]
                    or not 0 <= d["ordinary_residual"] <= 1e-12
                    or d["retained"] != (1198 if plan == "tiles" else 762)):
                raise ValueError(f"{base} wrong ordinary or full control at point {i}")
            full = row
            continue
        if (domains != (0 if repeat else 14) or d["retained"] != 29606 or d["local"] != 25934 or d["global"] != 53816):
            raise ValueError(f"{base} wrong hybrid ownership at point {i}")
        if (d["steel"] != 33501 or not 0 <= d["saturated"] <= d["steel"]
                or (tooth and i == 1 and d["saturated"] <= float(points[0]["hybrid_saturated"]))
                or any(not 0 <= d[k] <= 1e-8 for k in ("matrix_error", "load_error", "mu_error"))):
            raise ValueError(f"{base} invalid steel check at point {i}")
        points.append(dict(backend=backend, workload=workload, **full,
                           **{"hybrid_" + k: v for k, v in row.items() if k not in ("plan", "point", "nodes")},
                           process_s=seconds, process_peak_KiB=peak))
        full = None
    if full or current or survey or attempt or cold or len(points) != len(drives):
        raise ValueError(f"{base} incomplete trajectory")
    return points, steps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--warm", action="store_true", help="check M5 seed and cold retry records")
    args = parser.parse_args()
    points, steps = [], []
    for backend in ("legacy", "petsc"):
        for plan in ("tiles", "triples"):
            for tooth in (False, True):
                cases, updates = compare(args.root, backend, plan, tooth, args.warm)
                points.extend(cases)
                steps.extend(updates)
    prefix = "native-warm" if args.warm else "native-hybrid"
    for name, rows in ((prefix + ".csv", points), (prefix + "-steps.csv", steps)):
        with (args.output / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
