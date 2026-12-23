"""Validate complete isolated runs before comparing matched radial machines."""
import csv
import json
import math

import numpy as np
from scipy.spatial import cKDTree

import matched
from linear_sweep import sustained
from native_qualification import compare, load_export, write_tables

DRIVES = [(angle, 1.25, -.625, -.625) for angle in (5, 5.25, 11.25)]
DRIVES.extend([(11.25, 5, -2.5, -2.5), (11.25, -1.25, .5, .25), (11.25, 0, 0, 0)])


def cold_rows(root):
    controls = {}
    for run in range(1, len(matched.COLD_ORDERS) + 1):
        for density in ("coarse", "dense"):
            for div in (6, 1):
                data = matched.directory(root, density, div, "original")
                packed = {}
                for method, variant, load, _ in matched.cold_cases(div, run):
                    path = data / f"{run}-{method}-{variant}-{load}.csv"
                    with path.open() as f:
                        rows = list(csv.DictReader(f))
                    if len(rows) != (2 if variant == "warm" else 1):
                        raise ValueError(f"incomplete cold run {path}")
                    for i, p in enumerate(rows):
                        matched.check_size(p, density, div, method)
                        if ([p["density"], p["method"], p["variant"], p["load"]] !=
                                [density, method, variant, load]
                                or int(p["run"]) != run or int(p["degrees"]) != 360 // div
                                or p["backend"] != ("legacy" if variant in ("linked", "legacy", "packed-template")
                                                    else "petsc")
                                or int(p["seeded"]) != i or int(p["step"]) != i or int(p["retry"])
                                or int(p["orders"]) != 1 or not 0 < int(p["peak_KiB"]) < 5 * 1024**2
                                or not 0 < float(p["solve_s"]) < 1200
                                or (variant in ("H1", "H12") and not int(p["h1_reuses"]))
                                or (variant in ("H2", "H12") and not int(p["batches"]))):
                            raise ValueError(f"unexpected settings or retry {path}")
                        if variant == "legacy" and load == "loaded":
                            packed[method] = p
                            key = (density, div, method)
                            work = tuple(p[k] for k in ("sha256", "iterations", "assemblies", "sumA2"))
                            if controls.setdefault(key, work) != work:
                                raise ValueError(f"{path} repeated workload changed")
                        if variant == "linked":
                            for k in ("iterations", "sumA2", "sha256"):
                                if p[k] != packed[method][k]:
                                    raise ValueError(f"{path} linked/packed mismatch in {k}")
                        yield p


def check_work(d, steel, div, plan, mode, i, *, aligned=False):
    if plan == "ordinary":
        if d["builds"] or d["hits"] or d["domains"]:
            raise ValueError("ordinary control used subdomains")
        return
    domains = (18 if plan == "triples" else 42) // div
    if ((plan != "hybrid" and d["domains"] != domains)
            or d["inner_residual"] > 1e-5 or d["private_residual"] > 1e-8):
        raise ValueError("partition or recovery mismatch")
    if steel == "linear":
        if aligned and not i and plan == "tiles":
            # Matching seam coordinates can make some first-point blocks
            # exactly equal. Factor and Schur sharing are separate decisions.
            if (not 0 < d["builds"] <= d["schur_builds"] <= domains or
                    d["builds"] + d["hits"] != domains or d["applications"] or
                    d["schur_builds"] + d["schur_hits"] != domains):
                raise ValueError("unexpected aligned tile reuse")
            return
        implicit = plan == "implicit"
        if (not 0 <= d["residual"] <= 1e-5 or d["builds"] + d["hits"] != domains
                or d["builds"] != (domains if not i or mode == "fresh" else 0)
                or d["schur_builds"] != (0 if implicit else d["builds"])
                or d["schur_hits"] != (0 if implicit else d["hits"])
                or bool(d["applications"]) != implicit):
            raise ValueError("unexpected linear reuse")
    else:
        steps = d["assemblies"] - 1
        if not 0 <= d["full_residual"] <= 1e-5 or d["corrections"] != 1 or steps <= 0:
            raise ValueError("unexpected Newton result")
        if plan in ("tiles", "triples"):
            if (d["hits"] or d["builds"] != domains * steps
                    or d["symbolic_hits"] != d["builds"] - (0 if i else domains)):
                raise ValueError("unexpected Newton reuse")
        elif plan == "hybrid":
            # Hybrid numerical blocks live for one Newton attempt, including warm solves.
            if (d["domains"] != 14 or d["builds"] != 14 or d["hits"] != 14 * (steps - 1)
                    or d["symbolic_hits"]):
                raise ValueError("unexpected hybrid reuse")
        elif (d["builds"] != (domains + 1) * d["sets"] or d["budget"] != (32 if plan == "short-tiles" else 128)
              or d["discarded"] != d["budget"] * d["restarts"]):
            raise ValueError("unexpected lagged preconditioner")


def series(data, density, div, steel, case, *, counts=None, matching_seams=False, **options):
    label, prev, method, plan, mode, petsc = case
    cmd, digest = matched.series_command(data, density, div, steel, case, **options)
    stem = data / label
    if stem.with_suffix(".ok").read_text() != json.dumps([digest, cmd]):
        raise ValueError(f"unexpected inputs {stem}")
    n, triangles = counts or matched.COUNTS[density, div][method != "conventional"]
    points, arrays, elapsed, peak = load_export(stem, len(DRIVES), n)
    total = 0.
    for i, p in enumerate(points):
        if (int(p["nodes"]), int(p["triangles"])) != (n, triangles):
            raise ValueError(f"incorrect mesh {stem}")
        d = {k: float(v) for k, v in p.items() if k not in ("method", "plan", "mode", "steel")}
        if (not all(math.isfinite(v) for v in d.values())
                or (p["method"], p["plan"], p["mode"], p["steel"]) != (method, plan, mode, steel)
                or d["point"] != i or tuple(d[k] for k in ("angle_deg", "A", "B", "C")) != DRIVES[i]
                or d["petsc"] != petsc or d["gamg_reuse"] != petsc
                or d["template"] != ("--template-ordering" in cmd)
                or d["seed"] != (mode == "warm" and i > 0)
                or (method == "native" and not 0 <= d["residual"] <= (1e-12 if steel == "nonlinear" else 1e-5))
                or ("--batch-volume" in cmd and not (d["batches"] and d["h1"]))
                or sum(d[k] for k in ("air", "steel_elements", "coils", "magnets")) != d["triangles"]
                or (d["setup_s"] > 0) != (i == 0) or d["setup_s"] < d["mesh_s"]
                or not 0 < d["solve_s"] + d["post_s"] <= d["point_s"]):
            raise ValueError(f"unexpected measurement {stem} point {i}")
        check_work(d, steel, div, plan, mode, i, aligned=matching_seams or options.get("sector_reference", False))
        total += d["setup_s"] + d["point_s"]
        p.update(density=density, degrees=360 // div, variant=label, previous=prev, sha256=digest,
                 cumulative_s=total, process_s=elapsed, peak_KiB=peak)
    if total > float(elapsed) + .01:
        raise ValueError(f"bad process clock {stem}")
    return points, arrays


def compare_mesh(trial, reference):
    """Check a bijection before reordering fields. Never interpolate onto a redraw."""
    p, f = trial
    q, g = reference
    if f.shape != g.shape or any(p[0][k] != q[0][k] for k in ("air", "steel_elements", "coils", "magnets")):
        raise ValueError("different triangulations")
    distances, index = cKDTree(f[:2].T).query(g[:2].T)
    if distances.max() > 1e-12 or len(np.unique(index)) != len(index):
        raise ValueError("different node sets")
    aligned = f[:, index]
    aligned[:2] = g[:2]
    compare((p, aligned), reference)
    for row in p:
        row.update(max_xy_m=distances.max())


def physical(trial, baseline):
    for row, ref in zip(trial, baseline):
        for k in ("torque", "fx", "fy"):
            row["redraw_" + k] = float(row[k]) - float(ref[k])
        for k in ("flux", "voltage"):
            row["redraw_" + k] = max(abs(float(row[k + str(i)]) - float(ref[k + str(i)])) for i in range(3))


def summarize(points, costs, previous):
    p = points[0]
    result = {k: p[k] for k in ("density", "degrees", "steel", "variant", "previous", "nodes", "triangles",
                                "air", "steel_elements", "coils", "magnets", "rows", "peak_KiB",
                                "stored_bytes", "expanded_bytes", "process_s")}
    for k in ("setup_s", "order_s", "mesh_s", "point_s", "solve_s", "post_s", "assembly_s", "volume_s", "linear_s",
              "factor_s", "local_s", "trace_s", "recovery_s", "builds", "hits", "symbolic_hits", "iterations",
              "assemblies", "seed"):
        result[k] = sum(float(row[k]) for row in points) if k in p else ""
    result["total_s"] = points[-1]["cumulative_s"]
    for k in ("max_A", "torque_error", "fx_error", "fy_error", "max_flux", "max_voltage",
              "redraw_torque", "redraw_fx", "redraw_fy", "redraw_flux", "redraw_voltage"):
        result[k] = max(abs(float(row[k])) for row in points) if k in p else ""
    if p["variant"] != "untiled":
        for label in ("untiled", "previous"):
            control = costs[previous if label == "previous" else "untiled"]
            result["vs_" + label] = result["total_s"] / control[-1] - 1
            result["ahead_" + label] = sustained(costs[p["variant"]], control) or "none"
    return result


def measure(root, density, div, steel):
    data = matched.directory(root, density, div, steel)
    costs = {}
    for case in matched.series_cases(steel, div):
        label, previous = case[:2]
        points, f = series(data, density, div, steel, case)
        if label == "untiled":
            redraw = points
        elif label == "expanded":
            reference = points, f
        else:
            compare_mesh((points, f), reference)
        if label != "untiled":
            physical(points, redraw)
        costs[label] = [row["cumulative_s"] for row in points]
        summary = summarize(points, costs, previous)
        if case[3] != "ordinary":
            controls = [costs[name] for name, _, _, plan, *_ in matched.series_cases(steel, div)
                        if plan == "ordinary"]
            best = [min(prefix) for prefix in zip(*controls)]
            summary["ahead_best_ordinary"] = sustained(costs[label], best) or "none"
            summary["vs_best_ordinary"] = costs[label][-1] / best[-1] - 1
        yield points, summary


def report(root, output):
    matched.write(output / "matched-cold.csv", list(cold_rows(root)))
    rows, totals = [], []
    for group in matched.groups():
        for points, summary in measure(root, *group):
            rows.extend(points)
            totals.append(summary)
    write_tables(output, "matched-series", rows, totals)
