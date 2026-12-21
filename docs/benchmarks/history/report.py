"""Check both execution orders before publishing any speedup."""
import argparse
import math
from pathlib import Path

import numpy as np

from replay import controls, digest, groups, identity, matched
from matched_report import DRIVES, compare_mesh, physical, series
from native_qualification import compare, load_export, write_tables


def ordinary(root, data, group, label):
    density, div, steel = group
    stem = data / label
    drawing, = data.glob("*.fem")
    if stem.with_suffix(".ok").read_text() != identity(root, stem, drawing):
        raise ValueError(f"wrong input or executable {stem}")
    n, m = matched.COUNTS[density, div][0]
    points, fields, wall, peak = load_export(stem, len(DRIVES), n, max_seconds=14400)
    if stem.with_suffix(".tri").stat().st_size != m * 5 * 4:
        raise ValueError(f"incomplete triangles {stem}")
    total = 0.
    for i, p in enumerate(points):
        matched.check_size(p, density, div, "conventional")
        d = {k: float(v) for k, v in p.items()}
        if (not all(map(math.isfinite, d.values())) or d["point"] != i
                or d["angle_deg"] != DRIVES[i][0]
                or (d["setup_s"] > 0) != (i == 0) or d["setup_s"] < d["mesh_s"]
                or not 0 < d["solve_s"] + d["post_s"] <= d["point_s"]
                or (label != "raw" and (d["circuits"] != 3
                    or tuple(d[k] for k in "ABC") != DRIVES[i][1:]))):
            raise ValueError(f"bad point {stem} {i}")
        total += d["setup_s"] + d["point_s"]
        p.update(density=density, degrees=360 // div, steel=steel, variant=label,
                 sha256=digest(drawing), cumulative_s=total, process_s=wall, peak_KiB=peak)
    if total > float(wall) + .01:
        raise ValueError(f"bad clock {stem}")
    return points, fields


def coupling(path):
    with path.open() as f:
        for i, (angle, *_) in enumerate(DRIVES):
            point, inner, outer, a, b, n = map(float, next(f).split())
            rows = np.array([list(map(float, next(f).split())) for _ in range(int(n))])
            if ((point, inner, outer) != (i, angle, 0) or rows.shape != (n, 8)
                    or not np.isfinite(rows).all() or not math.isfinite(a + b)):
                raise ValueError(f"bad coupling {path} point {i}")
            yield np.array([a, b]), rows
        if f.read():
            raise ValueError(f"extra coupling {path}")


def diagnostic(data, original, corrected):
    raw, f = original
    control, g = corrected
    if (not np.array_equal(f[:2], g[:2]) or
            digest(data / "raw.tri") != digest(data / "baseline.tri")):
        raise ValueError("raw mesh mismatch")
    before = list(coupling(data / "raw.age"))
    after = list(coupling(data / "baseline.age"))
    for i, p in enumerate(raw):
        a, x = before[i]
        b, y = after[i]
        yield dict(**{k: p[k] for k in ("density", "degrees", "point", "angle_deg", "circuits")},
                   corrected_circuits=control[i]["circuits"],
                   max_shift_delta=np.max(abs(a - b)), changed_stencils=np.count_nonzero(np.any(x != y, axis=1)),
                   max_A=np.max(abs(f[i+2] - g[i+2])),
                   **{k + "_delta": float(p[k]) - float(control[i][k]) for k in ("torque", "fx", "fy")})


def summary(data, points, order, times):
    p = points[0]
    result = {k: p[k] for k in ("density", "degrees", "steel", "variant", "nodes", "triangles",
                                "process_s", "peak_KiB", "sha256")}
    total = points[-1]["cumulative_s"]
    result.update(order=order, total_s=total, vs_baseline=times["baseline"] / total,
                  vs_current=times["current"] / total)
    for k in ("setup_s", "mesh_s", "solve_s", "post_s", "seed", "iterations", "assemblies"):
        if k in p:
            result[k] = sum(float(row[k]) for row in points)
    for k in ("max_A", "max_flux", "max_voltage", "torque_error", "fx_error", "fy_error",
              "redraw_torque", "redraw_fx", "redraw_fy", "redraw_flux", "redraw_voltage"):
        if k in p:
            result[k] = max(abs(float(row[k])) for row in points)
    for ext in (["tri", "age", "bin"] if p["variant"] in ("baseline", "current") else ["bin"]):
        result[ext + "_sha256"] = digest(data / (p["variant"] + "." + ext))
    return result


def measure(root, reference, group):
    density, div, steel = group
    labels = controls(div, steel)
    cases = {c[0]: c for c in matched.series_cases(steel, div)}
    source = matched.directory(reference, *group)
    expanded = series(source, *group, cases["expanded"])
    ref = series(source, *group, cases["untiled"])
    for order in ("forward", "reverse"):
        data = matched.directory(root / order, *group)
        baseline = ordinary(root, data, group, "baseline")
        current = ordinary(root, data, group, "current")
        for ext in ("tri", "age", "bin"):
            if digest(data / ("baseline." + ext)) != digest(data / ("current." + ext)):
                raise ValueError(f"different {ext} {data}")
        list(coupling(data / "baseline.age"))
        compare(baseline, ref)
        compare(current, baseline)
        if order == "forward" and steel == "linear":
            yield from ((None, row) for row in diagnostic(data, ordinary(root, data, group, "raw"), baseline))
        times = dict(baseline=baseline[0][-1]["cumulative_s"], current=current[0][-1]["cumulative_s"])
        runs = {"baseline": baseline, "current": current}
        for label in labels:
            if label not in runs:
                runs[label] = series(data, *group, cases[label])
                compare_mesh(runs[label], expanded)
                physical(runs[label][0], baseline[0])
            points = runs[label][0]
            for p in points:
                p.update(order=order)
            yield points, summary(data, points, order, times)


def report(root, reference, output, sector=False):
    points, summaries, raw = [], [], []
    for group in groups(sector):
        for rows, record in measure(root, reference, group):
            if rows is None:
                raw.append(record)
            else:
                points.extend(rows)
                summaries.append(record)
    write_tables(output, "history", points, summaries)
    matched.write(output / "diagnostics.csv", raw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "reference", "output"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--sector", action="store_true", help="check and export only 60 degrees")
    report(**vars(parser.parse_args()))
