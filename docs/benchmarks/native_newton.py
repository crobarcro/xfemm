"""Check M1 and M2 sector logs and export every accepted update and final comparison."""

import argparse
import csv
import math
from pathlib import Path


DRIVES = [(5.25, 0, 0, 0), (5.25, 1.25, -.625, -.625), (5.25, 5, -2.5, -2.5),
          (5.25, -1.25, .5, .25), (8, 1.25, -.625, -.625)]


def valid_step(d, iteration, residual="trace"):
    return (d["iteration"] == iteration and d["correction"] in (0, 1)
            and 0 < d["relaxation"] <= 1
            and 0 <= d[residual] <= 1e-5 and 0 <= d["full"] <= 1e-5
            and 0 <= d["interior"] <= 1e-8 and 0 <= d["equation_error"] <= 1e-7
            and 0 <= d["update_error"] <= 1e-7)


def check_tooth(base, d, i, updates):
    if (d["current"] != (5, -5)[i] or d["steel"] != 33501
            or d["evaluations"] != d["steel"] * updates
            or any(not 0 <= d[k] <= 1e-8 for k in ("matrix_error", "load_error", "mu_error"))
            or any(d[f"count{k}"] != 375 for k in range(3))):
        raise ValueError(f"{base} invalid tangent coverage at point {i}")
    if i == 0:
        contrast = d["B1"] < 1 and d["mu_inc1"] > 1000
    else:
        contrast = (d["B1"] > 1.9 and d["mu_inc1"] < 10
                    and all(d[f"B{k}"] < 1 and d[f"mu_inc{k}"] > 500
                            and d["K00_1"] > 10 * d[f"K00_{k}"] for k in (0, 2)))
    if not contrast:
        raise ValueError(f"{base} missing tooth contrast at point {i}")


def read_series(root, backend, plan, tooth=False, *, combined=None):
    workload = "tooth" if tooth else "series"
    drives = [(5.25, 0, 0, 0)] * 2 if tooth else DRIVES
    base = combined or root / f"{backend}-{plan}-{workload}"
    survey = {}
    seconds, peak = base.with_suffix(".time").read_text().split()
    if not (0 < float(seconds) <= 4200 and 0 < int(peak) < 5 * 1024**2):
        raise ValueError(f"{base} exceeded the resource limit")
    rows, steps, current = [], [], []
    domains, retained = (7, 1198) if plan == "tiles" else (3, 762)
    for line in base.with_suffix(".log").read_text().splitlines():
        if "benchmark failed" in line:
            raise ValueError(line)
        if not line.startswith(("newton_step ", "newton_check ", "tooth_check ")):
            continue
        tag, *fields = line.split()
        row = dict(field.split("=", 1) for field in fields)
        if combined and row["plan"] != plan:
            continue  # M3 checks two complete partitions in one process
        d = {k: float(v) for k, v in row.items() if k != "plan"}
        i = len(rows)
        if (row["plan"] != plan or i >= len(drives)
                or not all(map(math.isfinite, d.values()))):
            raise ValueError(f"{base} invalid record at point {i}")
        if tag == "tooth_check":
            if not tooth or survey:
                raise ValueError(f"{base} unexpected survey at point {i}")
            check_tooth(base, d, i, len(current))
            del row["plan"]
            survey = row
            continue
        if d["point"] != i or (survey and tag != "newton_check"):
            raise ValueError(f"{base} out of order at point {i}")
        if tag == "newton_step":
            if d["builds"] != domains or not valid_step(d, len(current)):
                raise ValueError(f"{base} invalid step at point {i}")
            current.append(d)
            steps.append(dict(backend=backend, **row))
            continue
        if (bool(survey) != tooth or not current or current[0]["correction"] or not current[-1]["correction"]
                or d["assemblies"] != len(current) + 1 or d["nodes"] != 40329
                or d["retained"] != retained or not 0 <= d["ordinary_residual"] <= 1e-12
                or not 0 <= d["residual"] <= 1e-12
                or tuple(d[k] for k in ("angle_deg", "A", "B", "C")) != drives[i]):
            raise ValueError(f"{base} invalid solution at point {i}")
        rows.append(dict(backend=backend, **row, **survey, process_s=seconds, process_peak_KiB=peak))
        survey = {}
        current.clear()
    if current or survey or len(rows) != len(drives):
        raise ValueError(f"{base} incomplete series")
    return rows, steps


def main(root, output, tooth=False):
    points, steps = [], []
    for backend in ("legacy", "petsc"):
        for plan in ("tiles", "triples"):
            cases, updates = read_series(root, backend, plan, tooth)
            points.extend(cases)
            steps.extend(updates)
    prefix = "native-tooth" if tooth else "native-newton"
    for filename, rows in ((f"{prefix}.csv", points), (f"{prefix}-steps.csv", steps)):
        with (output / filename).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tooth", action="store_true", help="check the M2 winding reversal")
    main(**vars(parser.parse_args()))
