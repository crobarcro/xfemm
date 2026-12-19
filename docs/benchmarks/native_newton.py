"""Check M1 sector logs and export every accepted update and final comparison."""

import csv
import math
from pathlib import Path
import sys


DRIVES = [(5.25, 0, 0, 0), (5.25, 1.25, -.625, -.625), (5.25, 5, -2.5, -2.5),
          (5.25, -1.25, .5, .25), (8, 1.25, -.625, -.625)]


def read_series(root, backend, plan):
    base = root / f"{backend}-{plan}-series"
    seconds, peak = base.with_suffix(".time").read_text().split()
    if not (0 < float(seconds) <= 4200 and 0 < int(peak) < 5 * 1024**2):
        raise ValueError(f"{base} exceeded the resource limit")
    rows, steps, current = [], [], []
    domains, retained = (7, 1198) if plan == "tiles" else (3, 762)
    for line in base.with_suffix(".log").read_text().splitlines():
        if "benchmark failed" in line:
            raise ValueError(line)
        if not line.startswith(("newton_step ", "newton_check ")):
            continue
        tag, *fields = line.split()
        row = dict(field.split("=", 1) for field in fields)
        d = {k: float(v) for k, v in row.items() if k != "plan"}
        i = len(rows)
        if (row["plan"] != plan or d["point"] != i or i >= len(DRIVES)
                or not all(map(math.isfinite, d.values()))):
            raise ValueError(f"{base} invalid record at point {i}")
        if tag == "newton_step":
            if (d["iteration"] != len(current) or d["builds"] != domains
                    or d["correction"] not in (0, 1) or not 0 < d["relaxation"] <= 1
                    or not 0 <= d["trace"] <= 1e-5 or not 0 <= d["full"] <= 1e-5
                    or not 0 <= d["interior"] <= 1e-8 or not 0 <= d["equation_error"] <= 1e-7
                    or not 0 <= d["update_error"] <= 1e-7):
                raise ValueError(f"{base} invalid step at point {i}")
            current.append(d)
            steps.append(dict(backend=backend, **row))
            continue
        if (not current or current[0]["correction"] or not current[-1]["correction"]
                or d["assemblies"] != len(current) + 1 or d["nodes"] != 40329
                or d["retained"] != retained or not 0 <= d["ordinary_residual"] <= 1e-12
                or not 0 <= d["residual"] <= 1e-12
                or tuple(d[k] for k in ("angle_deg", "A", "B", "C")) != DRIVES[i]):
            raise ValueError(f"{base} invalid solution at point {i}")
        rows.append(dict(backend=backend, **row, process_s=seconds, process_peak_KiB=peak))
        current.clear()
    if current or len(rows) != len(DRIVES):
        raise ValueError(f"{base} incomplete series")
    return rows, steps


def main(root, output):
    points, steps = [], []
    for backend in ("legacy", "petsc"):
        for plan in ("tiles", "triples"):
            cases, updates = read_series(root, backend, plan)
            points.extend(cases)
            steps.extend(updates)
    for filename, rows in (("native-newton.csv", points), ("native-newton-steps.csv", steps)):
        with (output / filename).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
