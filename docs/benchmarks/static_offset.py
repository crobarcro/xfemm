"""Export the two J7 CSVs from successful full-ring qualification logs."""

import csv
from pathlib import Path
import sys


def read(backend, path, *, expected=None, methods=("native", "materialized")):
    positions = []
    errors = []
    rejected = False
    for line in Path(path).read_text().splitlines():
        if "J7 FAILED" in line:
            raise ValueError(line)
        if "J7 " not in line:
            continue
        data = dict(field.split("=", 1) for field in line.split("J7 ", 1)[1].split() if "=" in field)
        if "mesh_s" in data:
            mesh = data["mesh_s"]
        elif "dx_m" in data:
            position = dict(backend=backend, **data)
            row = dict(**position, mesh_s=mesh)
            positions.append(row)
        elif "path" in data:
            keys = ("path", "observable", "max_delta", "rms_delta", "scale", "initial_limit")
            errors.append({**position, **{k: data[k] for k in keys}})
        elif "source" in data:
            source = data.pop("source")
            row.update({source + "_" + k: v for k, v in data.items()})
        elif "rejected_dx_m" in data:
            rejected = "collar clearance" in line
        else:
            row.update(data)

    def move(r):
        return float(r["dx_m"]), float(r["dy_m"])

    if expected is None:
        expected = [(0, 0), (.0001, 0), (-.0001, 0), (0, .0002), (0, -.0002)]
    if not rejected or [move(r) for r in positions] != expected:
        raise ValueError(f"{path} lacks a complete sweep and rejection")
    for r in positions:
        if not all(k in r for k in ("residual", "native_T", "redraw_T", "materialized_T")):
            raise ValueError(f"{path} lacks a completed solve at {move(r)}")
        for method in methods:
            group = [e for e in errors if move(e) == move(r) and e["path"] == method]
            if len(group) != 10 or len({e["observable"] for e in group}) != 10 or any(
                    not 0 <= float(e["max_delta"]) <= float(e["initial_limit"]) for e in group):
                raise ValueError(f"{path} failed independent checks at {move(r)} on {method}")
    return positions, errors


def main(legacy, petsc):
    packed = read("legacy", legacy)
    gamg = read("petsc", petsc)
    for i, name in enumerate(("static-offset.csv", "static-offset-redraw.csv")):
        rows = packed[i] + gamg[i]
        with Path(__file__).with_name(name).open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:])
