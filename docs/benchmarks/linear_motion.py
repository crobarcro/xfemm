"""Extract N3 results from successful verbose CTest logs, including J7 gates."""

import csv
import math
from pathlib import Path
import sys

from static_offset import read


def solves(path, backend):
    lines = path.read_text().splitlines()
    if not any("100% tests passed" in line for line in lines):
        raise ValueError(f"incomplete or failed CTest in {path}")
    rows = []
    for line in lines:
        if "N3 pose=" not in line and "N3 dx_m=" not in line:
            continue
        fields = dict(item.split("=", 1) for item in line.split("N3 ", 1)[1].split())
        for key, value in fields.items():
            if key not in ("pose", "air", "path") and not math.isfinite(float(value)):
                raise ValueError(f"nonfinite {key} in {path}")
        rows.append(dict(backend=backend, **fields))
    return rows


def write(name, rows):
    with Path(__file__).with_name(name).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(directory):
    root = Path(directory)
    compact, ring, redraw = [], [], []
    offsets = [(.0001, 0), (0, -.0002)]
    poses = ["initial", "rigid", "collar", "mixed", "oval", "lobed"]
    paths = ["native", "explicit", "implicit"]
    for backend in ("legacy", "petsc"):
        log = root / f"compact-{backend}.log"
        rows = solves(log, backend)
        expected = [(p, a, s) for p in paths
                    for a in (["none"] if p == "native" else ["panels", "global"])
                    for s in poses]
        if [(r["path"], r["air"], r["pose"]) for r in rows] != expected:
            raise ValueError(f"incomplete compact sequence in {log}")
        compact.extend(rows)
        for air in ("panels", "global"):
            log = root / f"native_machine_linear_motion_{air}-{backend}.log"
            positions, errors = read(backend, log, expected=offsets, methods=["materialized"] + paths)
            rows = solves(log, backend)
            if [(float(r["dx_m"]), float(r["dy_m"]), r["air"], r["path"]) for r in rows] != [
                    (x, y, air, p) for x, y in offsets for p in paths]:
                raise ValueError(f"incomplete ring sequence in {log}")
            for r in rows:
                position = next(p for p in positions if (p["dx_m"], p["dy_m"]) == (r["dx_m"], r["dy_m"]))
                for key in ("redraw_mesh_s", "redraw_s", "clearance_m", "ratio", "angle_deg"):
                    r[key] = position[key]
            ring.extend(rows)
            redraw.extend(dict(air=air, **e) for e in errors)
    write("linear-motion.csv", compact)
    write("linear-motion-ring.csv", ring)
    write("linear-motion-redraw.csv", redraw)


if __name__ == "__main__":
    main(*sys.argv[1:])
