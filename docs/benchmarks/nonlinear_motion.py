"""Export N4 fields and physical controls from successful verbose CTest logs."""

import math
from pathlib import Path
import sys

from linear_motion import write


def read(log, backend, ring=False):
    text = log.read_text()
    if not any("100% tests passed" in line for line in text.splitlines()):
        raise ValueError(f"failed or incomplete CTest in {log}")
    rows, drawings = [], []
    for line in text.splitlines():
        if "N4 point=" not in line and "N4 redraw=" not in line:
            continue
        fields = dict(item.split("=", 1) for item in line.split("N4 ", 1)[1].split())
        for key, value in fields.items():
            if key not in ("point", "path", "redraw") and not math.isfinite(float(value)):
                raise ValueError(f"nonfinite {key} in {log}")
        if "redraw" in fields:
            drawings.append(dict(backend=backend, **fields))
        else:
            rows.append(dict(backend=backend, **fields))

    if ring:
        expected = [(point, path) for point in ("offset", "oval", "repeat", "asymmetric")
                    for path in ("fresh", "ordinary-warm", "exact-warm")]
        points = []
    else:
        points = ["initial", "rigid", "collar", "mixed", "asymmetric", "oval", "repeat", "lobed"]
        paths = ["fresh"] + [f"{method}-{start}"
                             for method in ("ordinary", "panels", "global", "hybrid", "lagged")
                             for start in ("cold", "warm")]
        expected = [(point, path) for path in paths for point in points]
    if ([(r["point"], r["path"]) for r in rows] != expected
            or [d["redraw"] for d in drawings] != points):
        raise ValueError(f"incorrect motion sequence in {log}")
    for r in rows:
        warm = r["path"].endswith("-warm") and r["point"] in ("rigid", "asymmetric", "repeat")
        if int(r["seed"]) != warm or float(r["residual"]) > (1e-12 if ring else 1e-11):
            raise ValueError(f"unexpected start or residual in {r}")
        if warm and r["point"] == "repeat" and (int(r["assemblies"]) != 1 or int(r["iterations"])):
            raise ValueError(f"lost seed after rejection in {r}")
        if not ring and not 1.5 < float(r["peak_T"]) <= 2.:
            raise ValueError(f"outside compact saturation range in {r}")
    fresh = {r["point"]: r for r in rows if r["path"] == "fresh"}
    for d in drawings:
        ref = fresh[d["redraw"]]
        for key in ("Fx", "Fy", "torque"):
            d["d" + key] = abs(float(ref[key]) - float(d[key]))
        force = max(abs(float(d["Fx"])), abs(float(d["Fy"])))
        if (max(d["dFx"], d["dFy"]) >= .1 + .15 * force or float(d["relW"]) >= .03
                or d["dtorque"] >= .02 + .15 * abs(float(d["torque"]))):
            raise ValueError(f"independent redraw mismatch in {d}")
    return rows, drawings


def main(directory):
    root = Path(directory)
    compact, ring, redraw = [], [], []
    for backend in ("legacy", "petsc"):
        rows, controls = read(root / f"compact-{backend}.log", backend)
        compact.extend(rows)
        redraw.extend(controls)
        rows, _ = read(root / f"native_machine_nonlinear_motion-{backend}.log", backend, ring=True)
        ring.extend(rows)
    write("nonlinear-motion.csv", compact)
    write("nonlinear-motion-ring.csv", ring)
    write("nonlinear-motion-redraw.csv", redraw)


if __name__ == "__main__":
    main(*sys.argv[1:])
