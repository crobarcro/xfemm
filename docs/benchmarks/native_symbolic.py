"""Compare M3 partition switches against M2 forced rebuilding, step by step."""

import argparse
import csv
import math
from pathlib import Path

from native_newton import read_series


def counters(base, plans):
    records = []
    sequence = []
    for line in base.with_suffix(".log").read_text().splitlines():
        if not line.startswith("symbolic_step "):
            continue
        row = dict(word.split("=", 1) for word in line.split()[1:])
        if not sequence or sequence[-1] != row["plan"]:
            sequence.append(row["plan"])
        records.append(row)
    if sequence != plans:
        raise ValueError(f"{base} unexpected partition sequence {sequence}")
    return records


def validate(records, steps, reuse):
    if len(records) != len(steps):
        raise ValueError("missing or extra factorisation counters")
    for index, (r, step) in enumerate(zip(records, steps)):
        if any(r[k] != step[k] for k in ("plan", "point", "iteration")):
            raise ValueError(f"misplaced factorisation counters at step {index}")
        builds, hits, numeric, size = (int(r[k]) for k in ("builds", "hits", "numeric", "bytes"))
        seconds = float(r["factor_s"])
        if (min(builds, hits, size) < 0 or numeric != int(step["builds"])
                or builds + hits != numeric or not math.isfinite(seconds) or seconds < 0
                or reuse != (size > 0) or ((not reuse or index == 0) and hits)):
            raise ValueError(f"inconsistent factorisation counters at step {index}")
        # The M2 fixture has stable private graphs throughout both drives.
        # A cold cache on reversal or even one stale hit after switching
        # partitions is a regression for this workload.
        if reuse and index and builds:
            raise ValueError(f"unexpected symbolic rebuild at step {index}")


def compare(root, backend, first):
    plans = [first, "triples" if first == "tiles" else "tiles"]
    combined = root / f"{backend}-{first}-symbolic"
    cached = counters(combined, plans)
    for plan in plans:
        fresh = counters(root / f"{backend}-{plan}-tooth", [plan])
        replay = [r for r in cached if r["plan"] == plan]
        controls, steps = read_series(root, backend, plan, tooth=True)
        points, updates = read_series(root, backend, plan, tooth=True, combined=combined)
        validate(fresh, steps, False)
        validate(replay, updates, True)
        # Only compare runs from the same build and backend. Require the
        # complete printed Newton trajectory and physical diagnostics.
        if steps != updates:
            raise ValueError(f"{backend} {plan} different Newton trajectory")
        for point, control in zip(points, controls):
            if any(point[k] != v for k, v in control.items() if not k.startswith("process_")):
                raise ValueError(f"{backend} {plan} differing field or tangent checks")
        for step, a, b in zip(steps, fresh, replay):
            yield dict(backend=backend, plan=plan, point=step["point"], iteration=step["iteration"],
                       correction=step["correction"], fresh_builds=a["builds"],
                       symbolic_builds=b["builds"], symbolic_hits=b["hits"],
                       numeric_each=b["numeric"], symbolic_bytes=b["bytes"],
                       fresh_factor_s=a["factor_s"], reuse_factor_s=b["factor_s"],
                       equation_error=step["equation_error"], nonlinear=step["nonlinear"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--first", choices=("tiles", "triples"), default="tiles")
    args = parser.parse_args()
    rows = [r for b in ("legacy", "petsc") for r in compare(args.root, b, args.first)]
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
