"""Validate paired L6/L7 benchmark logs and write the per-point CSV to stdout."""

import csv
import math
from pathlib import Path
from statistics import median
import sys


def read_points(root, divisor, partition, sweep, gamg, prefix):
    name = f"gamg-{sweep}" if gamg else f"{divisor}-{partition}-{sweep}"
    log = root / name
    elapsed, peak = log.with_suffix(".time").read_text().split()
    if int(peak) >= 5 * 1024**2 or float(elapsed) > 4200:
        raise ValueError(f"{log} exceeded the resource limit")
    points = []
    for line in log.with_suffix(".log").read_text().splitlines():
        if line.startswith(prefix + " "):
            points.append(dict(word.split("=", 1) for word in line.split()[1:]))
    count = 17 if sweep == "positions" else (7 if divisor == 1 else 6)
    if len(points) != count:
        raise ValueError(f"{log} has {len(points)} of {count} points")

    domains = (42 if partition == "tiles" else 18) // divisor
    for i, point in enumerate(points):
        data = {k: float(v) for k, v in point.items() if k not in ("sweep", "partition")}
        if not all(math.isfinite(x) for x in data.values()):
            raise ValueError(f"{log} has a non-finite result")
        if (point["sweep"] != sweep or point["partition"] != partition or data["point"] != i
                or data["domains"] != domains or data["loads"] != domains
                or data["nodes"] != (240906 if divisor == 1 else 40329)
                or data["full_residual"] > 1e-5 or data["interior_residual"] > 1e-8
                or data["trace_residual"] > 1e-5):
            raise ValueError(f"{log} failed validation at point {i}")
    return points, domains, elapsed, peak


def collect(root, divisor, partition, sweep, reverse, gamg=False):
    points, domains, elapsed, peak = read_points(root, divisor, partition, sweep, gamg, "reuse_check")
    fresh = cached = 0.
    rows = []
    for i, point in enumerate(points):
        data = {k: float(v) for k, v in point.items() if k not in ("sweep", "partition")}
        for kind in ("factor", "schur"):
            hits, builds = data[kind + "_hits"], data[kind + "_builds"]
            if hits + builds != domains or (i and builds):
                raise ValueError(f"{root}/{divisor}-{partition}-{sweep} has inconsistent {kind} counts at point {i}")
        fresh += data["fresh_s"]
        cached += data["cached_s"]
        rows.append(dict(backend="gamg" if gamg else "packed", first="cached" if reverse else "fresh", **point,
                         fresh_total_s=fresh, cached_total_s=cached,
                         process_s=elapsed, peak_KiB=peak))
    return rows


def main(root):
    writer = None
    for divisor in (6, 1):
        for sweep in ("loads", "positions"):
            for partition in ("tiles", "triples"):
                for reverse in (False, True):
                    rows = collect(root / "repeat" if reverse else root, divisor, partition, sweep, reverse)
                    if writer is None:
                        writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(rows)
                    # First one-based point after the last tie or loss.
                    last = max((i for i, p in enumerate(rows, 1)
                                if p["cached_total_s"] >= p["fresh_total_s"]), default=0)
                    later = [float(p["cached_s"]) for p in rows[1:]]
                    print(rows[0]["nodes"], sweep, partition, rows[0]["first"],
                          f'fresh={rows[-1]["fresh_total_s"]:.2f} cached={rows[-1]["cached_total_s"]:.2f}',
                          f'later={median(later):.3f} [{min(later):.3f}, {max(later):.3f}]',
                          f'crossover={last + 1 if last < len(rows) else "none"}', file=sys.stderr)

    if (root / "gamg-loads.log").exists():
        for sweep, partition in (("loads", "tiles"), ("positions", "triples")):
            writer.writerows(collect(root, 6, partition, sweep, False, gamg=True))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
