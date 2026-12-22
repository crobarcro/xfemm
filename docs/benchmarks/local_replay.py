"""Compare local factorization and Schur formation in isolated single-worker processes."""
import argparse
import csv
import math
import os
from pathlib import Path
import subprocess

from native_qualification import write_tables

SCREEN = ("native32", "native128", "amd32", "amd128", "metis32", "amd-ldl32", "amd-gram", "metis-gram")
FULL = ("native32", "amd-gram", "metis-gram")
CLOCKS = ("total_s", "conversion_s", "analysis_s", "factor_s", "load_s", "panel_s", "update_s",
          "gram_s", "recovery_s")
ERRORS = ("schur_error", "load_error", "field_error", "residual")


def trajectory(folder, mesh, motion, screen):
    expected = []
    points = [dict(word.split("=", 1) for word in line.split()[1:])
              for line in (folder / "1-amd.log").read_text().splitlines() if line.startswith("qualification ")]
    moving = motion == "eccentric"
    if len(points) != (10 if moving else 6):
        raise ValueError("wrong capture length")
    n, b = (101784, 5340) if mesh == "coarse" else (240906, 6120)
    for j, p in enumerate(points):
        count = int(p["assemblies"]) - 1
        if ((int(p["point"]), int(p["nodes"]), int(p["rows"])) != (j, n, b) or int(p["iterations"])
                or int(p["seed"]) != (j == 9 if moving else j > 0)
                or not 0 <= float(p["residual"]) <= 1e-12 or (count == 0) != (j == 9)):
            raise ValueError("inconsistent AMD capture")
        for k in range(count):
            if screen and (j not in (0, 3) or k not in (0, count-1)):
                continue
            for part in ("rotor", "stator"):
                expected.append((j, k, int(k == count-1), part))
    return expected


def summarize(rows, expected, mesh, method):
    if len(rows) != len(expected) or not expected:
        raise ValueError("incomplete local replay")
    for row, key in zip(rows, expected):
        if (int(row["point"]), int(row["step"]), int(row["correction"]), row["part"]) != key:
            raise ValueError("wrong trajectory")
        tiles = 6 if row["part"] == "rotor" else 36
        if (int(row["tiles"]) != tiles or int(row["analyses"]) != (tiles if key[:2] == (0, 0) else 0)
                or int(row["factor_entries"]) <= 0
                or (int(row["forward_entries"]) > 0) != method.endswith("gram")):
            raise ValueError("inconsistent factor work")
        if any(not 0 <= float(row[k]) <= (1e-8 if k == "residual" else 1e-7) for k in ERRORS):
            raise ValueError("inaccurate local replay")
        if (any(not math.isfinite(float(row[k])) or float(row[k]) < 0 for k in CLOCKS)
                or not 0 < float(row["factor_s"]) <= float(row["total_s"])
                or sum(float(row[k]) for k in CLOCKS[1:-1]) > float(row["total_s"]) + 1e-8):
            raise ValueError("inconsistent local timings")
    for rotor, stator in zip(rows[::2], rows[1::2]):
        if int(rotor["private_rows"]) + int(stator["private_rows"]) != (96444 if mesh == "coarse" else 234786):
            raise ValueError("incomplete interior")
    result = dict(systems=len(rows)//2, factors=sum(int(r["tiles"]) for r in rows),
                  analyses=sum(int(r["analyses"]) for r in rows))
    for k in CLOCKS:
        result[k] = sum(float(r[k]) for r in rows)
    for k in ERRORS:
        result[k] = max(float(r[k]) for r in rows)
    for part in ("rotor", "stator"):
        result[part + "_s"] = sum(float(r["total_s"]) for r in rows if r["part"] == part)
    return result


def audit(root, output):
    records = []
    for mesh in ("coarse", "dense"):
        for motion in ("concentric", "eccentric"):
            folder = root / mesh / motion
            report = folder / "reuse.csv"
            subprocess.run(["cfemm/bin/native_local_replay", "--reuse",
                            folder / "1-amd.bin.local", report], check=True)
            with report.open() as f:
                rows = list(csv.DictReader(f))
            if [(int(r["point"]), int(r["step"]), int(r["correction"]), r["part"])
                    for r in rows] != trajectory(folder, mesh, motion, False):
                raise ValueError("incomplete reuse audit")
            for part in ("rotor", "stator"):
                group = [r for r in rows if r["part"] == part]
                totals = {k: sum(int(r[k]) for r in group) for k in list(group[0])[4:]}
                records.append(dict(mesh=mesh, motion=motion, part=part,
                                    comparisons=totals["tiles"] - int(group[0]["tiles"]), **totals))
    with (output / "local-reuse.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def run(root, output, report_only):
    details, summaries = [], []
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for scope, methods in (("screen", SCREEN), ("full", FULL)):
        for run_id in (1, 2):
            for mesh in ("coarse", "dense"):
                for motion in ("concentric", "eccentric"):
                    folder = root / mesh / motion
                    expected = trajectory(folder, mesh, motion, scope == "screen")
                    for method in methods if run_id == 1 else reversed(methods):
                        prefix = folder / f"{scope}-{run_id}-{method}"
                        if not report_only:
                            print(prefix, flush=True)
                            cmd = [env.get("TIME_BIN", "/usr/bin/time"), "-o", prefix.with_suffix(".time"),
                                   "-f", "%e %M", "timeout", "-k", "30s", "70m",
                                   "cfemm/bin/native_local_replay", method, folder / "1-amd.bin.local",
                                   prefix.with_suffix(".csv")]
                            subprocess.run(cmd + (["--screen"] if scope == "screen" else []), env=env, check=True)
                        elapsed, peak = prefix.with_suffix(".time").read_text().split()
                        if not 0 < float(elapsed) <= 4200 or not 0 < int(peak) < 5*1024**2:
                            raise ValueError("exceeded local resource bounds")
                        with prefix.with_suffix(".csv").open() as f:
                            rows = list(csv.DictReader(f))
                        labels = dict(scope=scope, mesh=mesh, motion=motion, run=run_id, method=method)
                        result = summarize(rows, expected, mesh, method)
                        summaries.append(dict(labels, process_s=elapsed, peak_KiB=peak, **result))
                        details.extend(dict(labels, **row) for row in rows)
    audit(root, output)
    write_tables(output, "local-replay", details, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path("docs/benchmarks"))
    parser.add_argument("--report-only", action="store_true")
    run(**vars(parser.parse_args()))
