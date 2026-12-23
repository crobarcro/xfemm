"""Serial, isolated replay of real Newton traces. Run from the repository root."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import struct
import subprocess

from fixed_motion import COARSE, DENSE, read_fixed

MESHES = {"coarse": COARSE, "dense": DENSE}
FULL = ("packed", "natural", "amd", "amd-fresh", "metis", "amd-ldl", "metis-reference")
SCREEN = ("packed", "metis", "icc", "gamg")
HEADER = struct.Struct("=7id")
EXE = "cfemm/bin/native_trace_replay"


def equations(folder, mesh):
    points, _ = read_fixed(folder, 1, "exact", mesh=MESHES[mesh])
    previous = None
    with (folder / "1-exact.bin.trace").open("rb") as source, (folder / "screen.trace").open("wb") as screen:
        for pose, point in enumerate(points):
            total = 0
            # The last assembly at each pose is residual-only, including the repeat.
            count = int(point["assemblies"]) - 1
            for step in range(count):
                header = source.read(HEADER.size)
                magic, pos, it, correction, n, nz, its, tol = HEADER.unpack(header)
                if ((magic, pos, it, correction) != (0x58465431, pose, step, int(step == count - 1))
                        or n != int(point["rows"]) or not n <= nz <= 10000000 or tol != 1e-14):
                    raise ValueError("unexpected equation header")
                data = source.read(4 + 24*n + 12*nz)
                if len(data) != 4 + 24*n + 12*nz:
                    raise ValueError("short trace")
                mapping = struct.unpack_from(f"={n}i", data)
                if len(set(mapping)) != n or min(mapping) < 0 or max(mapping) >= int(point["nodes"]):
                    raise ValueError("invalid full row map")
                graph = hashlib.sha256(data[:4*(2*n + 1 + nz)]).digest()
                sample = pose < 2 and (step == 0 or correction == 1)
                if sample:
                    screen.write(header + data)
                yield (pose, step, correction, n, nz, its), graph != previous, sample
                previous = graph
                total += its
            if total != int(point["iterations"]):
                raise ValueError("inconsistent iteration count")
        if source.read(1):
            raise ValueError("unexpected extra trace data")


def cases():
    for run in (1, 2):
        for mesh in MESHES:
            for scope, methods in (("full", FULL), ("screen", SCREEN)):
                for method in methods if run == 1 else reversed(methods):
                    yield run, mesh, scope, method


def check_blas():
    """Check Linux library resolution before assigning separate BLAS labels."""
    folder = Path(os.environ["TRACE_BLAS"]).resolve()
    env = os.environ.copy()
    for optimized in (False, True):
        if optimized:
            env["LD_LIBRARY_PATH"] = str(folder) + ":" + env.get("LD_LIBRARY_PATH", "")
        links = subprocess.check_output(["ldd", EXE], text=True, env=env)
        if ("libopenblas" in links) != optimized:
            raise ValueError("expected reference BLAS by default and OpenBLAS under TRACE_BLAS")
        for name in ("libblas.so.3", "liblapack.so.3"):
            if optimized and f"{name} => {folder}/{name}" not in links:
                raise ValueError(f"{name} missing from TRACE_BLAS")


def run_case(folder, run, mesh, scope, method):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               XFEMM_LEGACY_PCG_STORAGE="packed", PETSC_OPTIONS="")
    target = method.removesuffix("-reference")
    if not method.endswith("-reference"):
        env["LD_LIBRARY_PATH"] = os.environ["TRACE_BLAS"] + ":" + env.get("LD_LIBRARY_PATH", "")
    if method in ("icc", "gamg"):
        target = "petsc"
        env["PETSC_OPTIONS"] = (f"-ksp_type cg -pc_type {method} -ksp_rtol 1e-14 "
                                "-ksp_max_it 4000 -ksp_converged_reason")
        if method == "icc":
            env["PETSC_OPTIONS"] += " -pc_factor_levels 0"
    name = folder / f"{run}-{scope}-{method}"
    archive = "1-exact.bin.trace" if scope == "full" else "screen.trace"
    print(mesh, name.name, flush=True)
    with name.with_suffix(".log").open("w") as log:
        subprocess.run([env.get("TIME_BIN", "/usr/bin/time"), "-o", name.with_suffix(".time"),
                        "-f", "%e %M", "timeout", "-k", "30s", "70m", EXE, target,
                        folder / archive, name.with_suffix(".csv")], env=env,
                       stdout=log, stderr=subprocess.STDOUT, check=True)


def report_case(prefix, method, expected):
    with prefix.with_suffix(".csv").open() as data:
        rows = list(csv.DictReader(data))
    if len(rows) != len(expected) or not rows:
        raise ValueError(f"{prefix} incomplete replay")
    direct = method not in ("packed", "icc", "gamg")
    for row, (identity, change, _) in zip(rows, expected):
        actual = tuple(int(row[k]) for k in ("pose", "step", "correction", "rows", "upper", "reference_its"))
        if actual != identity:
            raise ValueError(f"{prefix} wrong trajectory")
        analyses = int(direct and (change or method == "amd-fresh"))
        if (int(row["analyses"]) != analyses or (int(row["iterations"]) > 0) == direct
                or (int(row["factor_entries"]) > 0) != direct
                or not 0 < float(row["solve_s"]) <= float(row["total_s"])
                or (float(row["factor_s"]) > 0) != direct):
            raise ValueError(f"{prefix} inconsistent solver work")
        if (not 0 <= float(row["reference_residual"]) <= 1e-5
                or not 0 <= float(row["residual"]) <= 1e-5
                or not 0 <= float(row["max_scaled"]) <= 1e-7
                or not 0 <= float(row["relative_l2"]) <= 1e-7):
            raise ValueError(f"{prefix} numerical disagreement")
        if method == "packed" and (row["iterations"] != row["reference_its"] or float(row["relative_l2"])):
            raise ValueError(f"{prefix} control changed")
    elapsed, peak = prefix.with_suffix(".time").read_text().split()
    if not (0 < float(elapsed) <= 4200 and 0 < int(peak) < 5 * 1024**2):
        raise ValueError(f"{prefix} exceeded resource limits")
    result = dict(systems=len(rows), rows=rows[0]["rows"], process_s=elapsed, peak_KiB=peak)
    for key in ("correction", "iterations", "analyses"):
        result[key] = sum(int(row[key]) for row in rows)
    for key in ("setup_s", "factor_s", "solve_s", "total_s"):
        result[key] = sum(float(row[key]) for row in rows)
    for key in ("upper", "factor_entries", "factor_slots"):
        result["max_" + key] = max(int(row[key]) for row in rows)
    for key in ("reference_residual", "residual", "max_scaled", "relative_l2"):
        result[key] = max(float(row[key]) for row in rows)
    return rows, result


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def benchmark(root, output, report_only):
    if not report_only:
        check_blas()
    records = {mesh: list(equations(root / mesh, mesh)) for mesh in MESHES}
    details, summary = [], []
    for run, mesh, scope, method in cases():
        if not report_only:
            run_case(root / mesh, run, mesh, scope, method)
        expected = [record for record in records[mesh] if scope == "full" or record[2]]
        prefix = root / mesh / f"{run}-{scope}-{method}"
        rows, result = report_case(prefix, method, expected)
        labels = dict(mesh=mesh, scope=scope, run=run, method=method)
        details.extend(dict(labels, **row) for row in rows)
        summary.append(dict(labels, **result))
    write_csv(output / "trace-replay.csv", details)
    write_csv(output / "trace-replay-summary.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path("docs/benchmarks"))
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    benchmark(args.root, args.output, args.report_only)
