"""Run from the repo root. One process per timing, with optional workload selection."""
import argparse
import csv
import hashlib
import json
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

DATA = Path("mfemm/testing/radial_machine/data")
TILED = DATA / "radial_machine_tiled.json"
BENCH = "cfemm/bin/instanced_solver_benchmark"
PETSC = "-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_converged_reason"


def cases():
    for divisor in (6, 1):
        for method in ("conventional", "materialized", "native"):
            yield divisor, method, "legacy", "zero", []
        for variant in ("global", "template", "H1", "H2", "H12", "warm"):
            flags = ["--multigrid"]
            if variant != "global":
                flags.append("--template-ordering")
            if variant in ("H1", "H12"):
                flags.extend(["--stiffness-cache", "on"])
            if variant in ("H2", "H12"):
                flags.append("--batch-volume")
            if variant == "warm":
                flags.extend(["--warm-step", "5.25"])
            yield divisor, "native", variant, "loaded", flags
        for load in ("zero", "saturated", "asymmetric"):
            if load != "asymmetric" or divisor == 1:
                yield divisor, "native", "template", load, ["--multigrid", "--template-ordering"]
        yield divisor, "native", "legacy", "loaded", []

    # Extra drive comparisons with the same instrumented executable.
    for divisor in (6, 1):
        for load in ("loaded", "saturated", "asymmetric"):
            if load != "asymmetric":
                yield divisor, "conventional", "legacy", load, []
            elif divisor != 1:
                continue
            yield divisor, "materialized", "legacy", load, []
            if load != "loaded":
                yield divisor, "native", "legacy", load, []


def run(divisor, method, variant, load, flags, *, data=DATA, storage="packed", petsc=PETSC):
    backend = "legacy" if variant == "legacy" else "petsc"
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               XFEMM_SOLVER_BACKEND=backend, XFEMM_LEGACY_PCG_STORAGE=storage,
               PETSC_OPTIONS=petsc if backend == "petsc" else "")
    with tempfile.TemporaryDirectory() as tmp:
        path = data / TILED.name
        peak = 5 if load == "saturated" else 1.25
        if method == "conventional":
            path = data / ("radial_machine_sliding_full.fem" if divisor == 1
                           else "radial_machine_sliding.fem")
            if load != "zero":
                amps = iter([peak, -peak / 2, -peak / 2])
                fem, count = re.subn(rb"(<TotalAmps_re> = )0(?=\r?\n)",
                                     lambda m: m[1] + str(next(amps)).encode(), path.read_bytes())
                if count != 3:
                    raise ValueError("expected three zero-current circuits")
                path = Path(tmp) / "machine.fem"
                path.write_bytes(fem)
        elif load != "zero":
            model = json.loads(path.read_bytes())
            for circuit, scale in zip(model["circuits"], (1, -.5, -.5)):
                circuit["amps"] = [scale * peak, 0]
            if load == "asymmetric":
                model["circuits"].append(dict(name="local_slot0", type=1, amps=[-peak, 0]))
                for item in model["overrides"]:
                    if item["tile"] == "stator" and item["label"] in ("coil1", "coil2"):
                        item["circuit"][0] = "local_slot0"
            path = Path(tmp) / "machine.json"
            path.write_text(json.dumps(model))
        cmd = [BENCH, "--method", method, "--details", "--position", "5", "0",
               "--instance-divisor", str(divisor),
               "--redraw" if method == "conventional" else "--tiled", str(path), *flags]
        print(variant, load, *cmd, file=sys.stderr, flush=True)
        result = subprocess.run(cmd, env=env, text=True, stdout=subprocess.PIPE,
                                check=True, timeout=1200)
        lines = result.stdout.splitlines()
        summary, = (line.split() for line in lines if line.startswith(method + " "))
        mesh, = (line for line in lines if line.startswith("mesh_s="))
        rows = []
        for line in lines:
            if line.startswith("step="):
                metrics = dict(item.split("=") for item in (line + " " + mesh).split())
                rows.append(dict(degrees=360 // divisor, method=method, backend=backend,
                                 variant=variant, load=load, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                                 nodes=summary[1], triangles=summary[2], **metrics))
        if len(rows) != (2 if variant == "warm" else 1):
            raise ValueError(result.stdout)
        return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("indices", type=int, nargs="*", help="Zero-based rows from cases()")
    args = parser.parse_args()
    writer = None
    for index, case in enumerate(cases()):
        if args.indices and index not in args.indices:
            continue
        for row in run(*case):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            sys.stdout.flush()
