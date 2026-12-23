"""Capture both full-ring trajectories. Run at the repo root, outside timed replays."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess

import matched
from fixed_motion import COARSE, DENSE, read_fixed, recipe
from native_qualification import load_export


def capture(root, mesh, motion):
    moving = motion == "eccentric"
    folder = root / mesh / motion
    folder.mkdir(parents=True, exist_ok=True)
    output = folder / "1-amd.bin"
    if moving:
        model = folder / "stator.json"
        model.write_bytes(recipe())
        cmd = ["cfemm/bin/native_machine_g5_5_test", model,
               "--coarse-fixed-cost" if mesh == "coarse" else "--fixed-cost", "amd", output]
    else:
        data = matched.directory(folder, mesh, 1, "nonlinear")
        cmd, _ = matched.series_command(data, mesh, 1, "nonlinear",
                                       ("tiles-amd", "tiles-seed", "native", "tiles", "warm", False))
        cmd[-1] = output
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               XFEMM_SOLVER_BACKEND="legacy", XFEMM_LEGACY_PCG_STORAGE="packed", PETSC_OPTIONS="")
    print(mesh, motion, flush=True)
    with output.with_suffix(".log").open("w") as log:
        subprocess.run([env.get("TIME_BIN", "/usr/bin/time"), "-o", output.with_suffix(".time"),
                        "-f", "%e %M", "timeout", "-k", "30s", "70m", *cmd, "--capture-local"],
                       env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    if moving:
        read_fixed(folder, 1, "amd", mesh=COARSE if mesh == "coarse" else DENSE)
    else:
        load_export(output.with_suffix(""), 6, matched.COUNTS[mesh, 1][1][0])
    for path in (output, output.with_suffix(".bin.local")):
        with path.open("rb") as stream:
            print(path, hashlib.file_digest(stream, "sha256").hexdigest(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    for resolution in ("coarse", "dense"):
        for workload in ("concentric", "eccentric"):
            capture(args.root, resolution, workload)
