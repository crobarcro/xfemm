"""Run the pre-instancing comparison serially from the xfemm checkout root."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import matched


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def controls(div, steel):
    warm = "seed" if steel == "linear" else "gamg-seed"
    plan = ("tiles" if div == 1 else "implicit-seed") if steel == "linear" else "tiles-seed"
    return ["baseline", "current", warm, plan]


def identity(root, stem, drawing):
    return json.dumps([digest(drawing), digest(root / (stem.name + "-run"))])


def conventional(root, data, div, label):
    drawing, = data.glob("*.fem")
    stem = data / label
    marker = stem.with_suffix(".ok")
    spec = identity(root, stem, drawing)
    if marker.exists() and marker.read_text() == spec:
        return
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               XFEMM_SOLVER_BACKEND="legacy", PETSC_OPTIONS="",
               XFEMM_LEGACY_PCG_STORAGE="packed" if label == "current" else "linked")
    print(time.asctime(), stem, flush=True)
    with stem.with_suffix(".log").open("w") as log:
        subprocess.run([os.getenv("TIME_BIN", "/usr/bin/time"), "-o", stem.with_suffix(".time"),
                        "-f", "%e %M", "timeout", "-k", "30s", "4h", root / (label + "-run"),
                        drawing, stem, str(360 // div), "raw" if label == "raw" else "measure"],
                       stdout=log, stderr=subprocess.STDOUT, check=True, env=env)
    marker.write_text(spec)


def groups(sector):
    for group in matched.groups():
        if not sector or group[1] == 6:
            yield group


def run(root, sector=False):
    for density, div, steel in groups(sector):
        cases = {c[0]: c for c in matched.series_cases(steel, div)}
        variants = controls(div, steel)
        for order in ("forward", "reverse"):
            bank = root / order
            data = matched.directory(bank, density, div, steel)
            if steel == "linear" and order == "forward":
                conventional(root, data, div, "raw")
            for label in variants if order == "forward" else reversed(variants):
                if label in ("baseline", "current"):
                    conventional(root, data, div, label)
                else:
                    print(time.asctime(), flush=True)
                    matched.run_series(bank, density, div, steel, cases[label])
            for ext in (".tri", ".age", ".bin"):
                if digest(data / ("baseline" + ext)) != digest(data / ("current" + ext)):
                    raise ValueError(f"untiled mismatch {data} {ext}")
            print(time.asctime(), "checked", data, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--sector", action="store_true", help="limit the replay to 60 degrees")
    run(**vars(parser.parse_args()))
