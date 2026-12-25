"""Matched-size radial machine study. Run from the checkout root, see performance-guide.md."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import i1

DATA = i1.DATA


def drawing(divisor, angle=15, diameter=None, linear=False, tight=True):
    name = "radial_machine_sliding" + ("_full" if divisor == 1 else "") + ".fem"
    text = (DATA / name).read_text()
    if tight:
        text = re.sub(r"(\[Precision\]\s*=\s*)\S+", r"\g<1>1e-12", text)
    if linear:
        text, count = re.subn(r"<BHPoints> = 9\n(?:[^\n]+\n){9}", "<BHPoints> = 0\n", text)
        if not count:
            raise ValueError("missing 1117 steel")
    text = re.sub(r"(\[MinAngle\]\s*=\s*)\S+", rf"\g<1>{angle}", text)
    if diameter:
        lines = text.splitlines(keepends=True)
        start, = (i for i, s in enumerate(lines) if s.startswith("[NumBlockLabels]"))
        for i in range(start + 1, start + 1 + int(lines[start].split("=")[1])):
            fields = lines[i].split("\t")
            if not 0 < float(fields[3]) <= diameter:
                fields[3] = str(diameter)
                lines[i] = "\t".join(fields)
        text = "".join(lines)
    return text.encode()


def tiled(angle=30, linear=False, tight=True):
    model = json.loads(i1.TILED.read_bytes())
    model["problem"]["minAngle"] = angle
    if tight:
        model["problem"]["precision"] = 1e-12
    if linear:
        steel, = (m for m in model["materials"] if m["name"] == "1117 Steel")
        del steel["bh"]
    return json.dumps(model).encode()


# Calibrated on counts only. The two anchors are the unmodified drawings
# (coarse) and unmodified tiled fixture (dense). Lengths in metres.
DIAMETER = {6: .0023875, 1: .00209375}
SIZE = {6: .001265625, 1: .001428125}
COUNTS = {
    ("coarse", 6): ((19052, 37333), (19061, 37320)),
    ("coarse", 1): ((101773, 201717), (101784, 200616)),
    ("dense", 6): ((40313, 79776), (40329, 79750)),
    ("dense", 1): ((240870, 479728), (240906, 478500)),
}


def sizing(density, div):
    return ["--tile-size", str(SIZE[div])] if density == "coarse" else []


def directory(root, density, div, steel, *, tiled_input=None, read_only=False):
    path = root / f"{density}-{360//div}-{steel}"
    if not read_only:
        path.mkdir(parents=True, exist_ok=True)
    name = "radial_machine_sliding" + ("_full" if div == 1 else "") + ".fem"
    dense = density == "dense"
    opts = dict(linear=steel == "linear", tight=steel != "original")
    inputs = {
        i1.TILED.name: (i1.TILED.read_bytes() if dense and not opts["tight"] else
                        tiled(30 if dense else 15, **opts)),
        name: ((DATA / name).read_bytes() if not dense and not opts["tight"] else
               drawing(div, 28 if dense else 15, DIAMETER[div] if dense else None, **opts)),
    }
    if tiled_input is not None:
        inputs[i1.TILED.name] = tiled_input
    for key, value in inputs.items():
        file = path / key
        if (read_only or file.exists()) and file.read_bytes() != value:
            raise ValueError(f"stale input {file}")
        if not read_only:
            file.write_bytes(value)
    return path


def check_size(row, density, div, method):
    pair = COUNTS[density, div]
    if (int(row["nodes"]), int(row["triangles"])) != pair[method != "conventional"]:
        raise ValueError(f"incorrect mesh {row}")


# I1's first pass visits the three loaded packed paths in N, C, M order,
# interspersed with other controls. Complete all six orderings.
COLD_ORDERS = ("NCM", "NMC", "CMN", "MNC", "MCN", "CNM")


def cold_cases(divisor, run):
    if run == 1:
        for div, method, variant, load, flags in i1.cases():
            if div == divisor and load != "asymmetric":
                yield method, variant, load, flags
        for method in ("conventional", "native"):
            yield method, "linked", "loaded", []
        yield "native", "packed-template", "loaded", ["--template-ordering"]
        for method in ("conventional", "materialized", "native"):
            yield method, "gamg", "loaded", []
    else:
        paths = {"N": "native", "C": "conventional", "M": "materialized"}
        for code in COLD_ORDERS[run - 1]:
            yield paths[code], "legacy", "loaded", []


def cold(root, run):
    for density in (("coarse", "dense") if run % 2 else ("dense", "coarse")):
        for div in (6, 1):
            data = directory(root, density, div, "original")
            for method, variant, load, flags in cold_cases(div, run):
                path = data / f"{run}-{method}-{variant}-{load}.csv"
                if path.exists():
                    continue
                if method != "conventional":
                    flags = flags + sizing(density, div)
                legacy = variant in ("linked", "packed-template", "legacy")
                rows = i1.run(div, method, "legacy" if legacy else variant, load, flags,
                              data=data, storage="linked" if variant == "linked" else "packed",
                              petsc=i1.PETSC + (" -pc_type gamg" if variant == "gamg" else ""))
                for row in rows:
                    check_size(row, density, div, method)
                    row.update(density=density, run=run, variant=variant)
                write(path, rows)


def write(path, rows):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def series_cases(steel, div):
    # Each (label, predecessor, method, plan, mode, PETSc) is one isolated process.
    yield "untiled", "", "conventional", "ordinary", "cold", False
    yield "expanded", "untiled", "materialized", "ordinary", "cold", False
    yield "global", "expanded", "native", "ordinary", "cold", False
    yield "template", "global", "native", "ordinary", "cold", False
    yield "packed", "template", "native", "ordinary", "cold", False
    yield "seed", "packed", "native", "ordinary", "warm", False
    yield "gamg", "packed", "native", "ordinary", "cold", True
    yield "gamg-seed", "gamg", "native", "ordinary", "warm", True
    if steel == "linear":
        for plan in (("tiles", "triples") if div == 1 else ("tiles", "implicit")):
            yield plan + "-fresh", "packed", "native", plan, "fresh", False
            yield plan, plan + "-fresh", "native", plan, "cold", False
            yield plan + "-seed", plan, "native", plan, "warm", False
    else:
        yield "tiles", "packed", "native", "tiles", "cold", False
        yield "tiles-seed", "tiles", "native", "tiles", "warm", False
        if div == 6:
            for plan in ("triples", "hybrid", "lagged-tiles", "short-tiles"):
                yield plan, "tiles-seed", "native", plan, "warm", False
            yield "tiles-gamg", "tiles-seed", "native", "tiles", "warm", True


def series_command(data, density, div, steel, case, *, size_divisor=None, sector_reference=False,
                   benchmark=None, tile_size=None, gram_study=None, capture_local=False,
                   global_order=False, gamg_guard=False):
    label, _, method, plan, mode, petsc = case
    if method == "conventional":
        path, = data.glob("*.fem")
        flags = ["--redraw", str(path)]
    else:
        path = data / i1.TILED.name
        size = sizing(density, size_divisor or div) if tile_size is None else ["--tile-size", str(tile_size)]
        flags = ["--tiled", str(path), *size]
    if method == "native" and label != "global":
        if not global_order:
            flags += ["--template-ordering"]
        if label != "template":
            flags += ["--stiffness-cache", "on", "--batch-volume"]
    if petsc:
        flags += ["--multigrid"]
    if gamg_guard:
        flags.append("--guard-gamg")
    if label in ("tiles-amd", "amd-outputs", "tiles-gram", "tiles-outputs"):
        flags.append("--newton-amd")
    if label in ("tiles-gram", "tiles-outputs"):
        flags.append("--local-gram")
    if capture_local:
        flags.append("--capture-local")
    if gram_study:
        flags += ["--gram-study", gram_study]
    if sector_reference:
        flags.append("--sector-reference")
    if label.endswith("-outputs"):
        flags.append("--native-outputs")
    cmd = [benchmark or i1.BENCH, "--method", method, "--instance-divisor", str(div), *flags,
           "--matched", steel, plan, mode, str(data / (label + ".bin"))]
    return cmd, hashlib.sha256(path.read_bytes()).hexdigest()


def run_series(root, density, div, steel, case, *, tiled_input=None, **options):
    label, _, method, plan, mode, petsc = case
    data = directory(root, density, div, steel, tiled_input=tiled_input)
    cmd, digest = series_command(data, density, div, steel, case, **options)
    stem = data / label
    marker = stem.with_suffix(".ok")
    identity = json.dumps([digest, cmd])
    if marker.exists() and marker.read_text() == identity:
        return
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               XFEMM_SOLVER_BACKEND="petsc" if petsc else "legacy",
               XFEMM_LEGACY_PCG_STORAGE="packed",
               PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000" if petsc else "")
    print(stem, flush=True)
    with stem.with_suffix(".log").open("w") as log:
        subprocess.run([os.getenv("TIME_BIN", "/usr/bin/time"), "-o", str(stem.with_suffix(".time")),
                        "-f", "%e %M", "timeout", "-k", "30s", "70m", *cmd],
                       stdout=log, stderr=subprocess.STDOUT, check=True, env=env)
    marker.write_text(identity)


def groups():
    for steel in ("linear", "nonlinear"):
        for div in (6, 1):
            for density in ("coarse", "dense"):
                yield density, div, steel


def run_bank(root):
    failed = []
    for density, div, steel in groups():
        for case in series_cases(steel, div):
            try:
                run_series(root, density, div, steel, case)
            except subprocess.CalledProcessError as exc:
                failed.append(str(exc))
                print(exc, flush=True)
    if failed:
        raise RuntimeError("\n".join(failed))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["cold", "series", "report"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    if args.mode == "cold":
        for run in range(1, len(COLD_ORDERS) + 1):
            cold(args.root, run)
    elif args.mode == "series":
        run_bank(args.root)
    else:
        from matched_report import report
        report(args.root, args.output)
