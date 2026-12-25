"""Reproduce the one-rank #167 diagnostics and uninstrumented motion controls."""

import argparse
import hashlib
import os
from pathlib import Path
import re
import subprocess

import numpy as np
from scipy.sparse import csr_matrix

import fixed_motion
from native_qualification import write_tables
from precision_baseline import MOVING, motion

OPTIONS = "-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000"
RESOLVED = "-pc_gamg_esteig_ksp_max_it 30"
CASES = {"base": "", "resolved": RESOLVED, "rebuild": "-pc_gamg_reuse_interpolation false",
         "both": RESOLVED + " -mg_levels_ksp_chebyshev_esteig_steps 30"}
PROBES = {"zeros": "-pc_gamg_threshold 0", "weak": "-pc_gamg_threshold 0.02",
          "mild": "-pc_gamg_aggressive_coarsening 0",
          "fineonly": "-mg_levels_4_ksp_chebyshev_esteig 0,0.1,0,1.45",
          "safer": "-mg_levels_ksp_chebyshev_esteig 0,0.1,0,1.45"}
EXE = "cfemm/bin/native_gamg_study"


def check_guard(log, counts):
    """Match every bound to a solve. A pose change starts a fresh guard."""
    data = list(parse(log, "guard"))
    expected = [(pose, step) for pose, n in enumerate(counts) for step in range(n)]
    if [(int(g["pose"]), int(g["step"])) for g in data] != expected:
        raise ValueError(f"unexpected guarded steps in {log}")
    active = False
    for g in data:
        if int(g["step"]) == 0:
            active = False
        bound = float(g["upper"])
        active |= bound > 2.2
        if (not np.isfinite(bound) or bound < 1 or not 1 <= int(g["passes"]) <= 5
                or (bound > 2.2 and int(g["passes"]) != 5)
                or int(g["active"]) != active or not 0 < float(g["bound_s"]) < 1800):
            raise ValueError(f"invalid guard record {g}")
    return data


def sweep(root, run, reverse, guard=False):
    rows, summaries = [], []
    for density in MOVING:
        # Counterbalance the two orderings. Use --reverse in a fresh directory
        # for another independent series in the opposite execution order.
        sequence = [("base", "gamg"), ("both", "gamg"),
                    ("both", "global"), ("base", "global")]
        if guard:
            sequence[2:2] = [("guard", "gamg"), ("guard", "global")]
        if reverse:
            sequence.reverse()
        trials = {}
        for case, variant in sequence:
            trials[case, variant] = motion(root / case, density, variant, run,
                                           gamg_estimate_steps=30 if case == "both" else None,
                                           gamg_guard=case == "guard", automatic_estimates=case == "base")
        for (case, variant), trial in trials.items():
            for control in ("gamg", "global"):
                fixed_motion.compare_fixed(trial, trials["base", control])
            points = trial[0]
            measured = points[:-1]
            summary = dict(density=density, variant=variant, case=case,
                           nodes=points[0]["nodes"], peak_KiB=points[0]["peak_KiB"],
                           total_s=measured[-1]["cumulative_s"], process_s=points[0]["process_s"])
            for k in ("assemblies", "iterations", "linear_s", "assembly_s", "solve_s"):
                summary[k] = sum(float(p[k]) for p in measured)
            for k in ("max_A", "fx_error", "fy_error", "torque_error", "max_current",
                      "max_flux", "max_voltage"):
                summary[k] = max(float(p[k]) for p in points)
            if case == "guard":
                log = root / case / "motion" / density / variant / f"1-{variant}.log"
                data = check_guard(log, [int(p["assemblies"])-1 for p in points])
                for pose, p in enumerate(measured):
                    steps = [g for g in data if int(g["pose"]) == pose]
                    p.update(guarded=sum(int(g["active"]) for g in steps),
                             passes=sum(int(g["passes"]) for g in steps),
                             bound_s=sum(float(g["bound_s"]) for g in steps),
                             max_bound=max(float(g["upper"]) for g in steps))
                    control, reference = trials["base", variant]
                    if p["guarded"] == 0 and (p["iterations"] != control[pose]["iterations"]
                                              or not np.array_equal(trial[1][pose], reference[pose])):
                        raise ValueError(f"inactive guard changed {density} {variant} pose {pose}")
                for k in ("guarded", "passes", "bound_s"):
                    summary[k] = sum(p[k] for p in measured)
            summaries.append(summary)
            for p in points:
                rows.append(dict(case=case, **p))
        write_tables(root, "gamg-guard-motion" if guard else "gamg-motion", rows, summaries)


def diagnostic(stem, cmd, extra=""):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               XFEMM_SOLVER_BACKEND="petsc", PETSC_OPTIONS=f"{OPTIONS} {extra}")
    print(stem, flush=True)
    with Path(f"{stem}.log").open("w") as log:
        subprocess.run([os.getenv("TIME_BIN", "/usr/bin/time"), "-o", f"{stem}.time",
                        "-f", "%e %M", "timeout", "-k", "30s", "30m", *cmd],
                       stdout=log, stderr=subprocess.STDOUT, env=env, check=True)


def capture(root, historical):
    for density in MOVING:
        folder = root / density
        folder.mkdir(parents=True, exist_ok=True)
        mode = "--coarse-fixed-cost" if density == "coarse" else "--fixed-cost"
        source = folder / "stator.json"
        source.write_bytes(fixed_motion.recipe())
        stem = folder / ("old" if historical else "1-gamg")
        diagnostic(stem, [historical or EXE, source, mode, "gamg", f"{stem}.bin",
                          "--first-gamg" if historical else "--capture-gamg"])


def replay(root, guard=False):
    for density in MOVING:
        folder = root / density
        for order in ("same", "permuted"):
            if guard:
                diagnostic(folder / f"{order}-guard",
                           [EXE, "--guard-replay", folder / "1-gamg.bin", order, "8"], "-ksp_view")
                continue
            for case, extra in CASES.items():
                if case == "rebuild" and order != "same":
                    continue
                diagnostic(folder / f"{order}-{case}",
                           [EXE, "--replay", folder / "1-gamg.bin", order, "8"], extra + " -ksp_view")
    if guard:
        return
    for case, extra in PROBES.items():
        for order in (("same", "permuted") if case == "fineonly" else ("same",)):
            diagnostic(root / "dense" / f"{order}-{case}",
                       [EXE, "--replay", root / "dense/1-gamg.bin", order, "1"], extra + " -ksp_view")


def spectrum(folder, n):
    """PETSc binary format for this study (32-bit indices, complex double)."""
    archive = folder / "1-gamg.bin.0"
    with archive.open("rb") as f:
        ident, m, cols, nz = np.fromfile(f, ">i4", 4)
        if (ident, m, cols) != (1211216, n, n) or not n <= nz <= 100*n:
            raise ValueError("wrong PETSc build or matrix")
        ptr = np.r_[0, np.fromfile(f, ">i4", n).cumsum()]
        col = np.fromfile(f, ">i4", nz).astype(int)
        data = np.fromfile(f, ">c16", nz)
        if ptr[-1] != nz or len(data) != nz or data.imag.any():
            raise ValueError("expected real magnetostatics in complex PETSc")
    A = csr_matrix((data.real.astype(float), col, ptr), shape=(n, n))
    d = A.diagonal()
    if d.min() <= 0 or np.max(np.abs(A-A.T)) > 1e-12:
        raise ValueError("unexpected diagonal or symmetry")
    A.data /= np.sqrt(d[np.repeat(np.arange(n), np.diff(ptr))]*d[col])
    region = np.loadtxt(folder / "1-gamg.bin.map", usecols=1, dtype=int)
    x = np.random.default_rng(167).normal(size=n)
    for _ in range(100):
        y = A @ x
        x = y / np.linalg.norm(y)
    bound = x @ (A @ x)
    return dict(sha256=hashlib.sha256(archive.read_bytes()).hexdigest(), rayleigh=bound,
                age_mass=np.sum(x[region & 1 != 0]**2), weld_mass=np.sum(x[region & 2 != 0]**2),
                extreme_mass=np.sum(x[d > 8]**2), extreme_rows=np.sum(d > 8))


def parse(path, kind):
    for line in path.read_text().splitlines():
        if line.startswith(kind + " "):
            yield dict(item.split("=", 1) for item in line.split()[1:])


def analyse(root, historical, guard=False):
    rows, summaries = [], []
    for density, (n, _) in MOVING.items():
        folder = root / density
        current = folder / "1-gamg.log"
        geometry = next(parse(current, "geometry"))
        spectral = spectrum(folder, n)
        steps = [x for x in parse(current, "krylov") if x["pose"] == "0"]
        if len(steps) != 8 or int(geometry["nodes"]) != n:
            raise ValueError("unexpected Newton trajectory or triangulation")
        experiments = (("same", CASES), ("permuted", ("base", "resolved", "both")),
                       ("same", PROBES if density == "dense" else ()),
                       ("permuted", ("fineonly",) if density == "dense" else ()),
                       ("historical", ("base",) if historical else ()))
        if guard:
            experiments = [(order, ("guard",)) for order in ("same", "permuted")]
        for order, cases in experiments:
            for case in cases:
                old = order == "historical"
                stem = "old" if old else f"{order}-{case}"
                log = folder / (stem+".log")
                seq, hier, delta = (list(parse(log, k)) for k in ("krylov", "hierarchy", "comparison"))
                support = next(parse(log, "support"))
                count = 1 if case in PROBES else len(steps)
                if len(seq) != count or len(hier) != count or (not old and len(delta) != count):
                    raise ValueError(f"incomplete replay {log}")
                key = dict(density=density, ordering="global" if order == "permuted" else "template",
                           case="historical" if old else case)
                # With reuse PETSc gets bounds from GAMG on the first step,
                # then uses the Chebyshev smoother's own GMRES estimator.
                view = log.read_text().split("krylov pose=")
                bounds = check_guard(log, [count]) if guard else []
                for i, (k, h) in enumerate(zip(seq, hier)):
                    if not old and case in (*CASES, "fineonly", "safer", "guard"):
                        fine_level = max(int(x[1:]) for x in h if x.startswith("n") and x[1:].isdigit())
                        fine = view[i].split(f"KSP Object: (mg_levels_{fine_level}_)")[1]
                        target = re.search(r"eigenvalue targets used: .*?max ([\d.]+)", fine)[1]
                        if guard:
                            k.update(bounds[i])
                        if guard and int(k["active"]):
                            if not np.isclose(float(target), float(k["upper"]), rtol=1e-5):
                                raise ValueError(f"PETSc did not apply the guard at {log} {i}")
                        else:
                            k["estimated_max"] = re.search(
                                r"eigenvalues (?:provided|estimated via gmres).*?max ([\d.]+)", fine)[1]

                        k["target_max"] = target
                    if (int(k["step"]) != i or k["step"] != h["step"] or int(k["reason"]) != 2
                            or not 0 <= float(k["true_rel"]) < 1e-7):
                        raise ValueError(f"unexpected convergence at {log} {i}")
                    if not old:
                        rel = float(delta[i]["solution_rel"])
                        if (not 0 <= rel < 1e-7 or k["warm"] != steps[i]["warm"]
                                or (case == "base" and order == "same" and
                                    (rel != 0 or k["its"] != steps[i]["its"]))):
                            raise ValueError(f"solution or iteration mismatch at {log} {i}")
                        k["solution_rel"] = rel
                    rows.append({**key, **k, **h})
                info = next(parse(log, "geometry")) if old else geometry
                if old and int(info["nodes"]) != (101784 if density == "coarse" else 240906):
                    raise ValueError("unexpected historical control")
                estimate = {k: seq[0][k] for k in ("estimated_max", "target_max") if k in seq[0]}
                summaries.append({**key, **info, **support, **estimate,
                                  **({} if old else spectral), "first": seq[0]["its"],
                                  "solves": count, "iterations": sum(int(k["its"]) for k in seq),
                                  "max_true_rel": max(float(k["true_rel"]) for k in seq)})
    write_tables(root, "gamg-guard-replay" if guard else "gamg-replay", rows, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["capture", "replay", "analyse", "motion", "check"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--historical", help="diagnostic executable built with the earlier Tangle writer")
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--guard", action="store_true", help="study the adaptive finest-grid bound")
    args = parser.parse_args()
    if args.action == "capture":
        capture(args.root, args.historical)
    elif args.action == "replay":
        replay(args.root, args.guard)
    elif args.action == "analyse":
        analyse(args.root, args.historical, args.guard)
    else:
        sweep(args.root, args.action == "motion", args.reverse, args.guard)
