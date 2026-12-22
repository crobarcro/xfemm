"""Serial live controls and sparse Gram experiments. See ../local-replay.md."""
import argparse
import os
from pathlib import Path
import subprocess

from report import digest, matched, ordinary, physical, series, write_tables
from fixed_motion import COARSE, DENSE, compare_fixed, read_fixed, recipe
from native_qualification import compare


def motion(folder, mesh, run, gram, report_only, *, native_outputs=False):
    folder.mkdir(parents=True, exist_ok=True)
    model = folder / "stator.json"
    stem = folder / f"{run}-amd"
    if not report_only:
        model.write_bytes(recipe())
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                   XFEMM_SOLVER_BACKEND="legacy", XFEMM_LEGACY_PCG_STORAGE="packed", PETSC_OPTIONS="")
        cmd = [env.get("TIME_BIN", "/usr/bin/time"), "-o", stem.with_suffix(".time"),
               "-f", "%e %M", "timeout", "-k", "30s", "70m", "cfemm/bin/native_machine_g5_5_test",
               model, "--coarse-fixed-cost" if mesh == "coarse" else "--fixed-cost", "amd",
               stem.with_suffix(".bin")]
        print(stem, flush=True)
        if gram:
            cmd.append("--gram-native-outputs" if native_outputs else "--local-gram")
        with stem.with_suffix(".log").open("w") as log:
            subprocess.run(cmd, env=env, stdout=log,
                           stderr=subprocess.STDOUT, check=True)
    if model.read_bytes() != recipe():
        raise ValueError("changed machine")
    result = read_fixed(folder, run, "amd", mesh=COARSE if mesh == "coarse" else DENSE)
    for p in result[0]:
        p["sha256"] = digest(model)
    return result


def live(root, history, output, report_only):
    details, summaries = [], []
    trajectories = {}
    for run, order in enumerate(("forward", "reverse"), 1):
        for mesh in (("coarse", "dense") if run == 1 else ("dense", "coarse")):
            group = mesh, 1, "nonlinear"
            for moving in (False, True):
                path = "eccentric" if moving else "concentric"
                folder = root / order / mesh / path
                results = {}
                for kind in (("native", "gram") if run == 1 else ("gram", "native")):
                    gram = kind == "gram"
                    if moving:
                        result = motion(folder / kind, mesh, run, gram, report_only)
                    else:
                        case = ("tiles-gram" if gram else "tiles-amd", "tiles-amd" if gram else "tiles-seed",
                                "native", "tiles", "warm", False)
                        if not report_only:
                            matched.run_series(folder, *group, case)
                        result = series(matched.directory(folder, *group), *group, case)
                    if any(int(p["gram_patterns"]) != (42 if gram else 0) or int(p["iterations"])
                           or int(p.get("rejected_assemblies", 0)) for p in result[0]):
                        raise ValueError("unexpected factorization or retry")
                    # Changing the factorization changes rounding. Let Newton
                    # converge independently but require reproducible counts.
                    trajectory = [int(p["assemblies"]) for p in result[0]]
                    key = mesh, path, kind
                    if trajectories.setdefault(key, trajectory) != trajectory:
                        raise ValueError("non-repeatable Newton counts")
                    results[kind] = result
                (compare_fixed if moving else compare)(results["gram"], results["native"])
                for a, b in zip(results["gram"][0], results["native"][0]):
                    if any(a[k] != b[k] for k in ("sha256", "nodes", "rows", "seed")):
                        raise ValueError("changed Newton workload")
                    a["extra_steps"] = int(a["assemblies"]) - int(b["assemblies"])
                old = None
                if history is not None and not moving:
                    data = matched.directory(history / order, *group)
                    old = ordinary(history, data, group, "baseline")[0]
                for kind, (points, _) in results.items():
                    if old is not None:
                        physical(points, old)
                    labels = dict(mesh=mesh, motion=path, order=order, elimination=kind)
                    details.extend(dict(labels, **p) for p in points)
                    accepted = points[:-1] if moving else points
                    clocks = ("setup_s", "solve_s", "assembly_s", "local_s", "factor_s", "trace_assembly_s",
                              "trace_s", "recovery_s", "post_s")
                    times = {k: sum(float(p[k]) for p in accepted) for k in clocks}
                    summaries.append(dict(labels, nodes=points[0]["nodes"], steps=sum(
                        int(p["assemblies"])-1 for p in accepted), total_s=accepted[-1]["cumulative_s"],
                        baseline_s="" if old is None else old[-1]["cumulative_s"],
                        process_s=points[0]["process_s"], peak_KiB=points[0]["peak_KiB"], **times))
                write_tables(output, "local-live", details, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("history", type=Path, nargs="?", help="optional completed history bank")
    parser.add_argument("--output", type=Path, default=Path("docs/benchmarks"))
    parser.add_argument("--report-only", action="store_true")
    live(**vars(parser.parse_args()))
