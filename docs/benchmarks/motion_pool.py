"""Time four independent coarse-ring sweeps under a common four-CPU budget."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import time

from fixed_motion import COARSE, ROOT, check_boundary, check_pairs, read_fixed, recipe
from native_qualification import write_tables


JOBS = 4
CASES = (("exact", 4), ("paired", 2), ("paired", 4))


def schedule():
    for order, cases in enumerate((CASES, reversed(CASES)), 1):
        for variant, slots in cases:
            yield order, variant, slots, f"{order}-{slots}-{variant}"


def run_job(root, folder, variant, job):
    stem = folder / f"{job}-{variant}"
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               XFEMM_LEGACY_PCG_STORAGE="packed", XFEMM_SOLVER_BACKEND="legacy")
    command = [env.get("TIME_BIN", "/usr/bin/time"), "-o", stem.with_suffix(".time"),
               "-f", "%e %M", "timeout", "-k", "30s", "70m",
               ROOT / "cfemm/bin/native_machine_g5_5_test", root / "stator.json",
               "--coarse-fixed-cost", variant, stem.with_suffix(".bin")]
    with stem.with_suffix(".log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True, env=env)


def child_cpu():
    import resource
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def measure(root):
    # Limit the whole pool together. Let the OS schedule the solver helpers.
    cpus = sorted(os.sched_getaffinity(0))[:4]
    if len(cpus) < 4:
        raise ValueError("the pool experiment requires four available CPUs")
    os.sched_setaffinity(0, cpus)
    for _, variant, slots, name in schedule():
        folder = root / "pool" / name
        folder.mkdir(parents=True, exist_ok=True)
        print(f"Starting {name} on {cpus}", flush=True)
        cpu_start = child_cpu()
        start = time.monotonic()
        with ThreadPoolExecutor(max_workers=slots) as pool:
            futures = [pool.submit(run_job, root, folder, variant, j) for j in range(1, JOBS + 1)]
            for future in futures:
                future.result()
        clocks = dict(wall_s=time.monotonic()-start, cpu_s=child_cpu()-cpu_start, cpus=cpus)
        (folder / "clocks.json").write_text(json.dumps(clocks) + "\n")
        print(clocks, flush=True)


def totals(order, variant, slots, clocks, elapsed):
    wall, cpu = clocks["wall_s"], clocks["cpu_s"]
    if (len(elapsed) != JOBS or len(set(clocks["cpus"])) != 4
            or not 0 < cpu or not 0 < wall or min(elapsed) <= 0 or max(elapsed) > wall + .01
            or sum(elapsed) > slots * wall + .01 * JOBS):
        raise ValueError("inconsistent pool timings")
    return dict(order=order, variant=variant, slots=slots, jobs=JOBS,
                max_solver_workers=slots * (2 if variant == "paired" else 1),
                cpus=" ".join(map(str, clocks["cpus"])), wall_s=wall, cpu_s=cpu,
                mean_busy_cpus=cpu / wall, sweeps_per_hour=3600 * JOBS / wall,
                cpu_s_per_sweep=cpu / JOBS, longest_process_s=max(elapsed))


def report(root, output):
    rows, batches = [], []
    for order, variant, slots, name in schedule():
        folder = root / "pool" / name
        clocks = json.loads((folder / "clocks.json").read_text())
        serial = read_fixed(root, order, "exact", mesh=COARSE)
        control = read_fixed(root, order, variant, mesh=COARSE) if variant == "paired" else serial
        elapsed = []
        for j in range(1, JOBS + 1):
            trial = read_fixed(folder, j, variant, mesh=COARSE)
            check_boundary(trial, control, mesh=COARSE)
            if variant == "paired":
                check_pairs(trial, serial)
            points = trial[0]
            elapsed.append(float(points[0]["process_s"]))
            rows.append(dict(order=order, variant=variant, slots=slots, job=j,
                             process_s=elapsed[-1], peak_KiB=points[0]["peak_KiB"],
                             sweep_s=points[-1]["cumulative_s"],
                             iterations=sum(int(p["iterations"]) for p in points[:-1]),
                             pairs=sum(int(p.get("pairs", 0)) for p in points[:-1])))
        batches.append(totals(order, variant, slots, clocks, elapsed))
    if len({row["cpus"] for row in batches}) != 1:
        raise ValueError("CPU allocation changed between batches")
    write_tables(output, "coarse-motion-pool", rows, batches)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run", "report"))
    parser.add_argument("root", type=Path, help="completed coarse-boundary bank")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if (args.root / "stator.json").read_bytes() != recipe():
        parser.error("incorrect ring input")
    if args.mode == "run":
        measure(args.root)
    report(args.root, args.output or args.root)
