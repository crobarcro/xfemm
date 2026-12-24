"""Live serial Newton experiments. Run from the repository root."""
import argparse
import hashlib
import subprocess
import tempfile
from pathlib import Path

import numpy as np

import matched
from matched_report import series
from native_qualification import write_tables
import precision_baseline as baseline


MODES = ("control", "split", "reach", "runs", "reserve", "indexed", "combined")
CLOCKS = ("setup_s", "solve_s", "linear_s", "assembly_s", "post_s", "local_s", "extract_s",
          "layout_s", "scatter_s", "boundary_s", "gram_s", "forward_s", "product_s", "numeric_s",
          "convert_s", "trace_s", "insert_s", "recovery_s")
COUNTS = ("assemblies", "forward_entries", "visits", "gram_products", "layout_hits", "layout_builds")


def workload(root, mesh, moving, mode, run, *, capture_local=False):
    variant = None if mode == "control" else mode
    if moving:
        return baseline.motion(root, mesh, "outputs", run, gram_study=variant)
    group = mesh, 1, "nonlinear"
    case = next(c for c in baseline.cases("nonlinear", 1) if c[0] == "tiles-outputs")
    folder, options, counts = baseline.inputs(root, group, case)
    options["capture_local"] = capture_local
    if run:
        matched.run_series(folder, *group, case, gram_study=variant, **options)
    data = matched.directory(folder, *group, read_only=True, tiled_input=options.pop("tiled_input"))
    return series(data, *group, case, counts=counts, matching_seams=True, gram_study=variant, **options)


def verify(trial, control, mode, moving):
    points, fields = trial
    reference, expected = control
    if len(points) != len(reference):
        raise ValueError("incomplete sweep")
    if not np.array_equal(fields.view(np.uint64), expected.view(np.uint64)):
        raise ValueError("field or coordinate change")
    keys = ("sha256", "nodes", "rows", "stored_bytes", "angle_deg", "seed", "assemblies", "corrections",
            "iterations", "residual", "fx", "fy", "torque")
    if mode != "two-pass":
        keys += ("forward_entries",)
    keys += ("peak_T", "trial_peak_T", "factors") if moving else ("triangles", "builds")
    keys += tuple(k + str(i) for k in ("current", "flux", "voltage") for i in range(3))
    for i, (p, q) in enumerate(zip(points, reference)):
        for k in keys:
            if p[k] != q[k]:
                raise ValueError(f"{mode} point {i} changed {k}")
        if int(p["expansions"]) or not int(p["native_outputs"]) or int(p["iterations"]):
            raise ValueError("expected native scalar queries and direct solves")
        steps = int(p["assemblies"]) - 1
        if int(p["factors" if moving else "builds"]) != 42*steps:
            raise ValueError("unexpected refactorisation count")
        indexed = mode in ("indexed", "combined")
        builds = int(indexed and i == 0)
        if (int(p["layout_builds"]) != builds or int(p["layout_hits"]) != indexed*steps - builds
                or bool(int(p["layout_bytes"])) != (indexed and steps > 0)):
            raise ValueError(f"{mode} point {i} incorrect row reuse")
        if mode in ("control", "two-pass"):
            if any(float(p[k]) for k in ("visits", "gram_products", "forward_s", "product_s")):
                raise ValueError("unexpected Gram diagnostics")
            if mode == "two-pass" and float(p["forward_entries"]):
                raise ValueError("unexpected forward work counter")
        if not steps:
            continue
        t = {k: float(p[k]) for k in CLOCKS}
        if (not all(np.isfinite(v) and v >= 0 for v in t.values())
                or abs(t["layout_s"] + t["scatter_s"] + t["boundary_s"] - t["extract_s"]) > 1e-8
                or t["forward_s"] + t["product_s"] > t["gram_s"] + 1e-8):
            raise ValueError("inconsistent subclocks")
        if mode == "fused-reach":
            if (int(p["visits"]) < int(p["forward_entries"]) or int(p["gram_products"])
                    or t["forward_s"] or t["product_s"]):
                raise ValueError("expected fused traversal without split diagnostics")
            continue
        if mode not in ("control", "two-pass") and (min(t["forward_s"], t["product_s"]) <= 0
                                  or int(p["gram_products"]) < int(p["forward_entries"])
                                  or int(p["visits"]) < int(p["forward_entries"])):
            raise ValueError("missing split work")


def schedule(moving, candidate="combined"):
    modes = ("control", candidate) if moving else MODES
    for order, seq in (("forward", modes), ("reverse", reversed(modes))):
        for mode in seq:
            yield order, mode


def comparison_schedule(candidate):
    # Each method occupies each position twice. Reverse adjacent blocks
    # to limit the effect of slow changes in host load.
    code = {"fused-reach": "F", "two-pass": "U"}[candidate]
    names = {"C": "control", "S": "reach", code: candidate}
    for pattern in ("CSX", "XSC", "SCX", "XCS", "CXS", "SXC"):
        order = pattern.replace("X", code)
        for letter in order:
            yield order, names[letter]


def study(folder, mesh, task, run, *, comparison=None):
    moving = task != "series"
    candidate = "reach" if task == "motion-reach" else "combined"
    reference = None
    split = None
    visits = None
    sequence = comparison_schedule(comparison) if comparison else schedule(moving, candidate)
    for order, mode in sequence:
        path = folder / order / mode
        trial = workload(path, mesh, moving, mode, run)
        if reference is None:
            reference = trial
        verify(trial, reference, mode, moving)
        points, fields = trial
        if comparison and mode in ("reach", "fused-reach"):
            counts = [int(p["visits"]) for p in points]
            if visits is None:
                visits = counts
            if counts != visits:
                raise ValueError("inconsistent sparse traversal counts")
        if mode not in ("control", "fused-reach", "two-pass"):
            work = [p["gram_products"] for p in points]
            if split is None:
                split = work
            if work != split:
                raise ValueError("product count changed")
        measured = points[:-1] if moving else points
        first = points[0]
        summary = {k: first[k] for k in ("nodes", "rows", "peak_KiB", "process_s", "sha256")}
        summary.update(layout_bytes=max(int(p["layout_bytes"]) for p in measured),
                       total_s=measured[-1]["cumulative_s"],
                       bin_sha256=hashlib.sha256(fields).hexdigest())
        baseline.profile(measured, summary, True, count_forward=mode != "two-pass")
        for key in CLOCKS + COUNTS:
            summary[key] = sum(float(p[key]) for p in measured)
        for row in [*points, summary]:
            row.update(density=mesh, workload=task, order=order, mode_id=mode)
        print(mesh, order, mode, round(summary["total_s"], 3), flush=True)
        yield points, summary


def paired_replay(root, output, comparison, prefix):
    """Keep only one full trajectory of local matrices on disk at once."""
    output.mkdir(parents=True, exist_ok=True)
    first_order, _ = next(comparison_schedule(comparison))
    method = "paired-two-pass" if comparison == "two-pass" else "paired-gram"
    for mesh in ("coarse", "dense"):
        control = workload(root / "series" / mesh / first_order / "control", mesh, False, "control", False)
        with tempfile.TemporaryDirectory(dir=root) as temp:
            trial = workload(Path(temp), mesh, False, "control", True, capture_local=True)
            verify(trial, control, "control", False)
            archive, = Path(temp).rglob("tiles-outputs.bin.local")
            subprocess.run(["cfemm/bin/native_local_replay", method, archive,
                            output / f"{prefix}-paired-{mesh}.csv"], timeout=4200, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["series", "motion", "motion-reach", "report", "paired"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--fused", dest="comparison", action="store_const", const="fused-reach",
                       help="compare scan and profiled sparse traversal with fused reach")
    group.add_argument("--two-pass", dest="comparison", action="store_const", const="two-pass",
                       help="compare scan and profiled sparse traversal with unprofiled two-pass traversal")
    args = parser.parse_args()
    prefix = {None: "gram-study", "fused-reach": "gram-fused", "two-pass": "gram-two-pass"}[args.comparison]
    if args.action == "paired":
        if not args.comparison:
            parser.error("paired requires --fused or --two-pass series controls")
        return paired_replay(args.root, args.output, args.comparison, prefix)
    if args.comparison and args.action == "motion-reach":
        parser.error("use motion for the three-method comparison")
    details, summaries = [], []
    tasks = ("series", "motion") if args.comparison else ("series", "motion", "motion-reach")
    for task in tasks:
        # The follow-up uses a separate pair of contemporary controls.
        if task == "motion-reach" and args.action == "report" and not (args.root / task).exists():
            continue
        if args.action not in ("report", task):
            continue
        for mesh in ("coarse", "dense"):
            path = args.root / task / mesh
            for points, summary in study(path, mesh, task, args.action != "report", comparison=args.comparison):
                details.extend(points)
                summaries.append(summary)
    if args.action == "report":
        args.output.mkdir(parents=True, exist_ok=True)
        write_tables(args.output, prefix, details, summaries)


if __name__ == "__main__":
    main()
