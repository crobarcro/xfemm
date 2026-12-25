"""Repeat the adverse sector comparisons in five interleaved rounds."""
import argparse
import csv
import statistics
from pathlib import Path
from tempfile import TemporaryDirectory

import gamg_sectors as sectors


def selected():
    with Path(__file__).with_name("gamg-sectors-summary.csv").open() as f:
        series = {(tuple(row[k] for k in ("density", "steel", "degrees", "closure", "clearance_um")),
                   row["ordering"], row["method"]): row for row in csv.DictReader(f)}
    cases = {}
    for group in sectors.groups():
        key = tuple(map(str, sectors.identity(group).values()))
        for order in ("template", "global"):
            cases[group, order] = [series[key, order, m] for m in ("base", "guard")]

    def ratio(case, metric):
        a, b = cases[case]
        return float(b[metric]) / float(a[metric])

    worst = {max(cases, key=lambda c: ratio(c, k)) for k in ("iterations", "assemblies", "peak_KiB")}
    return [(case, cases[case]) for case in cases if ratio(case, "total_s") > 1 or case in worst]


def measure(root, case, original, repeat, reverse, production):
    group, order = case
    sequence = ("guard", "base") if reverse else ("base", "guard")
    with TemporaryDirectory(dir=root) as work:
        _, totals, _ = sectors.qualify(Path(work), group, True, [(order, sequence)], production=production)
    row = dict(**sectors.identity(group), ordering=order, repeat=repeat, first=sequence[0])
    for ref in original:
        method = ref["method"]
        trial, = (s for s in totals if s["method"] == method)
        for k in ("nodes", "triangles", "sha256"):
            if trial[k] != ref[k]:
                raise ValueError(f"changed input or mesh for {case}")
            row[k] = trial[k]
        for k in ("total_s", "linear_s", "solve_s", "assembly_s", "post_s", "process_s",
                  "peak_KiB", "iterations", "assemblies"):
            row[method+"_"+k] = trial[k]
        if method == "guard":
            for k in ("max_A", "torque_error", "fx_error", "fy_error", "max_current", "max_flux", "max_voltage"):
                row[k] = trial[k]
            if not production:
                for k in ("guarded", "solves", "bound_s"):
                    row[k] = trial[k]
    row["ratio"] = row["guard_total_s"]/row["base_total_s"]
    return row


def run(root, production):
    root.mkdir(parents=True, exist_ok=True)
    cases = selected()
    name = "gamg-production.csv" if production else "gamg-repeats.csv"
    with (root / name).open("x") as f:
        for r in range(5):
            for i, (case, original) in enumerate(cases):
                # Repeat the two consistent inactive slowdowns on the
                # uninstrumented path. Cross-check the other cases once.
                if production and r and case not in (
                        (("coarse", "linear", 2, False, 2000), "global"),
                        (("coarse", "linear", 6, False, 1485), "global")):
                    continue
                row = measure(root, case, original, r+1, (i+r) % 2, production)
                if i == r == 0:
                    writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
                print(r+1, case, row["ratio"], flush=True)


def summarize(root):
    with (root / "gamg-repeats.csv").open() as f:
        rows = list(csv.DictReader(f))
    cases = selected()
    if len(rows) != 5 * len(cases):
        raise ValueError("incomplete series")
    totals = []
    for i, ((group, order), (base, guard)) in enumerate(cases):
        label = dict(**sectors.identity(group), ordering=order)
        runs = rows[i::len(cases)]
        for r, row in enumerate(runs):
            expected = dict(**label, repeat=r+1, first=("base", "guard")[(i+r) % 2],
                            sha256=base["sha256"], nodes=base["nodes"], triangles=base["triangles"])
            if any(row[k] != str(v) for k, v in expected.items()):
                raise ValueError(f"unexpected pair {row}")
        ratios = [float(row["guard_total_s"])/float(row["base_total_s"]) for row in runs]
        summary = dict(**label, original_ratio=float(guard["total_s"])/float(base["total_s"]),
                       min_ratio=min(ratios), median_ratio=statistics.median(ratios),
                       max_ratio=max(ratios), slower=sum(x > 1 for x in ratios))
        for method in ("base", "guard"):
            for metric in ("total_s", "linear_s", "peak_KiB", "iterations", "assemblies"):
                key = method+"_"+metric
                summary[key] = statistics.median(float(row[key]) for row in runs)
        totals.append(summary)
    with (root / "gamg-repeats-summary.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(totals[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--summary-only", action="store_true")
    mode.add_argument("--production", action="store_true")
    args = parser.parse_args()
    if not args.summary_only:
        run(args.root, args.production)
    if not args.production:
        summarize(args.root)
