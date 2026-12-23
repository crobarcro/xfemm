"""Repeat the six-point AMD follow-up using completed history and matched banks."""
import argparse
from pathlib import Path

from report import compare_mesh, digest, matched, ordinary, physical, series, write_tables


def record(points, path, order, mesh, historical, packed):
    if len(points) != 6 or any(int(p["iterations"]) for p in points):
        raise ValueError("expected six direct solves without Krylov iterations")
    for p in points:
        p.update(order=order, density=mesh)
    total = float(points[-1]["cumulative_s"])
    return dict(density=mesh, order=order, nodes=points[0]["nodes"], total_s=total,
                baseline_s=historical, previous_s=packed, vs_baseline=historical/total,
                vs_previous=packed/total, peak_KiB=points[0]["peak_KiB"],
                sha256=digest(path / "radial_machine_tiled.json"),
                **{k: sum(float(p[k]) for p in points) for k in
                   ("mesh_s", "solve_s", "local_s", "factor_s", "trace_s", "post_s")})


def run(root, reference, output):
    rows, summaries = [], []
    cases = {c[0]: c for c in matched.series_cases("nonlinear", 1)}
    case = ("tiles-amd", "tiles-seed", "native", "tiles", "warm", False)
    for order, meshes in (("forward", ("coarse", "dense")), ("reverse", ("dense", "coarse"))):
        for mesh in meshes:
            group = mesh, 1, "nonlinear"
            data = matched.directory(root / order, *group)
            baseline, _ = ordinary(root, data, group, "baseline")
            previous = series(data, *group, cases["tiles-seed"])
            expanded = series(matched.directory(reference, *group), *group, cases["expanded"])
            matched.run_series(root / order, *group, case)
            trial = series(data, *group, case)
            for control in (expanded, previous):
                compare_mesh(trial, control)
            physical(trial[0], baseline)
            summaries.append(record(trial[0], data, order, mesh, baseline[-1]["cumulative_s"],
                                    previous[0][-1]["cumulative_s"]))
            rows.extend(trial[0])
    write_tables(output, "amd", rows, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "reference", "output"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
