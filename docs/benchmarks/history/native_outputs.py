"""Single-worker full-ring output comparison on the same recovered solutions."""
import argparse
import hashlib
from pathlib import Path

import numpy as np

from local_live import compare, compare_fixed, matched, motion, series, write_tables


def check_pair(native, expanded, moving):
    rows, fields = native
    reference, control = expanded
    count = 10 if moving else 6
    if (len(rows) != count or len(reference) != count or fields.shape != control.shape or
            not np.array_equal(fields.view(np.uint64), control.view(np.uint64))):
        raise ValueError("different recovered fields or coordinates")
    for i, (p, q) in enumerate(zip(rows, reference)):
        if any(p[k] != q[k] for k in ("sha256", "nodes", "rows", "assemblies", "seed", "residual",
                                       "angle_deg", "stored_bytes", "A", "B", "C")):
            raise ValueError("changed Newton workload")
        if not moving and any(p[k] != q[k] for k in ("triangles", "air", "steel_elements", "coils", "magnets")):
            raise ValueError("changed material counts")
        for row, direct in ((p, True), (q, False)):
            # The reference also reopens FPProc to verify the rejected motion.
            expected = 0 if direct else i+1+int(moving and i >= 8)
            if (int(row["expansions"]) != expected or int(row["native_outputs"]) != direct
                    or int(row["gram_patterns"]) != 42 or int(row["iterations"])
                    or int(row.get("rejected_assemblies", 0)) or not float(row["post_s"]) > 0
                    or (moving and (float(row["expand_s"]) == 0.) != direct)):
                raise ValueError("unexpected expansion, timing or solver state")
        if any(float(p[k]) != float(q[k]) for k in ("torque", "fx", "fy")):
            raise ValueError("different air-gap load")
        if moving:
            p["peak_error"] = abs(float(p["peak_T"]) - float(q["peak_T"]))
            if not p["peak_error"] <= 1.e-10:
                raise ValueError("different peak steel field")
    (compare_fixed if moving else compare)(native, expanded)
    for p in rows:
        if p["max_current"] or p["max_flux"] > 1.e-10 or p["max_voltage"] > 1.e-9:
            raise ValueError("different circuit output")


def run(root, output, report_only):
    details, summaries, hashes = [], [], {}
    for run_id, order in enumerate(("forward", "reverse"), 1):
        for mesh in (("coarse", "dense") if run_id == 1 else ("dense", "coarse")):
            group = mesh, 1, "nonlinear"
            for moving in (False, True):
                path = "eccentric" if moving else "concentric"
                folder = root / order / mesh / path
                results = {}
                for kind in (("expanded", "native") if run_id == 1 else ("native", "expanded")):
                    direct = kind == "native"
                    if moving:
                        results[kind] = motion(folder / kind, mesh, run_id, True, report_only,
                                               native_outputs=direct)
                    else:
                        case = ("tiles-outputs" if direct else "tiles-gram", "tiles-gram" if direct else
                                "tiles-amd", "native", "tiles", "warm", False)
                        if not report_only:
                            matched.run_series(folder, *group, case)
                        results[kind] = series(matched.directory(folder, *group), *group, case)
                check_pair(results["native"], results["expanded"], moving)
                digest = hashlib.sha256(results["native"][1].tobytes()).hexdigest()
                if hashes.setdefault((mesh, path), digest) != digest:
                    raise ValueError("field export changed between orders")
                for kind, (points, _) in results.items():
                    labels = dict(mesh=mesh, motion=path, order=order, outputs=kind)
                    details.extend(dict(labels, **p) for p in points)
                    valid = points[:-1] if moving else points
                    clocks = {k: sum(float(p[k]) for p in valid)
                              for k in ("setup_s", "solve_s", "post_s")}
                    summaries.append(dict(labels, nodes=points[0]["nodes"], steps=sum(
                        int(p["assemblies"])-1 for p in valid), total_s=valid[-1]["cumulative_s"],
                        process_s=points[0]["process_s"], peak_KiB=points[0]["peak_KiB"],
                        expansions=points[-1]["expansions"], field_sha256=digest, **clocks))
    write_tables(output, "native-outputs", details, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path("docs/benchmarks"))
    parser.add_argument("--report-only", action="store_true")
    run(**vars(parser.parse_args()))
