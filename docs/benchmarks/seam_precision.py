"""Compare unmodified Tangle templates and a round-trip precision build."""
import argparse
import csv
from pathlib import Path

import matched
from matched_report import series
from sector_outputs import cases, check_pair, check_ring, groups, machine, ring_case

HERE = Path(__file__).parent
COUNTS = {("coarse", 6): (18898, 37012), ("coarse", 1): (112512, 222072),
          ("dense", 6): (40694, 80496), ("dense", 1): (243108, 482976)}


def study(root, benchmark, output, report_only):
    # The previous paired study already ran both the original mesh and
    # the connectivity-preserving seam projection with these same drives.
    with (HERE / "sector-outputs.csv").open() as f:
        baseline = {(p["density"], p["steel"], p["closure"], p["point"], p["aligned"]): p
                    for p in csv.DictReader(f) if p["variant"] == "tiles-seed-outputs"}
    rows = []
    for path, density, steel, signed in groups(root):
        def load(div, case):
            source = machine(density, steel, signed, div)
            opts = dict(benchmark=benchmark, size_divisor=6)
            if not report_only:
                matched.run_series(path, density, div, steel, case, tiled_input=source, **opts)
            data = path / f"{density}-{360//div}-{steel}"
            if (data / matched.i1.TILED.name).read_bytes() != source:
                raise ValueError("unexpected input")
            result = series(data, density, div, steel, case, counts=COUNTS[density, div],
                            matching_seams=True, **opts)
            direct = case[0].endswith("-outputs")
            for i, p in enumerate(result[0]):
                if (int(p["native_outputs"]) != direct or int(p["expansions"]) != (0 if direct else i+1)
                        or (direct and (int(p["gap_copies"]) != div or int(p["gap_anti"]) != signed))
                        or (case[0] == "tiles-gram" and (int(p["gram_patterns"]) != 42 or int(p["iterations"])))):
                    raise ValueError("unexpected post-processing or solver path")
                p["aligned"] = False  # No post-mesh projection, even for the strict ring checks.
            return result

        pair = next(pair for pair in cases(steel) if pair[0][0] == "tiles-seed")
        sector, ring = load(6, pair[1]), load(1, ring_case(steel))
        check_pair(sector, load(6, pair[0]))
        check_ring(sector, ring, signed, strict=True, extended=False)
        for p, full in zip(sector[0], ring[0]):
            row = {k: p[k] for k in ("density", "steel", "point", "angle_deg", "A", "B", "C", "seed",
                                      "sha256", "nodes", "triangles", "residual", "torque",
                                      "flux0", "flux1", "flux2", "torque_error", "max_current",
                                      "max_flux", "max_voltage", "ring_dx_m", "ring_A_error",
                                      "ring_torque_error", "ring_fx_error", "ring_fy_error",
                                      "ring_flux_error", "ring_voltage_error")}
            row.update(closure=path.name, ring_sha256=full["sha256"], ring_nodes=full["nodes"],
                       ring_triangles=full["triangles"], ring_residual=full["residual"],
                       ring_torque=full["torque"])
            for flag, name in (("0", "stock"), ("1", "projected")):
                q = baseline[density, steel, path.name, p["point"], flag]
                if any(p[k] != q[k] for k in ("sha256", "angle_deg", "A", "B", "C", "seed")):
                    raise ValueError("different sector drive or input")
                row[name+"_torque"] = q["torque"]
                row[name+"_ring_error"] = q["ring_torque_error"]
                row[name+"_flux_change"] = max(abs(float(p[f"flux{i}"])-float(q[f"flux{i}"]))
                                               for i in range(3))
            rows.append(row)
    matched.write(output / "seam-precision.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("benchmark", help="round-trip build of instanced_solver_benchmark")
    parser.add_argument("--report-only", action="store_true")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    study(args.root, args.benchmark, args.output, args.report_only)
