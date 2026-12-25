"""Compare native sector scalars with expanded sectors and independently solved rings."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

import matched
from matched_report import series
from native_qualification import compare, compare_outputs, write_tables


def machine(density, steel, signed, div, *, angle=None):
    if angle is None:
        angle = 15 if density == "coarse" else 30
    raw = matched.tiled(angle, linear=steel == "linear")
    if not signed:
        return raw
    model = json.loads(raw)
    if div == 6:
        for b in model["boundaries"]:
            if b["format"] == 4:
                b.update(type="antiperiodic", format=5)
            elif b["format"] == 6:
                b.update(type="age-antiperiodic", format=7)
    else:
        # Alternate BOTH sources. theta is the global magnet centroid angle.
        for label in model["tiles"][0]["geometry"]["labels"]:
            if label["material"] == "NdFeB 40 MGOe":
                label["magDirFctn"] += "+180*floor((theta+360)/60)"
        for override in model["overrides"]:
            if override["tile"] == "stator":
                override["turnScale"] = [s * (-1)**(i//6) for i, s in enumerate(override["turnScale"])]
    return json.dumps(model).encode()


def cases(steel):
    for case in matched.series_cases(steel, 6):
        if case[0] in ("seed", "gamg-seed", "tiles-seed", "implicit-seed"):
            yield case, (case[0] + "-outputs", case[0], *case[2:])


def ring_case(steel):
    label = "tiles-gram" if steel == "nonlinear" else "tiles-seed"
    return label, "", "native", "tiles", "warm", False


def groups(root):
    for density in ("coarse", "dense"):
        for steel in ("linear", "nonlinear"):
            for signed in (False, True):
                yield root / ("alternating" if signed else "periodic"), density, steel, signed


def workload(path, density, steel, signed, div, case, aligned, report_only):
    if aligned:
        path = path / "aligned"
    opts = dict(size_divisor=6, sector_reference=aligned)
    source = machine(density, steel, signed, div)
    if not report_only:
        matched.run_series(path, density, div, steel, case, tiled_input=source, **opts)
    data = path / f"{density}-{360//div}-{steel}"
    if (data / matched.i1.TILED.name).read_bytes() != source:
        raise ValueError("unexpected input")
    # Coarse rings use the sector template sizing here, not the separately
    # calibrated drawing-count anchor in the historical study.
    counts = (113454, 223920) if div == 1 and density == "coarse" else None
    result = series(data, density, div, steel, case, counts=counts, **opts)
    native = case[0].endswith("-outputs")
    for i, p in enumerate(result[0]):
        if aligned and ((float(p["peak_T"]) > 0) != (steel == "nonlinear") or
                        (native and i == 0 and np.hypot(float(p["winding_fx"]), float(p["winding_fy"])) < 1.e-6)):
            raise ValueError("missing winding force or peak field")
        if (int(p["expansions"]) != (0 if native else i+1) or int(p["native_outputs"]) != native
                or float(p["post_s"]) <= 0 or (native and (int(p["gap_copies"]) != div or
                                                          int(p["gap_anti"]) != signed))
                or (case[0] == "tiles-gram" and (int(p["gram_patterns"]) != 42 or int(p["iterations"])))):
            raise ValueError(f"unexpected path at {data} point {i}")
        p.update(closure=path.parent.name if aligned else path.name, aligned=int(aligned))
    return result


def check_pair(native, expanded):
    points, fields = native
    reference, control = expanded
    if not np.array_equal(fields.view(np.uint64), control.view(np.uint64)):
        raise ValueError("different recovered fields or coordinates")
    compare(native, expanded)
    for p, q in zip(points, reference):
        if any(p[k] != q[k] for k in ("sha256", "nodes", "rows", "assemblies", "seed", "iterations",
                                      "residual", "stored_bytes", "air", "steel_elements", "coils", "magnets")):
            raise ValueError("different workloads")
        if (p["torque_error"] or p["fx_error"] or p["fy_error"] or float(p["fx"]) or float(p["fy"])
                or p["max_current"] or p["max_flux"] > 1.e-10 or p["max_voltage"] > 1.e-9):
            raise ValueError("different sector outputs")
        if p["aligned"]:
            for key in ("winding_fx", "winding_fy", "peak_T"):
                p[key+"_error"] = abs(float(p[key])-float(q[key]))
                if p[key+"_error"] > 1.e-10:
                    raise ValueError(f"different sector {key}")


def map_ring(sector, ring, signed, strict, *, copies=6):
    tree = cKDTree(ring[:2].T)
    multiplicity = np.zeros(ring.shape[1], dtype=int)
    delta = np.zeros(len(sector)-2)
    worst = 0.
    for copy in range(copies):
        angle = copy * 2 * np.pi / copies
        c, s = np.cos(angle), np.sin(angle)
        dist, idx = tree.query(([[c, -s], [s, c]] @ sector[:2]).T)
        worst = max(worst, dist.max())
        if np.unique(idx).size != idx.size:
            raise ValueError("non-injective sector map")
        multiplicity[idx] += 1
        sign = -1 if signed and copy % 2 else 1
        delta = np.maximum(delta, np.max(np.abs(ring[2:, idx] - sign*sector[2:]), axis=1))
    if (worst > (1.e-12 if strict else 1.e-6) or multiplicity.min() != 1 or multiplicity.max() != 2):
        raise ValueError(f"incomplete ring or cut mismatch {worst}")
    return worst, delta


def check_ring(sector, ring, signed, strict, *, extended=True, copies=6):
    rows, fields = sector
    full, control = ring
    worst, delta = map_ring(fields, control, signed, strict, copies=copies)
    for i, (p, q) in enumerate(zip(rows, full)):
        if any(int(q[k]) != copies*int(p[k]) for k in ("triangles", "air", "steel_elements", "coils", "magnets")):
            raise ValueError("material or triangle mismatch")
        p.update(ring_dx_m=worst, ring_A_error=delta[i])
        for key in ("torque", "fx", "fy"):
            p["ring_"+key+"_error"] = abs(float(p[key])-float(q[key]))
        for key, factor in (("current", 1), ("flux", copies), ("voltage", copies)):
            p["ring_"+key+"_error"] = max(abs(factor*float(p[key+str(j)])-float(q[key+str(j)]))
                                          for j in range(3))
    if strict:
        # Apply the unchanged same-mesh gates to every sector copy. Circuit
        # scalars are additive for these series-connected copies only.
        scaled = [dict(p) for p in rows]
        for i, p in enumerate(scaled):
            if delta[i] > 1.e-7 + 1.e-7*np.max(np.abs(control[2+i])):
                raise ValueError("ring field mismatch")
            for j in range(3):
                for key in ("flux", "voltage"):
                    p[key+str(j)] = copies*float(p[key+str(j)])
        compare_outputs(scaled, full)
        if not extended:
            return
        for p, q in zip(rows, full):
            # Each winding resultant rotates by one pitch. For the signed
            # copies both J and B flip, so their cross product does not.
            p["ring_winding_N"] = np.hypot(float(q["winding_fx"]), float(q["winding_fy"]))
            p["ring_peak_error"] = abs(float(p["peak_T"])-float(q["peak_T"]))
            if p["ring_winding_N"] > 1.e-6 or p["ring_peak_error"] > 1.e-6:
                raise ValueError("ring winding cancellation or steel peak mismatch")


def summary(points):
    row = {k: points[0][k] for k in ("density", "steel", "closure", "aligned", "degrees", "variant",
                                     "nodes", "triangles", "sha256", "peak_KiB")}
    for key in ("solve_s", "post_s"):
        row[key] = sum(float(p[key]) for p in points)
    row["total_s"] = points[-1]["cumulative_s"]
    for key in points[0]:
        if key.startswith(("ring_", "max_")) or key.endswith("_error"):
            row[key] = max(p[key] for p in points)
    return row


def study(root, output, report_only):
    rows, summaries = [], []
    for aligned in (False, True):
        for path, density, steel, signed in groups(root):
            def load(div, case):
                return workload(path, density, steel, signed, div, case, aligned, report_only)

            ring = load(1, ring_case(steel))
            results = [ring]
            for pair in cases(steel):
                if aligned and pair[0][0] != "tiles-seed":
                    continue
                order = (1, 0) if signed else (0, 1)
                by_path = {i: load(6, pair[i]) for i in order}
                expanded, native = by_path[0], by_path[1]
                check_pair(native, expanded)
                check_ring(native, ring, signed, aligned)
                results.extend([expanded, native])
            for points, _ in results:
                rows.extend(points)
                summaries.append(summary(points))
    write_tables(output, "sector-outputs", rows, summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    study(args.root, args.output, args.report_only)
