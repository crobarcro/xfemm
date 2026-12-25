"""Qualify the experimental GAMG guard on matched tiled machine sectors."""

import argparse
import json
import re
from pathlib import Path

import numpy as np

import gamg_study
import matched
import matched_report
import sector_outputs
from native_qualification import write_tables
from precision_baseline import TILES

BENCH = "cfemm/bin/instanced_gamg_study"
METHODS = ("base", "both", "guard")
# Nominal tooth-tip clearance in micrometres. The rotor stays fixed.
GAPS = (1350, 1450, 1475, 1485, 4500)
# Include the original 30-degree mesher setting in addition to the
# node-matched 29.966-degree sector. A small change can alter connectivity.
MESH = {density: TILES[density, 6] for density in ("coarse", "dense")}
MESH["authored"] = (30, None, None)


def groups():
    for density in ("coarse", "dense"):
        for steel in ("linear", "nonlinear"):
            for signed in (False, True):
                yield density, steel, 6, signed, 2000
    for div in (3, 2):
        for steel in ("linear", "nonlinear"):
            yield "coarse", steel, div, False, 2000
    for steel in ("linear", "nonlinear"):
        yield "authored", steel, 6, False, 2000
    for gap in GAPS:
        for steel in ("linear", "nonlinear"):
            yield "coarse", steel, 6, False, gap


def model(group):
    density, steel, div, signed, gap = group
    angle = MESH[density][0]
    raw = sector_outputs.machine(density, steel, signed, div, angle=angle)
    if gap == 2000:
        return raw
    machine = json.loads(raw)
    stator, = (tile["geometry"] for tile in machine["tiles"] if tile["name"] == "stator")
    coupling, = machine["couplings"]
    scale = (56500 + gap) / 58500
    for point in stator["nodes"] + stator["labels"]:
        point["x"] *= scale
        point["y"] *= scale
    coupling["outerRadius"] *= scale
    if coupling["outerRadius"] <= coupling["innerRadius"]:
        raise ValueError("no sliding gap")
    return json.dumps(machine).encode()


def identity(group):
    density, steel, div, signed, gap = group
    return dict(density=density, steel=steel, degrees=360//div,
                closure="alternating" if signed else "periodic", clearance_um=gap)


def folder(root, group):
    return root / "-".join(map(str, identity(group).values()))


def run_one(root, group, order, method, run, *, production=False):
    density, steel, div, _, _ = group
    data = folder(root, group) / order
    source = data / matched.i1.TILED.name
    raw = model(group)
    if run and not source.exists():
        data.mkdir(parents=True, exist_ok=True)
        source.write_bytes(raw)
    if source.read_bytes() != raw:
        raise ValueError(f"changed input at {data}")
    case = (method, "base", "native", "ordinary", "warm", True)
    opts = dict(benchmark=None if production else BENCH, tile_size=MESH[density][1],
                global_order=order == "global", gamg_guard=method == "guard" and not production)
    cmd, digest = matched.series_command(data, density, div, steel, case, **opts)
    extra = gamg_study.CASES["both"] if method == "both" else ""
    if production and method == "base":
        extra = "-xfemm_gamg_guard false"
    stem = data / method
    marker = stem.with_suffix(".ok")
    settings = stem.with_suffix(".options")
    if run and not marker.exists():
        gamg_study.diagnostic(stem, cmd, extra)
        settings.write_text(gamg_study.OPTIONS + " " + extra)
        marker.write_text(json.dumps([digest, cmd]))
    if settings.read_text() != gamg_study.OPTIONS + " " + extra:
        raise ValueError(f"unexpected PETSc settings at {stem}")
    # The calibration anchors are fixed. For a new geometry require the
    # actual control counts, coordinates and material counts on every path.
    first = next(gamg_study.parse(stem.with_suffix(".log"), "qualification"))
    counts = int(first["nodes"]), int(first["triangles"])
    if div == 6 and group[-1] == 2000 and MESH[density][2] and counts != MESH[density][2]:
        raise ValueError(f"changed sector mesh at {stem}")
    result = matched_report.series(data, density, div, steel, case, counts=counts, **opts)
    points, _ = result
    for i, p in enumerate(points):
        if (int(p["expansions"]) != i+1 or int(p["native_outputs"]) or int(p["iterations"]) <= 0
                or int(p["rows"]) != counts[0] or float(p["post_s"]) <= 0):
            raise ValueError(f"incorrect solution path {stem}")
    return result


def qualify(root, group, run, sequences=None, *, production=False):
    rows, totals, steps = [], [], []
    variants = {}
    if sequences is None:
        sequences = (("template", METHODS), ("global", reversed(METHODS)))
    for order, sequence in sequences:
        for method in sequence:
            variants[order, method] = run_one(root, group, order, method, run, production=production)
    for (order, method), trial in variants.items():
        points, fields = trial
        label = dict(**identity(group), ordering=order, method=method)
        for control, _ in sequences:
            matched_report.compare_mesh(trial, variants[control, "base"])
        baseline, reference = variants[order, "base"]
        if any(p["sha256"] != baseline[0]["sha256"] for p in points):
            raise ValueError("mismatched inputs")
        if method == "guard" and not production:
            # Newton's terminal residual check has no KSP solve.
            counts = [int(p["assemblies"]) - int(group[1] == "nonlinear") for p in points]
            path = folder(root, group) / order / "guard.log"
            records = gamg_study.check_guard(path, counts)
            steps.extend(dict(**label, **r) for r in records)
            seeded_from_control = True
            for i, p in enumerate(points):
                seq = [g for g in records if int(g["pose"]) == i]
                if not seq or sum(int(g["its"]) for g in seq) != int(p["iterations"]):
                    raise ValueError(f"incorrect solve count at {path}, point {i}")
                p.update(guarded=sum(int(g["active"]) for g in seq),
                         bound_s=sum(float(g["bound_s"]) for g in seq),
                         maximum=max(float(g["upper"]) for g in seq),
                         first_active=next((int(g["step"]) for g in seq if int(g["active"])), -1),
                         retained=sum(float(g["upper"]) <= 2.2 and int(g["active"]) for g in seq))
                # An inactive point can inherit a slightly different starting
                # field from an earlier guarded warm solve.
                same = np.array_equal(fields[2+i], reference[2+i])
                if not p["guarded"] and seeded_from_control and (
                        not same or p["iterations"] != baseline[i]["iterations"]):
                    raise ValueError(f"inactive guard changed the result at {path}, point {i}")
                seeded_from_control = same
        metadata = ("nodes", "triangles", "sha256", "process_s", "peak_KiB", "stored_bytes")
        summary = {**label, **{k: points[0][k] for k in metadata}}
        summary["total_s"] = points[-1]["cumulative_s"]
        for k in ("solve_s", "linear_s", "assembly_s", "post_s", "assemblies", "iterations", "seed",
                  "guarded", "retained", "bound_s"):
            if k in points[0]:
                summary[k] = sum(float(p[k]) for p in points)
        for k in ("max_A", "torque_error", "fx_error", "fy_error", "max_current", "max_flux",
                  "max_voltage", "maximum"):
            if k in points[0]:
                summary[k] = max(float(p[k]) for p in points)
        if method == "guard" and not production:
            summary.update(solves=len(records), starts=sum(p["first_active"] >= 0 for p in points),
                           late=sum(p["first_active"] > 0 for p in points))
        totals.append(summary)
        # Omit counters specific to the other solvers in the shared exporter.
        columns = ("point angle_deg A B C seed nodes triangles air steel_elements coils magnets "
                   "template gamg_reuse h1 batches stored_bytes expanded_bytes expansions "
                   "mesh_s setup_s order_s assembly_s linear_s solve_s post_s point_s cumulative_s "
                   "iterations assemblies residual guarded retained first_active maximum bound_s "
                   "torque fx fy current0 current1 current2 flux0 flux1 flux2 voltage0 voltage1 voltage2 "
                   "max_xy_m max_A torque_error fx_error fy_error max_current max_flux max_voltage").split()
        rows.extend({**label, **{k: p[k] for k in columns if k in p}} for p in points)
    return rows, totals, steps


def ring_reference(root, group, run):
    """Solve all copies together without imposing sector constraints."""
    density, steel, _, signed, gap = group
    ring = (density, steel, 1, signed, gap)
    raw = model(ring)
    case = sector_outputs.ring_case(steel)
    directory = folder(root, ring)
    opts = dict(size_divisor=6, tile_size=MESH[density][1])
    if run:
        matched.run_series(directory, density, 1, steel, case, tiled_input=raw, **opts)
    data = matched.directory(directory, density, 1, steel, tiled_input=raw, read_only=True)
    first = next(gamg_study.parse(data / (case[0]+".log"), "qualification"))
    counts = int(first["nodes"]), int(first["triangles"])
    # Pinned Tangle preserves identical seam coordinates. First-point
    # factors and Schur blocks can share independently, as in precision_baseline.
    return matched_report.series(data, density, 1, steel, case, counts=counts,
                                 matching_seams=True, **opts)


def validate_rings(root, run):
    rows, totals = [], []
    for group in groups():
        full = ring_reference(root, group, run)
        for order in ("template", "global"):
            sector = run_one(root, group, order, "guard", False)
            sector_outputs.check_ring(sector, full, group[3], strict=True, extended=False,
                                      copies=group[2])
            label = dict(**identity(group), ordering=order, ring_nodes=full[0][0]["nodes"],
                         ring_sha256=full[0][0]["sha256"])
            metrics = ("ring_dx_m", "ring_A_error", "ring_torque_error", "ring_fx_error",
                       "ring_fy_error", "ring_current_error", "ring_flux_error", "ring_voltage_error")
            for p in sector[0]:
                rows.append(dict(**label, point=p["point"], **{k: p[k] for k in metrics}))
            totals.append({**label, **{k: max(p[k] for p in sector[0]) for k in metrics}})
    write_tables(root, "gamg-sector-ring", rows, totals)


def check_targets(view, records):
    """Check PETSc's finest smoothing range, including reset after activation."""
    segments = view.split("guard pose=")
    if len(segments) != len(records) + 1:
        raise ValueError("incomplete KSP views")
    last_explicit = None
    for text, record in zip(segments, records):
        # PETSc prints coarse-to-fine. The last range is the finest.
        ranges = re.findall(r"eigenvalue targets used: min ([\d.e+-]+), max ([\d.e+-]+)", text)
        if not ranges:
            raise ValueError("no Chebyshev range in PETSc view")
        low, high = map(float, ranges[-1])
        if not 0 < low < high:
            raise ValueError("invalid range")
        if int(record["active"]):
            expected = float(record["upper"])
            if not np.allclose([low, high], [expected/11., expected], rtol=1e-5, atol=0):
                raise ValueError("guard was not applied")
            last_explicit = high
        else:
            if not np.isclose(high/low, 11., rtol=2e-5):
                raise ValueError("unexpected automatic range")
            if high == last_explicit:
                raise ValueError("could not distinguish reset from stale interval")
            last_explicit = None
        record.update(target_min=low, target_max=high)


def audit(root, run):
    """Repeat selected runs with PETSc views outside the comparison clocks."""
    rows, totals = [], []
    for steel, gap in (("linear", 1475), ("nonlinear", 2000)):
        group = "coarse", steel, 6, False, gap
        for order in ("template", "global"):
            data = folder(root, group) / order
            points, fields = run_one(root, group, order, "guard", False)
            _, cmd = json.loads((data / "guard.ok").read_text())
            stem = data / "audit"
            if run:
                cmd[cmd.index(str(data / "guard.bin"))] = str(stem.with_suffix(".bin"))
                gamg_study.diagnostic(stem, cmd, "-ksp_view")
            log = stem.with_suffix(".log")
            seq = gamg_study.check_guard(log, [int(p["assemblies"])-int(steel == "nonlinear")
                                               for p in points])
            check_targets(log.read_text(), seq)
            if not np.array_equal(np.fromfile(stem.with_suffix(".bin")), fields.ravel()):
                raise ValueError("diagnostic output changed the field")
            label = dict(**identity(group), ordering=order)
            rows.extend(dict(**label, **g) for g in seq)
            totals.append(dict(**label, solves=len(seq), guarded=sum(int(g["active"]) for g in seq)))
    write_tables(root, "gamg-sector-audit", rows, totals)


def study(root, run):
    rows, totals, steps = [], [], []
    for group in groups():
        measured, summary, checks = qualify(root, group, run)
        rows.extend(measured)
        totals.extend(summary)
        steps.extend(checks)
    write_tables(root, "gamg-sectors", rows, totals)
    counters = ("density", "steel", "degrees", "closure", "clearance_um", "ordering",
                "solves", "guarded", "starts", "late", "retained", "maximum", "bound_s")
    transitions = [{k: r[k] for k in counters} for r in totals if r["method"] == "guard"]
    write_tables(root, "gamg-sector-steps", steps, transitions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "check", "rings", "check-rings", "audit", "check-audit"))
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    if args.action.endswith("audit"):
        audit(args.root, args.action == "audit")
    elif args.action.endswith("rings"):
        validate_rings(args.root, args.action == "rings")
    else:
        study(args.root, args.action == "run")
