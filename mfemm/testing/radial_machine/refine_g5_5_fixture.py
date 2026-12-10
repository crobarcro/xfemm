"""Generate the independently meshed G5.5 input; only change mesh controls."""

import argparse
import math
from pathlib import Path


def section(lines, name):
    index = next(i for i, line in enumerate(lines) if line.startswith(f"[{name}]"))
    return index, int(lines[index].split("=", 1)[1])


def air_material_indices(lines):
    return {i for i, line in enumerate(
        (line for line in lines if line.lstrip().startswith("<BlockName>")), 1)
        if line.split("=", 1)[1].strip() == '"Air"'}


def refine(lines, arc_degrees=0.125, diameter_m=0.00075):
    def records(name):
        index, count = section(lines, name)
        return range(index + 1, index + 1 + count)

    gap_index = next(
        i for i, line in enumerate(t for t in lines if t.lstrip().startswith("<BdryName>"))
        if "Radial Sliding Air Gap" in line
    ) + 1  # FEM boundary markers are one-based.
    nodes = [tuple(map(float, lines[i].split()[:2])) for i in records("NumPoints")]
    for i in records("NumArcSegments"):
        arc = lines[i].split()
        radius = math.hypot(*nodes[int(arc[0])])
        if int(arc[4]) == gap_index:
            arc[3] = arc[-1] = str(arc_degrees)
        elif 0.049 < radius < 0.061:
            arc[3] = arc[-1] = str(min(float(arc[3]), arc_degrees))
        else:
            continue
        lines[i] = "\t".join(arc)
    for i in records("NumBlockLabels"):
        label = lines[i].split()
        if 0.048 < math.hypot(*map(float, label[:2])) < 0.060:
            diameter = float(label[3])
            label[3] = str(min(diameter, diameter_m) if diameter > 0 else diameter_m)
            lines[i] = "\t".join(label)
    return "\n".join(lines) + "\n"


def refine_local_air(lines, diameter_m, rmin, rmax):
    """Tighten local air region sizes without changing the AGE mesh cap."""
    i, count = section(lines, "NumBlockLabels")
    markers = air_material_indices(lines)
    for k in range(i + 1, i + count + 1):
        label = lines[k].split()
        if int(label[2]) not in markers or not rmin < math.hypot(*map(float, label[:2])) < rmax:
            continue
        prior = float(label[3])
        label[3] = str(min(prior, diameter_m) if prior > 0 else diameter_m)
        lines[k] = "\t".join(label)
    return "\n".join(lines) + "\n"


def guide_full_rotor_air(lines, arc_degrees, phase_deg, outer_air_diameter_m=None):
    """Divide the current-free rotor air collar into three annular mesh regions.

    The unmarked edges and copied Air labels do not specify a boundary
    condition or tie any unknowns. Only the conventional mesh is changed.
    """
    def rows(name):
        i, count = section(lines, name)
        return [row.split() for row in lines[i + 1:i + 1 + count]]

    def append(name, items):
        i, count = section(lines, name)
        lines[i] = f"[{name}] = {count + len(items)}"
        lines[i + 1 + count:i + 1 + count] = items

    nodes = rows("NumPoints")
    radii = [math.hypot(*map(float, node[:2])) for node in nodes]
    boundary_names = [line for line in lines if line.lstrip().startswith("<BdryName>")]
    age_marker = next(i for i, line in enumerate(boundary_names, 1)
                      if "Radial Sliding Air Gap" in line)
    inner, outer = sorted({round(radii[int(arc[0])], 12) for arc in rows("NumArcSegments")
                           if int(arc[4]) == age_marker})
    age_extent = sum(float(arc[2]) for arc in rows("NumArcSegments")
                     if int(arc[4]) == age_marker)
    lower = 0.0565
    if (not math.isclose(age_extent, 720., abs_tol=1e-8)
            or not math.isclose(inner, 0.057166666667, abs_tol=1e-11)
            or not math.isclose(outer, 0.057833333333, abs_tol=1e-11)
            or not any(math.isclose(r, lower, abs_tol=1e-12) for r in radii)):
        raise ValueError("rotor air guides require the pinned 360-degree RNFoundry fixture")
    air_markers = air_material_indices(lines)
    step = (inner - lower) / 3
    # The graded outer band begins just inside the original 57 mm Air
    # label. It contains the default stress mask's mid-level when the
    # outer air is substantially finer than the inner part of the collar.
    outer_guide = 0.05699 if outer_air_diameter_m is not None else lower + 2 * step
    label_start, _ = section(lines, "NumBlockLabels")
    candidates = [(i, label) for i, label in enumerate(rows("NumBlockLabels"), label_start + 1)
                  if outer_guide < math.hypot(*map(float, label[:2])) < inner
                  and int(label[2]) in air_markers and int(label[4]) == 0]
    if len(candidates) != 1:
        raise ValueError("expected one unexcited Air label in the outer rotor collar")
    air_line, air = candidates[0]
    guide_nodes, guide_arcs, guide_labels = [], [], []
    for j in (1, 2):
        r = lower + step if j == 1 else outer_guide
        base = len(nodes) + len(guide_nodes)
        for i in range(10):
            theta = math.radians(phase_deg + 36 * i)
            guide_nodes.append(f"{r * math.cos(theta):.17g}\t{r * math.sin(theta):.17g}\t0\t0")
            guide_arcs.append(
                f"{base + i}\t{base + (i + 1) % 10}\t36\t{arc_degrees}\t0\t0\t0\t{arc_degrees}")
        r = lower + step * (j - 0.5)
        theta = math.radians(phase_deg + 3.1)
        guide_labels.append("\t".join(
            [f"{r * math.cos(theta):.17g}", f"{r * math.sin(theta):.17g}", *air[2:]]))
    if outer_air_diameter_m is not None:
        prior = float(air[3])
        air[3] = str(min(prior, outer_air_diameter_m) if prior > 0 else outer_air_diameter_m)
        lines[air_line] = "\t".join(air)
    append("NumPoints", guide_nodes)
    append("NumArcSegments", guide_arcs)
    append("NumBlockLabels", guide_labels)
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    data = Path(__file__).resolve().parent / "data"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path,
                        default=data / "radial_machine_sliding.fem")
    parser.add_argument("target", nargs="?", type=Path,
                        default=data / "radial_machine_sliding_g5_5.fem")
    parser.add_argument("--arc-degrees", type=float, default=0.125)
    parser.add_argument("--diameter-m", type=float, default=0.00075)
    parser.add_argument("--rotor-air-guide-phase", type=float, default=None,
                        help="add unmarked mesh guides to the conventional full rotor air collar")
    parser.add_argument("--outer-rotor-air-diameter-m", type=float, default=None,
                        help="refine only the outer band of the guided rotor air collar")
    parser.add_argument("--rotor-air-diameter-m", type=float, default=None,
                        help="further refine only current-free rotor-side air")
    parser.add_argument("--stator-air-diameter-m", type=float, default=None,
                        help="further refine only current-free stator-side air")
    parser.add_argument("--minimum-angle-deg", type=float, default=None,
                        help="set the conventional minimum triangle angle")
    args = parser.parse_args()
    if not all(math.isfinite(x) and x > 0 for x in (args.arc_degrees, args.diameter_m)):
        parser.error("refinement caps must be finite and positive")
    if args.source.resolve() == args.target.resolve():
        parser.error("source and target must be different files")
    lines = args.source.read_text().splitlines()
    if args.minimum_angle_deg is not None:
        if not math.isfinite(args.minimum_angle_deg) or not 0 < args.minimum_angle_deg <= 33.:
            parser.error("minimum triangle angle must be finite and in (0, 33] degrees")
        index = next(i for i, line in enumerate(lines) if line.startswith("[MinAngle]"))
        lines[index] = f"[MinAngle]    =  {args.minimum_angle_deg:g}"
    output = refine(lines, args.arc_degrees, args.diameter_m)
    if args.rotor_air_diameter_m is not None:
        if not math.isfinite(args.rotor_air_diameter_m) or args.rotor_air_diameter_m <= 0:
            parser.error("rotor air diameter must be finite and positive")
        output = refine_local_air(output.splitlines(), args.rotor_air_diameter_m, 0.048, 0.05717)
    if args.stator_air_diameter_m is not None:
        if not math.isfinite(args.stator_air_diameter_m) or args.stator_air_diameter_m <= 0:
            parser.error("stator air diameter must be finite and positive")
        output = refine_local_air(output.splitlines(), args.stator_air_diameter_m, 0.0578, 0.060)
    if args.outer_rotor_air_diameter_m is not None:
        if (args.rotor_air_guide_phase is None or not math.isfinite(args.outer_rotor_air_diameter_m)
                or args.outer_rotor_air_diameter_m <= 0):
            parser.error("outer rotor air refinement requires guides and a positive finite diameter")
    if args.rotor_air_guide_phase is not None:
        if not math.isfinite(args.rotor_air_guide_phase):
            parser.error("rotor air guide phase must be finite")
        output = guide_full_rotor_air(output.splitlines(), args.arc_degrees, args.rotor_air_guide_phase,
                                      args.outer_rotor_air_diameter_m)
    args.target.write_text(output, encoding="utf-8")
