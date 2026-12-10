"""Generate the independently meshed G5.5 input; only change mesh controls."""

import argparse
import math
from pathlib import Path


def refine(lines, arc_degrees=0.125, diameter_m=0.00075):
    def records(section):
        index = next(i for i, line in enumerate(lines) if line.startswith(f"[{section}]"))
        count = int(lines[index].split("=", 1)[1])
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


if __name__ == "__main__":
    data = Path(__file__).resolve().parent / "data"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path,
                        default=data / "radial_machine_sliding.fem")
    parser.add_argument("target", nargs="?", type=Path,
                        default=data / "radial_machine_sliding_g5_5.fem")
    parser.add_argument("--arc-degrees", type=float, default=0.125)
    parser.add_argument("--diameter-m", type=float, default=0.00075)
    args = parser.parse_args()
    if not all(math.isfinite(x) and x > 0 for x in (args.arc_degrees, args.diameter_m)):
        parser.error("refinement caps must be finite and positive")
    if args.source.resolve() == args.target.resolve():
        parser.error("source and target must be different files")
    args.target.write_text(refine(args.source.read_text().splitlines(),
                                  args.arc_degrees, args.diameter_m), encoding="utf-8")
