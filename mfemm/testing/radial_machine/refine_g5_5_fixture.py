"""Generate the independently meshed G5.5 input; only change mesh controls."""

import math
from pathlib import Path


def refine(lines):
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
            arc[3] = arc[-1] = "0.125"
        elif 0.049 < radius < 0.061:
            arc[3] = arc[-1] = str(min(float(arc[3]), 0.125))
        else:
            continue
        lines[i] = "\t".join(arc)
    for i in records("NumBlockLabels"):
        label = lines[i].split()
        if 0.048 < math.hypot(*map(float, label[:2])) < 0.060:
            diameter = float(label[3])
            label[3] = str(min(diameter, 0.00075) if diameter > 0 else 0.00075)
            lines[i] = "\t".join(label)
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    data = Path(__file__).resolve().parent / "data"
    source = data / "radial_machine_sliding.fem"
    target = data / "radial_machine_sliding_g5_5.fem"
    target.write_text(refine(source.read_text().splitlines()), encoding="utf-8")
