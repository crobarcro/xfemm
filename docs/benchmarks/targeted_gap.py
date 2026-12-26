"""Local gap resolution study for the 12-pole linear full ring.

Reuse the annular benchmark's session, resource limits and result parser.
Change only template sizing, auxiliary air circles and the displacement taper.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from typing import NamedTuple

from annular_sweep import DRAWING, FIXTURE, ROOT, execute, independent_drawing, read


class Mesh(NamedTuple):
    layers: int
    pitch: float = .5         # degrees on the two traces
    face: float = 0.          # degrees on pole and tooth surfaces
    air: float = 0.           # mm area-equivalent diameter in both collars
    edge: float = 0.          # mm in adjacent magnets and air
    collar: float = 0.        # mm from each face, 0 keeps the original radii
    tip: float = 0.           # mm along magnet flanks and slot openings
    minimum: float = 15.      # degrees for sessions meshed directly from JSON
    mouth: float = 0.         # mm cap on the air inside slot entrances


CONTROLS = {
    "coarse-redraw": ("redraw-gap", Mesh(3)),
    "refined-redraw": ("redraw-gap", Mesh(5)),
    "A": ("gap-warm", Mesh(3)),
    "B": ("gap-warm", Mesh(3, .25)),
    "C": ("gap-warm", Mesh(6)),
    "D": ("gap-warm", Mesh(6, .25)),
    "G": ("fine-gap-warm", Mesh(5, .125)),
}

# Pilot points use the existing forced global area. They isolate the
# trace and surface arcs, layer count and strip layout from area sizing.
PILOTS = {
    "W10": Mesh(10, .125, .125, collar=.125),
    "W12": Mesh(12, .125, .125, collar=.1),
    "W08": Mesh(8, .1, .1, collar=.1),
    "W09": Mesh(9, .1, .1, collar=.15),
    "W06": Mesh(6, .08, .08, collar=.08),
    "W07": Mesh(7, .1, .125, collar=.25),
    "W13": Mesh(13, .125, .125, collar=.05),
    "W04": Mesh(4, .08, .08, collar=.32),
    "tip1": Mesh(5, .125, .125, tip=.1),
    "tip2": Mesh(5, .1, .1, tip=.05),
    "tip3": Mesh(5, .125, .125, tip=.025),
    "tip4": Mesh(4, .125, .08, tip=.05),
    "pitch": Mesh(3, .125),
    "faces": Mesh(3, .125, .125),
    "wide": Mesh(3, .125, .125, collar=.125),
    "six12": Mesh(6, .125, .125),
    "eight": Mesh(8, .125, .125),
    "ten12": Mesh(10, .125, .125),
    "six10": Mesh(6, .1, .1),
    "eight10": Mesh(8, .1, .125),
    "five08": Mesh(5, .08, .08),
    "four08": Mesh(4, .08, .08),
    "area12": Mesh(6, .125, .125, .125),
    "p16": Mesh(3, .0625, .0625),
    "p16l1": Mesh(1, .0625, .0625),
    "p20l1": Mesh(1, .05, .05),
    "p16slim": Mesh(2, .0625, .0625, collar=.25),
    "angular": Mesh(3, .0625, .125),
    "fineface": Mesh(2, .125, .0625),
}

# Honour local caps while keeping the same ceiling in the bulk.
LOCAL = {
    "E-guard": Mesh(6, .25, .25, .125),
    "E-base": Mesh(6, .25, .25),
    "E-air": Mesh(5, .125, .125, .15),
    "E-mouth": Mesh(5, .125, .125, .15, mouth=.125),
    "E": Mesh(3, .5, 0., .125),
    "EF": Mesh(4, .125, .125, .125),
    "EF14": Mesh(4, .125, .125, .14),
    "F": Mesh(4, .125, .125, .14, .4),
    "cap1": Mesh(4, .125, .125, .1),
    "cap16": Mesh(4, .1, .1, .16),
    "only": Mesh(5, .125, .125),
    "capN": Mesh(4, .125, .125, .08, collar=.2),
}


INPUTS = {
    "json15": Mesh(5, .125, .125),
    "json25": Mesh(5, .125, .125, minimum=25.),
    "json30": Mesh(5, .125, .125, minimum=30.),
    "json-air": Mesh(5, .125, .125, .125, minimum=30.),
}


def radius(point):
    return math.hypot(point["x"], point["y"])


def scale(point, r):
    factor = r / radius(point)
    point["x"] *= factor
    point["y"] *= factor


def model_for(mesh):
    model = json.loads(FIXTURE.read_text())
    model["problem"]["minAngle"] = mesh.minimum
    gap = model["couplings"][0]
    for tile in model["tiles"]:
        geometry = tile["geometry"]
        inner = tile["name"] == gap["inner"]
        key = "innerRadius" if inner else "outerRadius"
        face = .0565 if inner else .0585
        if mesh.collar:
            trace = face + (.001 if inner else -.001)*mesh.collar
            for node in geometry["nodes"]:
                if abs(radius(node)-gap[key]) < 1.e-10:
                    scale(node, trace)
            gap[key] = trace
        for label in geometry["labels"]:
            r = radius(label)
            diameter = 0.
            if .0565 < r < .0585:
                if label.get("material") != "Air":
                    raise ValueError("expected an air collar")
                if mesh.collar:
                    scale(label, (face+gap[key])/2)
                diameter = mesh.air
            elif mesh.mouth and not inner and .0585 < r < .060 and label.get("material") == "Air":
                diameter = mesh.mouth
            elif mesh.edge and .048 < r < .060:
                diameter = mesh.edge
            if diameter:
                area = math.pi*(.0005*diameter)**2
                old = label["maxArea"]
                label["maxArea"] = min(area, old) if old > 0 else area
        if mesh.tip:
            for segment in geometry["segments"]:
                ends = [radius(geometry["nodes"][segment[k]]) for k in ("n0", "n1")]
                if any(abs(r-face) < 1.e-10 for r in ends) and not segment.get("boundary"):
                    length = .001*mesh.tip
                    old = segment["maxSideLength"]
                    segment["maxSideLength"] = min(old, length) if old > 0 else length
        for arc in geometry["arcs"]:
            r = radius(geometry["nodes"][arc["n0"]])
            if arc.get("boundary") == gap["boundary"]:
                arc["maxSegDegrees"] = mesh.pitch
            elif mesh.face and (abs(r-face)<1.e-10 or (mesh.edge and .049<r<.061)):
                arc["maxSegDegrees"] = min(arc["maxSegDegrees"], mesh.face)
    return model


# Vary the fraction of the collar which is compressed, then test the
# trade-off with coarser distant regions at fixed total node budget.
CORE = {
    "core04": Mesh(8, .1, .1, collar=.04),
    "core08": Mesh(8, .1, .1, collar=.1),
    "core12": Mesh(6, .125, .125),
    "core05": Mesh(6, .08, .08, collar=.05),
}
BUDGET = {
    "base22": Mesh(3),
    "budget08": Mesh(5, .08, .08),
    "budget05": Mesh(7, .05, .05),
    "budget06": Mesh(6, .0625, .0625, minimum=25.),
    "budget04": Mesh(4, .04, .04),
    "budget25": Mesh(6, .08, .08, minimum=25.),
    "budget30": Mesh(5, .1, .1, minimum=30.),
}

MANUAL = {
    "manual-base": Mesh(3),
    "manual08": Mesh(5, .08, .08),
    "manual-F": Mesh(5, .125, .125, .125, .4, minimum=25., mouth=.125),
    "manual08-F": Mesh(7, .08, .08, .125, .4, minimum=20., mouth=.125),
    "manual06-F": Mesh(7, .0625, .0625, .1, .4, mouth=.1),
    "manual05-F": Mesh(7, .05, .05, .1, .4, mouth=.1),
}

# Matched bulk controls for the first passing screen. Change only
# the listed parameters in the one-at-a-time sensitivity tests.
candidate = MANUAL["manual08-F"]
MANUAL.update({
    "matched-base": Mesh(3, minimum=20.),
    "matched-arcs": Mesh(7, .08, .08, minimum=20.),
    "matched-air": Mesh(7, .08, .08, .125, minimum=20.),
    "no-collar-cap": candidate._replace(air=0.),
    "no-cap-fine": candidate._replace(air=0., pitch=.0625, face=.0625),
    "no-cap-six": candidate._replace(air=0., pitch=.0625, face=.0625, layers=6),
    "no-cap-mouth": candidate._replace(air=0., edge=0., pitch=.0625, face=.0625),
    "no-cap-arcs": candidate._replace(air=0., edge=0., pitch=.05, face=.05),
    "matched-mouth": candidate._replace(edge=0.),
    "matched-edge": candidate._replace(mouth=0.),
    "layer6": candidate._replace(layers=6),
    "layer8": candidate._replace(layers=8),
    "mouth10": candidate._replace(mouth=.1),
    "edge35": candidate._replace(edge=.35),
    "angle25": candidate._replace(minimum=25., layers=6, pitch=.1, face=.1),
    "angle30": candidate._replace(minimum=30., layers=5, pitch=.125, face=.125),
})
CONTROLS.update({
    "candidate-cold": ("gap-manual-cold", MANUAL["manual08-F"]),
    "candidate-warm": ("gap-manual-warm", MANUAL["manual08-F"]),
    "E-sweep": ("gap-local-warm", LOCAL["E-guard"]),
    "F-sweep": ("gap-local-warm", LOCAL["F"]),
})

CLOSE = {
    "candidate-close": ("gap-manual-warm", MANUAL["manual08-F"]),
}

CASES = {**CONTROLS, **CLOSE,
         "candidate-mask": ("gap-manual-mask", candidate),
         **{key: ("gap-manual-warm", m) for key, m in MANUAL.items()},
         **{key: ("gap-core-warm", m) for key, m in CORE.items()},
         **{key: ("gap-budget-warm", m) for key, m in BUDGET.items()},
         **{key: ("gap-warm", m) for key, m in PILOTS.items()},
         **{key: ("gap-input-warm", m) for key, m in INPUTS.items()},
         **{key: ("gap-local-warm", m) for key, m in LOCAL.items()}}


def settings(case):
    mode, mesh = CASES[case]
    first = -1 if case in CONTROLS else 90 if case in CLOSE else 95
    return mode, mesh.layers, first, 95


def run(case, args):
    mode, mesh = CASES[case]
    fixture = FIXTURE
    drawing = independent_drawing(args.build) if case == "refined-redraw" else DRAWING
    if mode not in ("redraw-gap", "fine-gap-warm"):
        fixture = args.directory / (case+".json")
        fixture.write_text(json.dumps(model_for(mesh)))
    execute(args.directory / (case+".out"), args.time, fixture, drawing, settings(case))


def measurements(case, directory):
    mode, mesh = CASES[case]
    rejected = case in {"pitch", "E", "core12"}
    rows = read(case, directory / (case+".out"), settings(case), allow_rejections=rejected)
    expected = [0,45,75,90,95] if case in CONTROLS else list(range(settings(case)[2],96))
    if [float(r["percent"]) for r in rows] != expected:
        raise ValueError(f"incorrect displacement sequence for {case}")
    for position, row in enumerate(rows):
        row["mode"] = mode
        reason = ("invalid instance placement: invalid signed area" if case == "core12" else
                  "deformable annulus intersects non-air elements")
        if rejected and not row.get("reason", "").startswith(reason):
            raise ValueError(f"unexpected air guard result for {case}")
        if mode not in ("redraw-gap", "fine-gap-warm"):
            row.update(pitch_deg=mesh.pitch, face_deg=mesh.face or "",
                       collar_mm=mesh.collar or "", air_cap_mm=mesh.air or "",
                       edge_cap_mm=mesh.edge or "", tip_mm=mesh.tip or "", mouth_mm=mesh.mouth or "",
                       minimum_deg=mesh.minimum,
                       rigid_um=25 if "core" in mode else 1)
        if "reason" in row:
            continue
        for key in ("gap_triangles", "gap_mm2", "gap_min_deg", "altitude_um_p50",
                    "span_um_p50", "aspect_p50", "aspect_p90"):
            if not math.isfinite(float(row[key])) or float(row[key]) <= 0:
                raise ValueError(f"{case} invalid window measurement {key}")
        if mode != "redraw-gap":
            if int(row["orderings"]) != 1 or row["nodes"] != rows[0]["nodes"]:
                raise ValueError(f"{case} changed indexing")
            expected_seed = position > 0 and mode.endswith("-warm")
            if int(row["seeded"]) != expected_seed or int(row["retry"]):
                raise ValueError(f"{case} unexpected seed or cold retry")
            if not math.isfinite(float(row["work_x"])):
                raise ValueError(f"{case} missing virtual work")
    return rows


def check_repeats(index):
    for percent in (0, 45, 75, 90, 95):
        warm = index["candidate-warm", percent]
        repeat = [index["candidate-cold", percent]]
        if percent >= 90:
            repeat.append(index["candidate-close", percent])
        if percent == 95:
            repeat.extend([index["manual08-F", percent], index["candidate-mask", percent]])
        for other in repeat:
            for field in ("nodes", "elements", "gap_triangles", "span_um_p50", "aspect_p50"):
                if warm[field] != other[field]:
                    raise ValueError(f"changed mesh at {percent}%")
            for field in ("fx", "fy", "torque_C", "work_x", "coenergy", "flux0"):
                if not math.isclose(float(warm[field]), float(other[field]), rel_tol=1.e-8, abs_tol=1.e-6):
                    raise ValueError(f"cold/warm disagreement in {field} at {percent}%")


def references(index):
    # Only the four intermediate independent drawings are reused. Match
    # the endpoints against fresh runs before combining the sweeps.
    reference = {p: index["refined-redraw", p] for p in (0, 45, 75, 90, 95)}
    with Path(__file__).with_name("annular-sweep.csv").open() as source:
        for row in csv.DictReader(source):
            if row["case"] != "close-redraw":
                continue
            p = int(row["percent"])
            if p in reference:
                if row["nodes"] != reference[p]["nodes"] or not math.isclose(
                        float(row["fx"]), float(reference[p]["fx"]), rel_tol=1.e-8):
                    raise ValueError("independent endpoint changed, repeat the close redraw")
            else:
                reference[p] = row
    return reference


def collect(directory, destination):
    rows = [row for case in CASES for row in measurements(case, directory)]
    index = {(r["case"], int(r["percent"])): r for r in rows}
    check_repeats(index)
    controls = references(index)
    for row in rows:
        if "reason" in row:
            continue
        percent = int(row["percent"])
        reference = controls[percent]
        row.update(reference=reference["case"], reference_fx=reference["fx"])
        if row["case"] in CLOSE and percent > 90:
            previous = index[row["case"], percent-1]
            row["fx_slope_N_mm"] = (float(row["fx"])-float(previous["fx"]))/.02
            row["ref_slope_N_mm"] = (float(reference["fx"])-float(controls[percent-1]["fx"]))/.02
            row["coenergy_secant_N"] = (float(row["coenergy"])-float(previous["coenergy"]))/.00002
        for key in ("fx", "fy", "torque_C"):
            row[key+"_abs_error"] = abs(float(row[key])-float(reference[key]))
        if percent:
            error = 100*(float(row["fx"])/float(reference["fx"])-1)
            row["fx_error_pct"] = error
            if row.get("work_x"):
                row["work_error_pct"] = 100*(float(row["work_x"])/float(reference["fx"])-1)
            if percent == 95 and row["case"] not in ("coarse-redraw","refined-redraw"):
                row["target"] = int(abs(error) <= 1 and int(row["nodes"]) < 150000)
        row["triangles_per_mm2"] = int(row["gap_triangles"])/float(row["gap_mm2"])
    fields = dict.fromkeys(["case", "percent", "nodes", "elements", "fx", "fx_error_pct",
                            "target", "fy", "torque_C", "work_x", "work_error_pct"])
    for row in rows:
        fields.update(row)
    with destination.open("w", newline="") as output:
        writer = csv.DictWriter(output, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--build", type=Path, default=ROOT/"build")
    parser.add_argument("--time", default="/usr/bin/time")
    parser.add_argument("--case", action="append", choices=list(CASES))
    parser.add_argument("--collect", type=Path, help="combine all process logs, without solving")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    if args.collect:
        collect(args.directory, args.collect)
    else:
        for name in args.case or CASES:
            run(name, args)
            measurements(name, args.directory)
