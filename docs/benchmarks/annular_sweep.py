"""Run or collect bounded annular experiments from an extended Release build."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import subprocess

from fixed_motion import FIXTURE, LIMIT, MAGNET, ROOT, material, recipe

DRAWING = FIXTURE.with_name("radial_machine_sliding_full.fem")
MAIN = ("cold", "warm", "redraw", "nonlinear", "nonlinear-warm", "redraw-nonlinear")
CASES = {"main-"+mode: (mode, 3, -1, 95) for mode in MAIN}
CASES.update({
    "screen.out": ("screen", 3, 0, 96),
    "band.out": ("band", 3, 0, 96),
    "firstfine": ("fine-warm", 5, 95, 95),
    "fine-rotation": ("fine-warm", 5, 95, 95),
    "ref-rotation": ("redraw", 5, 95, 95),
    "fine-minus": ("fine-warm", 5, 45, 45),
    "fine-plus": ("fine-warm", 5, 45, 45),
    "switch-minus": ("cold", 3, 45, 45),
    "switch-plus": ("cold", 3, 45, 45),
    "dense-warm": ("fine-warm", 5, -1, 95),
    "close-warm": ("fine-warm", 5, 90, 95),
    "close-redraw": ("redraw", 5, 90, 95),
    "mask-warm": ("fine-mask-warm", 5, 90, 95),
    "mask-redraw": ("redraw-mask", 5, 90, 95),
    "dense-redraw": ("redraw", 5, -1, 95),
    "thin": ("thin", 3, 95, 95),
    "thin-refined": ("thin", 3, 95, 95),
    "gram": ("nonlinear-gram-warm", 3, -1, 95),
    "ref-switch": ("redraw", 3, 45, 45),
    "ref-switch-fine": ("redraw", 5, 45, 45),
    "reduced-gram": ("nonlinear-gram-warm", 3, -1, 95),
    "reduced-redraw": ("redraw-nonlinear", 3, -1, 95),
    "reduced-fine-gram": ("fine-nonlinear-gram-warm", 5, 95, 95),
    "reduced-fine-redraw": ("redraw-nonlinear", 5, 95, 95),
    "ceramic-gram": ("nonlinear-gram-warm", 3, -1, 95),
    "ceramic-fine-gram": ("fine-nonlinear-gram-warm", 5, -1, 95),
    "ceramic-fine-redraw": ("redraw-nonlinear", 5, 95, 95),
    "ref95": ("redraw", 3, 95, 95),
    "work-warm": ("work-warm", 3, 95, 95),
    "wave": ("wave", 3, 45, 12),
    "redraw-wave": ("redraw-wave", 3, 45, 12),
    "ceramic-redraw-nonlinear": ("redraw-nonlinear", 3, 95, 95),
    "ceramic-nonlinear-warm": ("nonlinear-warm", 3, 95, 95),
})


def thin_fixture(refine=False):
    """Move auxiliary circular traces outwards without changing any solids."""
    model = json.loads(FIXTURE.read_text())
    gap = model["couplings"][0]
    for tile in model["tiles"]:
        inner = tile["name"] == gap["inner"]
        key = "innerRadius" if inner else "outerRadius"
        radius = .05844 if inner else .05847
        geometry = tile["geometry"]
        for node in geometry["nodes"]:
            r = math.hypot(node["x"], node["y"])
            if abs(r-gap[key]) < 1.e-10:
                for axis in ("x", "y"):
                    node[axis] *= radius/r
        for label in geometry["labels"]:
            r = math.hypot(label["x"], label["y"])
            if .056501 < r < .058499:
                if label["material"] != "Air":
                    raise ValueError("solid in gap")
                for axis in ("x", "y"):
                    label[axis] *= (.5*(radius+(.0565 if inner else .0585)))/r
        for arc in geometry["arcs"]:
            if arc.get("boundary") == gap["boundary"]:
                arc["maxSegDegrees"] = .04
            elif refine:
                start = geometry["nodes"][arc["n0"]]
                if .049 < math.hypot(start["x"], start["y"]) < .061:
                    arc["maxSegDegrees"] = min(arc["maxSegDegrees"], .0625)
        if refine:
            for label in geometry["labels"]:
                r = math.hypot(label["x"], label["y"])
                if .048 < r < .060 and "material" in label:
                    diameter = .000125 if "Air" == label["material"] else .0004
                    area = math.pi*(diameter/2)**2
                    label["maxArea"] = min(label["maxArea"],area) if label["maxArea"] > 0 else area
        gap[key] = radius
    return json.dumps(model)


def independent_drawing(build):
    subprocess.run(["ctest", "--test-dir", build, "-R",
                    "^native_machine_g5_8_prepare_independent_fixture$",
                    "--no-tests=error", "--output-on-failure"], check=True)
    return build / "fsolver/test/radial_machine_g58_qualification.fem"


def run(case, args):
    mode = CASES[case][0]
    drawing, fixture = DRAWING, FIXTURE
    path = args.dir / case
    if mode == "thin":
        fixture = args.dir / (case+".json")
        fixture.write_text(thin_fixture(case == "thin-refined"))
    angle = {"ref-switch": "2.75", "ref-switch-fine": "2.75",
             "fine-rotation": "5.0625", "ref-rotation": "5.0625",
             "fine-minus": "2.81249", "fine-plus": "2.81251",
             "switch-minus": "2.74999", "switch-plus": "2.75001"}.get(case, "0")
    if case in ("ref95", "dense-redraw", "close-redraw", "mask-redraw", "ref-rotation", "ref-switch-fine",
                "ceramic-fine-redraw", "reduced-fine-redraw"):
        drawing = independent_drawing(args.build)
    if "nonlinear" in mode:
        raw = recipe()
        if case.startswith("reduced"):
            # A sensitivity study, not a library grade. Keep steel and
            # all winding currents fixed and halve the linear PM source.
            model = json.loads(raw)
            magnet = model["materials"][1]
            assert magnet["name"] == MAGNET and not magnet.get("bh")
            magnet["Hc"] *= .5
            raw = json.dumps(model).encode()
        if case.startswith("ceramic"):
            name = "Ceramic 5"
            model = json.loads(raw.decode().replace(MAGNET, name))
            record = material(ROOT / "mfemm/matlib.dat", name)
            if record != material(ROOT / "cfemm/femmcli/release/matlib.dat", name):
                raise ValueError("different library magnets")
            model["materials"][1] = record
            raw = json.dumps(model).encode()
        fixture = args.dir / (case+".json")
        fixture.write_bytes(raw)
    execute(path, args.time, fixture, drawing, CASES[case], angle)
    read(case, path)


def execute(path, timer, fixture, drawing, settings, angle="0"):
    mode, layers, first, last = settings
    env = dict(os.environ, XFEMM_SOLVER_BACKEND="petsc", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", XFEMM_LEGACY_PCG_STORAGE="packed",
               PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000")
    if "gram" in mode:
        env["XFEMM_SOLVER_BACKEND"] = "legacy"
    command = [timer, "-f", "%e %M", "timeout", "-k", "30s", "80m",
               ROOT / "cfemm/bin/native_machine_g5_5_test", fixture, "--annular-sweep",
               drawing, mode, str(layers), angle, str(first), str(last)]
    with path.open("w") as output:
        subprocess.run(command, env=env, stdout=output, stderr=subprocess.STDOUT, check=True)


def read(case, path, settings=None, allow_rejections=False):
    rows, pending = [], None
    mode, layers, first, last = settings or CASES[case]
    screen = mode in ("screen", "band")
    lines = path.read_text().strip().splitlines()
    if not re.fullmatch(r"[0-9.]+ [0-9]+", lines[-1]):
        raise ValueError(f"{path} has no successful resource record")
    elapsed, rss = lines[-1].split()
    if not 0 < int(rss) < 5*1024**2:
        raise ValueError(f"{case} exceeded 5 GiB")
    for line in lines:
        if line.startswith("rejected "):
            if not screen and not allow_rejections:
                raise ValueError(line)
            prefix, reason = line.split(" reason=", 1)
            percent = int(prefix.split()[1].split("=")[1])
            rows.append(dict(percent=percent, angle=0, dy_m=0, reason=reason,
                             clearance_m=f"{.002*(1-percent/100):.10g}"))
        if not line.startswith(("pose ", "load ")):
            continue
        fields = dict(pair.split("=", 1) for pair in line.split()[1:])
        if line.startswith("pose "):
            if pending:
                raise ValueError("unresolved pose")
            fields.setdefault("dy_m", "0")
            if screen:
                rows.append(fields)
            else:
                pending = fields
        else:
            if not pending or pending["percent"] != fields["percent"]:
                raise ValueError("unmatched force record")
            pending.update(fields)
            for key in ("fx", "fy", "torque_O", "torque_C", "energy", "coenergy", "flux0", "flux1", "flux2"):
                if not math.isfinite(float(pending[key])):
                    raise ValueError(key)
            if "mask" in mode:
                for key in ("unrounded_fx", "unrounded_fy", "unrounded_torque_C"):
                    if not math.isfinite(float(pending[key])):
                        raise ValueError(key)
                if mode == "fine-mask-warm" and rows and "mask_changes" not in pending:
                    raise ValueError("missing mask comparison")
            if mode.startswith("redraw"):
                if float(pending.get("trial_T", 0)) == 0:
                    pending.pop("trial_T", None)
                for key in ("ratio", "min_deg", "work_x", "work_y"):
                    pending.pop(key, None)
            if mode == "thin":
                for key in ("work_x", "work_y"):
                    pending.pop(key, None)
            if "nonlinear" in mode:
                peak = max(float(pending.get(k, 0)) for k in ("peak_T", "trial_T"))
                # A single maximum cannot certify two different tables.
                if case.startswith("ceramic") and peak <= LIMIT:
                    pending["over_curve"] = "unknown"
                else:
                    pending["over_curve"] = int(peak > LIMIT)
                if case.startswith("reduced") and not float(pending.get("trial_T", 0)):
                    raise ValueError("missing isotropic trial peak")
            rows.append(pending)
            pending = None
    if first == -1:
        count = 5 if "gap" in mode else 8
    else:
        count = 9 if "work" in mode else last+1 if "wave" in mode else last-first+1
    if pending or len(rows) != count:
        raise ValueError(f"expected {count} records for {case}, found {len(rows)}")
    for row in rows:
        row.update(case=case, layers="" if mode.startswith("redraw") or mode in ("band", "thin") else layers,
                   process_s=elapsed, peak_KiB=rss)
    return rows


def collect(directory, cases, destination):
    rows = [row for case in cases for row in read(case, directory / case)]
    index = {(r["case"], float(r["percent"]), float(r["angle"])): r for r in rows}
    references = {
        "main-warm": "main-redraw", "main-nonlinear-warm": "main-redraw-nonlinear",
        "dense-warm": "dense-redraw", "wave": "redraw-wave", "firstfine": "ref95",
        "fine-rotation": "ref-rotation", "gram": "main-redraw-nonlinear",
        "thin": "ref95", "thin-refined": "ref95",
        "ceramic-gram": "ceramic-redraw-nonlinear",
        "ceramic-nonlinear-warm": "ceramic-redraw-nonlinear",
        "ceramic-fine-gram": "ceramic-fine-redraw",
        "close-warm": "close-redraw", "mask-warm": "mask-redraw",
        "reduced-gram": "reduced-redraw", "reduced-fine-gram": "reduced-fine-redraw",
    }
    checks = {"main-warm": "main-cold", "main-nonlinear-warm": "main-nonlinear",
              "gram": "main-nonlinear-warm", "ceramic-gram": "ceramic-nonlinear-warm"}
    for r in rows:
        case = r["case"]
        if case.startswith("mask-"):
            base = index.get((case.replace("mask-", "close-"), float(r["percent"]), float(r["angle"])))
            if base and (base["nodes"] != r["nodes"] or base["elements"] != r["elements"] or
                         any(abs(float(base[k])-float(r[k])) > 1.e-5
                             for k in ("fx", "fy", "torque_C", "coenergy"))):
                raise ValueError("mask study changed the original solve")
        reference = references.get(case)
        if not reference:
            continue
        key = float(r["percent"]), float(r["angle"])
        redraw = index.get((reference, *key))
        if redraw:
            for name in ("fx", "fy", "torque_O", "torque_C", "energy", "coenergy", "flux0", "flux1", "flux2"):
                error = float(r[name])-float(redraw[name])
                r["abs_error_"+name] = f"{abs(error):.10g}"
                if name == "fx" and key[0] != 0 and float(redraw[name]) != 0:
                    r["fx_error_pct"] = f"{abs(100*error/float(redraw[name])):.8g}"
        control = index.get((checks.get(case), *key))
        if control:
            if control["nodes"] != r["nodes"] or control["elements"] != r["elements"]:
                raise ValueError("unmatched control")
            if case != "gram" and int(control["seeded"]):
                raise ValueError("expected cold control")
            for name in ("fx", "fy", "torque_O", "torque_C", "energy", "coenergy", "flux0", "flux1", "flux2"):
                if abs(float(r[name])-float(control[name])) > 1.e-5:
                    raise ValueError(f"{case} and {checks[case]} differ on {name}")
    keys = dict.fromkeys(["case", "percent", "angle", "dy_m", "layers", "nodes", "elements"])
    for row in rows:
        keys.update(row)
    with destination.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dir", type=Path, help="directory for separate case logs")
    parser.add_argument("--case", action="append", choices=list(CASES))
    parser.add_argument("--time", default="/usr/bin/time")
    parser.add_argument("--build", type=Path, default=ROOT/"build")
    parser.add_argument("--collect", type=Path, help="write CSV from logs without solving")
    args = parser.parse_args()
    cases = args.case or list(CASES)
    args.dir.mkdir(exist_ok=True, parents=True)
    if args.collect:
        collect(args.dir, cases, args.collect)
    else:
        for case in cases:
            run(case, args)
