"""Make isolated copies of pinned Tangle for the seam diagnostic, never edit the checkout."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
from statistics import median
import subprocess
import tempfile

PINNED = "359fa9b88a34656d8f595d932eddcf8934b71963996d0ae7ee50b2e28d50855e"


def instrument(code):
    # Only the in-memory entry point emits a sample. Stop the parse clock
    # before geometry preparation (LFS, arcs and boundary matching).
    code = code.replace("bool readFemStream(std::istream& f,", """
using BridgeClock = std::chrono::steady_clock;
static thread_local BridgeClock::time_point recordsRead;
bool readFemStream(std::istream& f,""")
    code = code.replace("    // ----- Assign LFS constraints to nodes -----",
                        "    recordsRead = BridgeClock::now();")
    code = code.replace("    std::ostringstream buffer;", """    const auto begin = BridgeClock::now();
    std::ostringstream buffer;""")
    code = code.replace("    std::istringstream input(buffer.str());", """
    const auto written = BridgeClock::now();
    std::istringstream input(buffer.str());
    const auto copied = BridgeClock::now();""")
    start = code.index("    outMesh = std::move(mesh);", code.index("const auto copied = BridgeClock::now();"))
    return code[:start] + """    const auto end = BridgeClock::now();
    using Us = std::chrono::duration<double, std::micro>;
    std::fprintf(stderr, "bridge vertices=%zu write_us=%.3f copy_us=%.3f read_us=%.3f total_us=%.3f\\n",
        problem.nodes.size(), Us(written-begin).count(), Us(copied-written).count(),
        Us(recordsRead-copied).count(), Us(end-begin).count());
""" + code[start:]


def prepare(source, output, timed):
    cpp = (source / "tangle.cpp").read_bytes()
    if hashlib.sha256(cpp).hexdigest() != PINNED:
        raise ValueError("expected the pinned b5d51ad8 Tangle source")
    for version in ("stock", "roundtrip"):
        target = output / version
        target.mkdir(parents=True, exist_ok=False)
        for name in ("float256.cpp", "float256.h", "tangle_mesh.h", "LICENSE"):
            shutil.copyfile(source / name, target / name)
        code = cpp.decode()
        if version == "roundtrip":
            code = code.replace("    writeFemStream(problem, buffer);",
                                "    buffer.precision(std::numeric_limits<double>::max_digits10);\n"
                                "    writeFemStream(problem, buffer);")
        (target / "tangle.cpp").write_text(instrument(code) if timed else code)


def measure(stock, roundtrip, output):
    import matched

    def records(text, prefix):
        return [dict(pair.split("=") for pair in line.split()) for line in text.splitlines()
                if line.startswith(prefix)]

    geometry, samples = [], []
    with tempfile.TemporaryDirectory() as tmp:
        for density, angle, size in (("coarse", 15, matched.SIZE[6]), ("dense", 30, 0)):
            file = Path(tmp) / "model.json"
            file.write_bytes(matched.tiled(angle))
            for run in range(30):
                order = [("stock", stock), ("roundtrip", roundtrip)]
                for name, exe in order[::(-1 if run % 2 else 1)]:
                    command = [exe, str(file), str(size)]
                    if name == "roundtrip":
                        command.append("--strict")
                    result = subprocess.run(command, capture_output=True, check=True, text=True)
                    times = records(result.stderr.replace("bridge ", ""), "vertices=")
                    tiles = records(result.stdout, "tile=")
                    if len(times) != 2 or len(tiles) != 2:
                        raise ValueError("expected two instrumented tile meshes")
                    for i, (tile, sample) in enumerate(zip(tiles, times)):
                        if int(tile["tile"]) != i or tile["input"] != sample["vertices"]:
                            raise ValueError("unexpected tile order")
                        if name == "stock" and float(tile["six_error_m"]) > 1.e-12:
                            raise ValueError("unexpected stock precision")
                        row = dict(density=density, version=name, **tile)
                        if not run:
                            geometry.append(row)
                        elif row not in geometry:
                            raise ValueError("geometry changed")
                    costs = {key: sum(float(t[key]) for t in times)
                             for key in ("write_us", "copy_us", "read_us", "total_us")}
                    bridge = costs["write_us"] + costs["copy_us"] + costs["read_us"]
                    samples.append(dict(density=density, version=name, run=run, **costs,
                                        bridge_us=bridge, percent=100*bridge/costs["total_us"]))

            # Geometry only. No magnetic solve after shifting the origins.
            shifted = json.loads(file.read_bytes())
            for tile in shifted["tiles"]:
                for node in tile["geometry"]["nodes"] + tile["geometry"]["labels"]:
                    node["x"] += 0.5
                tile["repeat"]["center"][0] += 0.5
            for coupling in shifted["couplings"]:
                coupling["center"][0] += 0.5
            file.write_text(json.dumps(shifted))
            for name, exe in (("stock", stock), ("roundtrip", roundtrip)):
                result = subprocess.run([exe, str(file), str(size), "--strict"],
                                        capture_output=True, text=True)
                if name == "roundtrip":
                    result.check_returncode()
                elif result.returncode != 2 or "no usable matched seam pair" not in result.stderr:
                    raise ValueError("unexpected outcome for translated pinned mesh")
                print(density, name, "translated", result.returncode,
                      result.stdout.strip() or result.stderr.splitlines()[-1])
    matched.write(output / "seam-geometry.csv", geometry)
    matched.write(output / "seam-bridge.csv", samples)
    for mesh in ("coarse", "dense"):
        for version in ("stock", "roundtrip"):
            group = [p for p in samples if p["density"] == mesh and p["version"] == version]
            print(mesh, version, {k: round(median(p[k] for p in group), 3)
                                  for k in (*costs, "bridge_us", "percent")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    generate = commands.add_parser("prepare")
    generate.add_argument("source", type=Path)
    generate.add_argument("output", type=Path)
    generate.add_argument("--timed", action="store_true")
    run = commands.add_parser("measure")
    run.add_argument("stock")
    run.add_argument("roundtrip")
    run.add_argument("--output", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.source, args.output, args.timed)
    else:
        measure(args.stock, args.roundtrip, args.output)
