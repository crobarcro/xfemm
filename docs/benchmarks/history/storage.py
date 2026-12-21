"""Recreate the 5 A native-only instrumentation of #124 on its own revision."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess

from replay import matched

REVISION = "f0f97d7cf25818b20f0d81473ed08b9103a1a33f"
STEPS = {
    "CM": [1847, 1759, 1679, 1632, 1610, 1562, 1500, 1256, 1108],
    "template": [1650, 1609, 1364, 1294, 1271, 1258, 1195, 1070, 1022],
}


def prepare(tree):
    if (subprocess.check_output(["git", "-C", tree, "rev-parse", "HEAD"]).decode().strip() != REVISION
            or subprocess.check_output(["git", "-C", tree, "status", "--porcelain"])):
        raise ValueError("expected a clean detached worktree at " + REVISION)
    solver = tree / "cfemm/fsolver"
    path = solver / "native_static2d.cpp"
    s = path.read_text().replace("        const auto linear = L.solve(options);", """
        options.tolerance = 1.e-12;
        options.max_iterations = 4000;
        const auto linear = L.solve(options);
        std::cout << "pcg_steps=" << linear.iterations << std::endl;""")
    path.write_text("#include <iostream>\n" + s)
    path = solver / "FSolverAnalysisBackend.cpp"
    s = path.read_text().replace("            ordering = view->cuthillMcKeeOrdering(adjacency);", """
            ordering = view->cuthillMcKeeOrdering(adjacency);
            if (std::getenv("STORAGE_RCM"))
                for (auto &index : ordering)
                    index = ordering.size() - 1 - index;""")
    path.write_text("#include <cstdlib>\n" + s)
    path = solver / "test/native_machine_g5_5_test.cpp"
    s = path.read_text().replace("onePosition ? std::vector<MachineState>{balancedState(5., loadPeak)}",
                                 "onePosition ? std::vector<MachineState>{balancedState(5., stressPeak)}")
    marker = "    auto meshed = fmesher::meshTiledModel(model, mesher);"
    start = s.index(marker, s.index("void runMachine("))
    s = s[:start] + """
    femm::mesh::MeshingOptions sizing;
    if (const auto *size = std::getenv("STORAGE_TILE_SIZE")) {
        sizing.defaultElementSize = std::stod(size);
        sizing.forceMaximumElementArea = true;
    }
    auto meshed = fmesher::meshTiledModel(model, mesher, sizing);""" + s[start + len(marker):]
    s = s.replace("        TrialSolution originalTrial;", """
        if (excited && onePosition) {
            const auto start = std::chrono::steady_clock::now();
            const auto result = fixture.native.solve();
            const auto elapsed = std::chrono::steady_clock::now() - start;
            const auto &a = result.real.value().nodal.magneticVectorPotential;
            std::ofstream out(std::getenv("STORAGE_FIELD"), std::ios::binary);
            out.write(reinterpret_cast<const char *>(a.data()), a.size() * sizeof(double));
            out.close();
            std::cout << "nodes=" << logical->nodeCount() << " triangles=" << logical->elementCount()
                      << " degrees=" << (full ? 360 : 60) << std::endl;
            if (!full) {
                std::ofstream xy(std::string(std::getenv("STORAGE_FIELD")) + ".xy", std::ios::binary);
                for (const auto *v : {&result.real->nodal.x, &result.real->nodal.y})
                    xy.write(reinterpret_cast<const char *>(v->data()), v->size() * sizeof(double));
                xy.close();
                check(xy.good() && !logical->periodicConstraints().empty(), "invalid sector");
            }
            check(out.good() && a.size() == logical->nodeCount() && state.ia == 5. &&
                  std::abs(state.ib + 2.5) < 1.e-12 && std::abs(state.ic + 2.5) < 1.e-12, "wrong 5 A replay");
            std::cout << std::setprecision(17) << "native_s="
                      << std::chrono::duration<double>(elapsed).count() << std::endl;
            return;
        }
        TrialSolution originalTrial;""")
    path.write_text("#include <cstdlib>\n" + s)


def sector_error(reference, field, nodes):
    """Compare different orderings only after a bijective coordinate match."""
    import numpy as np
    from scipy.spatial import cKDTree

    def read(path):
        xy = np.fromfile(str(path) + ".xy").reshape(2, nodes).T
        return xy, np.fromfile(path)

    xy, a = read(reference)
    uv, b = read(field)
    distances, index = cKDTree(uv).query(xy)
    if distances.max() > 1e-12 or len(np.unique(index)) != nodes:
        raise ValueError("sector coordinate mismatch")
    error = np.linalg.norm(b[index] - a) / np.linalg.norm(a)
    if not error <= 1e-7:
        raise ValueError(f"sector field mismatch {error}")
    return error


def run(tree, output, density=None):
    harness = tree / "cfemm/bin/native_machine_g5_5_test"
    tiled = tree / "mfemm/testing/radial_machine/data/radial_machine_tiled.json"
    output.mkdir(parents=True, exist_ok=True)
    sector = density is not None
    nodes, triangles = matched.COUNTS[density or "dense", 6 if sector else 1][1]
    flags = [] if sector else ["--full"]
    if density == "coarse":
        tiled = output / tiled.name
        tiled.write_bytes(matched.tiled(15, tight=False))
    archive = {}
    if density == "dense":
        with (Path(__file__).resolve().parents[1] / "packed-pcg.csv").open() as f:
            archive = {r["order"]: r for r in csv.DictReader(f) if r["model"] == "sector"}
    results = []
    for order in (("CM", "RCM", "template") if sector else STEPS):
        field = previous_steps = None
        expected = STEPS.get(order)
        if sector:
            expected = (list(map(int, archive[order]["iterations_by_step"].split()))
                        if density == "dense" else None)
        for i, storage in enumerate(("linked", "packed", "packed", "linked")):
            stem = output / f"{order}-{i}"
            print(stem, storage, flush=True)
            env = dict(os.environ, XFEMM_SOLVER_BACKEND="legacy", XFEMM_LEGACY_PCG_STORAGE=storage,
                       OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                       STORAGE_FIELD=str(stem.with_suffix(".bin")))
            env.pop("STORAGE_RCM", None)
            env.pop("STORAGE_TILE_SIZE", None)
            if order == "RCM":
                env["STORAGE_RCM"] = "1"
            if density == "coarse":
                env["STORAGE_TILE_SIZE"] = str(matched.SIZE[6])
            with stem.with_suffix(".log").open("w") as f:
                subprocess.run([os.getenv("TIME_BIN", "/usr/bin/time"), "-o", stem.with_suffix(".time"),
                                "-f", "%e %M", "timeout", "-k", "30s", "40m", harness, tiled,
                                "--excited", "--single", *flags,
                                *(["--template-ordering"] if order == "template" else [])],
                               env=env, check=True, stdout=f, stderr=subprocess.STDOUT)
            text = stem.with_suffix(".log").read_text()
            steps = list(map(int, re.findall(r"pcg_steps=(\d+)", text)))
            elapsed, = re.findall(r"native_s=(\S+)", text)
            wall, peak = stem.with_suffix(".time").read_text().split()
            a = stem.with_suffix(".bin").read_bytes()
            shape, = re.findall(r"nodes=(\d+) triangles=(\d+) degrees=(\d+)", text)
            if tuple(map(int, shape)) != (nodes, triangles, 60 if sector else 360):
                raise ValueError(f"wrong mesh {stem}")
            if (not 0 < float(elapsed) <= float(wall) + .01 or not 0 < int(peak) < 5 * 1024**2
                    or len(a) != nodes * 8 or (field is not None and a != field)
                    or not steps or (previous_steps is not None and steps != previous_steps)):
                raise ValueError(f"bad timing, memory or field {stem}")
            field = a
            previous_steps = steps
            results.append(dict(order=order, pair=i//2+1, storage=storage, native_s=elapsed,
                                process_s=wall, peak_KiB=peak, iterations=sum(steps),
                                by_step=" ".join(map(str, steps)),
                                matches_original_steps=steps == expected if expected else "",
                                field_sha256=hashlib.sha256(a).hexdigest()))
            if sector:
                row = results[-1]
                row.update(density=density, nodes=nodes, triangles=triangles,
                           relative_L2_vs_CM=sector_error(output / "CM-0.bin", stem.with_suffix(".bin"), nodes),
                           matches_original_hash=row["field_sha256"] == archive[order]["sha256"] if expected else "")
    with (output / "storage.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("tree", type=Path)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--prepare", action="store_true")
    group.add_argument("--run", type=Path, metavar="OUTPUT")
    cli.add_argument("--sector", choices=("coarse", "dense"), help="run the 60-degree sector")
    args = cli.parse_args()
    if args.prepare:
        if args.sector:
            cli.error("--sector selects runs only, use it with --run")
        prepare(args.tree)
    else:
        run(args.tree, args.run, args.sector)
