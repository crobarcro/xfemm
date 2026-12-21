"""Recreate the 5 A native-only instrumentation of #124 on its own revision."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import re
import subprocess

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
    path = solver / "test/native_machine_g5_5_test.cpp"
    s = path.read_text().replace("onePosition ? std::vector<MachineState>{balancedState(5., loadPeak)}",
                                 "onePosition ? std::vector<MachineState>{balancedState(5., stressPeak)}")
    s = s.replace("        TrialSolution originalTrial;", """
        if (excited && onePosition && full) {
            const auto start = std::chrono::steady_clock::now();
            const auto result = fixture.native.solve();
            const auto elapsed = std::chrono::steady_clock::now() - start;
            const auto &a = result.real.value().nodal.magneticVectorPotential;
            std::ofstream out(std::getenv("STORAGE_FIELD"), std::ios::binary);
            out.write(reinterpret_cast<const char *>(a.data()), a.size() * sizeof(double));
            out.close();
            check(out.good() && a.size() == 240906 && state.ia == 5. &&
                  std::abs(state.ib + 2.5) < 1.e-12 && std::abs(state.ic + 2.5) < 1.e-12, "wrong 5 A replay");
            std::cout << std::setprecision(17) << "native_s="
                      << std::chrono::duration<double>(elapsed).count() << std::endl;
            return;
        }
        TrialSolution originalTrial;""")
    path.write_text("#include <cstdlib>\n" + s)


def run(tree, output):
    harness = tree / "cfemm/bin/native_machine_g5_5_test"
    tiled = tree / "mfemm/testing/radial_machine/data/radial_machine_tiled.json"
    results = []
    for order, expected in STEPS.items():
        field = None
        for i, storage in enumerate(("linked", "packed", "packed", "linked")):
            stem = output / f"{order}-{i}"
            print(stem, storage, flush=True)
            env = dict(os.environ, XFEMM_SOLVER_BACKEND="legacy", XFEMM_LEGACY_PCG_STORAGE=storage,
                       OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                       STORAGE_FIELD=str(stem.with_suffix(".bin")))
            with stem.with_suffix(".log").open("w") as f:
                subprocess.run([os.getenv("TIME_BIN", "/usr/bin/time"), "-o", stem.with_suffix(".time"),
                                "-f", "%e %M", "timeout", "-k", "30s", "40m", harness, tiled,
                                "--excited", "--single", "--full",
                                *(["--template-ordering"] if order == "template" else [])],
                               env=env, check=True, stdout=f, stderr=subprocess.STDOUT)
            text = stem.with_suffix(".log").read_text()
            steps = list(map(int, re.findall(r"pcg_steps=(\d+)", text)))
            elapsed, = re.findall(r"native_s=(\S+)", text)
            wall, peak = stem.with_suffix(".time").read_text().split()
            a = stem.with_suffix(".bin").read_bytes()
            if (not 0 < float(elapsed) <= float(wall) + .01 or not 0 < int(peak) < 5 * 1024**2
                    or len(a) != 240906 * 8 or (field is not None and a != field)):
                raise ValueError(f"bad timing, memory or field {stem}")
            field = a
            results.append(dict(order=order, pair=i//2+1, storage=storage, native_s=elapsed,
                                process_s=wall, peak_KiB=peak, iterations=sum(steps),
                                by_step=" ".join(map(str, steps)), matches_original_steps=steps == expected,
                                field_sha256=hashlib.sha256(a).hexdigest()))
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
    args = cli.parse_args()
    if args.prepare:
        prepare(args.tree)
    else:
        run(args.tree, args.run)
