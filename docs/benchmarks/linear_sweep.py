"""Measure cumulative linear algebra costs on paired --linear-sweep captures."""
import argparse
import csv
import filecmp
import multiprocessing
from pathlib import Path
import resource
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from scipy import sparse

from l1 import classify, read_mesh, require, write_csv
from linear_tiles import Condensed, check, factor, read_owners, read_system


def sustained(candidate, control):
    """One-based length after the final loss or tie, or None if never sustained."""
    require(len(candidate) == len(control) > 0, "unpaired sweep")
    last = 0
    for length, (cost, baseline) in enumerate(zip(candidate, control), 1):
        require(np.isfinite(cost) and np.isfinite(baseline), "invalid time")
        if cost >= baseline:
            last = length
    return last + 1 if last < len(candidate) else None


def manifest(prefix):
    with open(prefix + ".sweep") as stream:
        rows = list(csv.DictReader(stream))
    angles = [float(row["inner_deg"]) for row in rows]
    require([int(row["point"]) for row in rows] == list(range(17)) and
            angles[0] == 0 and angles[-1] == 60 and (np.diff(angles) > 0).all(),
            "incomplete or unordered rotor sweep")
    times = [float(row["native_s"]) for row in rows]
    require(np.isfinite(times).all() and min(times) > 0, "invalid capture timing")
    return angles, times


def prepare(packed, petsc, directory):
    # Decode each text capture once, outside the isolated timing processes.
    for ext in (".mesh", ".owners"):
        require(filecmp.cmp(packed + ext, petsc + ext, shallow=False), "inconsistent mesh or plan")
    angles, first = manifest(packed)
    other, second = manifest(petsc)
    require(angles == other, "different angle sequences")
    with open(packed + ".mesh") as mesh:
        n = int(mesh.readline().split()[0])
    for i in range(len(angles)):
        a, x = read_system(f"{packed}.step{i}", n)
        b, y = read_system(f"{petsc}.step{i}", n)
        require((a != b).nnz == 0 and np.array_equal(x[:, 0], y[:, 0]),
                f"backend equations differ at point {i}")
        sparse.save_npz(directory / f"matrix{i}.npz", a, compressed=False)
        np.save(directory / f"data{i}", np.column_stack((x, y)))
    return list(zip(angles, first, second))


def trajectory(prefix, directory, points, name, repeat):
    elements, xy, flags, pairs, _ = read_mesh(prefix + ".mesh")
    tri = elements[:, :3]
    if name != "full":
        owners = dict(read_owners(prefix + ".owners", elements))[name]
    records = []
    cumulative = 0.
    for i, (angle, packed_s, petsc_s) in enumerate(points):
        matrix = sparse.load_npz(directory / f"matrix{i}.npz")
        data = np.load(directory / f"data{i}.npy")
        rhs = data[:, 0]
        start = perf_counter()
        if name == "full":
            if i:
                del model
            model = factor(matrix, "full system")
        elif not i:
            model = Condensed(matrix, classify(tri, owners, flags, pairs))
        else:
            model.update_interface(matrix)
        ready = perf_counter()
        result = model.solve(rhs)
        end = perf_counter()
        cumulative += end - start

        # Full LU in the first repetition supplies a fixed independent answer
        # for each position, even when a later repetition runs it last.
        reference = directory / f"reference{i}.npy"
        if name == "full" and repeat == 1:
            np.save(reference, result)
        delta = np.max(np.abs(result - np.load(reference))) * (4.e-5 * np.pi)
        require(delta < 1.e-9, f"full LU discrepancy {delta}")
        packed = check(matrix, data[:, :3], result, xy, tri)
        petsc = check(matrix, data[:, 3:], result, xy, tri)
        records.append(dict(nodes=len(xy), repeat=repeat, partition=name, length=i + 1,
                            inner_deg=angle, retained=len(xy) if name == "full" else len(model.keep),
                            setup_or_update_s=ready-start, solve_recover_s=end-ready,
                            cumulative_s=cumulative, full_lu_delta_A=delta,
                            relative_residual=packed["relative_residual"],
                            packed_max_A=packed["max_A_Wb_per_m"], packed_max_B=packed["max_B_T"],
                            petsc_max_A=petsc["max_A_Wb_per_m"], petsc_max_B=petsc["max_B_T"],
                            packed_residual=packed["native_relative_residual"],
                            petsc_residual=petsc["native_relative_residual"],
                            packed_capture_s=packed_s, petsc_capture_s=petsc_s,
                            peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    return records


def run(packed, petsc):
    methods = ["full", "tiles", "groups-1-3"]
    records = []
    with TemporaryDirectory() as tmp, multiprocessing.get_context("spawn").Pool(
            processes=1, maxtasksperchild=1) as pool:
        directory = Path(tmp)
        points = pool.apply(prepare, (packed, petsc, directory))
        for r in range(len(methods)):
            costs = {}
            # Rotate order, one fresh Linux process per method and repetition.
            for name in methods[r:] + methods[:r]:
                rows = pool.apply(trajectory, (packed, directory, points, name, r + 1))
                records.extend(rows)
                costs[name] = [row["cumulative_s"] for row in rows]
                print(r + 1, name, costs[name][-1], rows[-1]["peak_KiB"], flush=True)
            for candidate, control in [(1, 0), (2, 0), (2, 1)]:
                a, b = methods[candidate], methods[control]
                print(a, "beats", b, "from", sustained(costs[a], costs[b]), flush=True)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packed")
    parser.add_argument("petsc")
    parser.add_argument("--csv", required=True, type=Path)
    args = parser.parse_args()
    write_csv(args.csv, run(args.packed, args.petsc))
