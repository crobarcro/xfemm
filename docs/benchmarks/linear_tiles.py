"""Offline block elimination experiment on captured, constrained xfemm systems."""
import argparse
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from l1 import classify, read_mesh, require, write_csv


def read_system(path, n):
    with open(path) as stream:
        count, entries = map(int, stream.readline().split())
        require(count == n, "field size mismatch")
        data = np.loadtxt(stream, max_rows=n, ndmin=2)
        upper = np.loadtxt(stream, ndmin=2)
    require(data.shape == (n, 4) and upper.shape == (entries, 3), "incomplete capture")
    require(np.isfinite(data).all() and np.isfinite(upper).all(), "non-finite capture")
    order = data[:, 0].astype(int)
    require(np.array_equal(np.sort(data[:, 0]), np.arange(n)), "invalid permutation")
    row, col = upper[:, :2].astype(int).T
    require((row <= col).all() and np.array_equal(upper[:, :2], np.column_stack([row, col])),
            "expected upper triangle")
    a = sparse.csr_matrix((upper[:, 2], (row, col)), shape=(n, n))
    require(a.nnz == entries, "duplicate matrix entry")
    a = a + sparse.triu(a, k=1).T
    a = a[order][:, order].tocsr()
    a.sort_indices()
    # Native planar systems use scaled unknowns and return physical A separately.
    require(np.allclose(data[:, 2] * (4.e-5 * np.pi), data[:, 3], rtol=2.e-15, atol=0.),
            "unknown planar scaling")
    return a, data[:, 1:]


def read_owners(path, elements):
    with open(path) as stream:
        for name in ("tiles", "groups-1-3"):
            owners = np.empty(len(elements), dtype=int)
            cursor = 0
            for _ in range(int(stream.readline())):
                first, end, owner = map(int, stream.readline().split())
                require(first == cursor and first < end <= len(elements), "invalid ownership")
                owners[first:end] = owner
                cursor = end
            require(cursor == len(elements), "missing ownership")
            yield name, owners
        require(not stream.read().strip(), "unexpected partition")


def factor(a, label):
    try:
        lu = splu(a.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.,
                  options={"SymmetricMode": True, "Equil": False})
    except RuntimeError as error:
        raise ValueError(f"{label} factorisation failed") from error
    require(np.array_equal(lu.perm_r, lu.perm_c) and (lu.U.diagonal() > 0).all(),
            f"{label} has unexpected pivoting or a nonpositive pivot")
    return lu


@dataclass
class Block:
    interior: np.ndarray
    trace: np.ndarray
    coupling: sparse.csc_matrix
    lu: object


class Condensed:
    """Factor each independent interior once. Never store a dense recovery map."""

    def __init__(self, a, owner, panel=32):
        require(panel > 0 and a.shape == (len(owner), len(owner)), "invalid system dimensions")
        require((a != a.T).nnz == 0, "symmetric system required")
        self.matrix = a
        self.keep = np.flatnonzero(owner < 0)
        require(len(self.keep), "no retained unknowns")
        ii = np.flatnonzero(owner >= 0)
        graph = a[ii][:, ii].tocoo()
        require((owner[ii[graph.row]] == owner[ii[graph.col]]).all(), "cross-domain interior edge")
        del graph

        # Global prescribed rows, signed pairs and AGE are already applied.
        # Take Kbb once. A periodic partner can enlarge a domain's actual trace.
        base = a[self.keep][:, self.keep].tocoo()
        rows, cols, values = [base.row], [base.col], [base.data]
        self.blocks = []
        for index in np.unique(owner[ii]):
            interior = np.flatnonzero(owner == index)
            local = a[interior]
            lu = factor(local[:, interior], f"domain {index}")
            coupling = local[:, self.keep].tocsc()
            coupling.eliminate_zeros()
            trace = np.flatnonzero(np.diff(coupling.indptr))
            coupling = coupling[:, trace]
            self.blocks.append(Block(interior, trace, coupling, lu))
            for start in range(0, len(trace), panel):
                width = slice(start, start + panel)
                columns = trace[width]
                work = lu.solve(coupling[:, width].toarray(order="F"))
                rows.append(np.repeat(trace, len(columns)))
                cols.append(np.tile(columns, len(trace)))
                values.append(-(coupling.T @ work).ravel())
        schur = sparse.coo_matrix((np.concatenate(values),
                                   (np.concatenate(rows), np.concatenate(cols))),
                                  shape=base.shape).tocsc()
        schur.eliminate_zeros()
        self.schur = schur
        self.interface = factor(schur, "retained system")

    def update_interface(self, current):
        """Reuse local factors only when every changed entry is retained."""
        require(current.shape == self.matrix.shape and (current != current.T).nnz == 0,
                "incompatible interface update")
        change = (current - self.matrix).tocoo()
        require(change.nnz > 0, "expected an AGE change")
        retained = np.zeros(current.shape[0], bool)
        retained[self.keep] = True
        require(retained[change.row].all() and retained[change.col].all(),
                "operator change touches an eliminated row or column")
        delta = change.tocsr()[self.keep][:, self.keep]
        updated = (self.schur + delta).tocsc()
        lu = factor(updated, "moved retained system")
        self.matrix, self.schur, self.interface = current, updated, lu

    def solve(self, rhs):
        reduced = rhs[self.keep].copy()
        for block in self.blocks:
            reduced[block.trace] -= block.coupling.T @ block.lu.solve(rhs[block.interior])
        result = np.empty_like(rhs)
        result[self.keep] = self.interface.solve(reduced)
        for block in self.blocks:
            load = rhs[block.interior] - block.coupling @ result[self.keep[block.trace]]
            result[block.interior] = block.lu.solve(load)
        return result


def field(xy, tri, potential):
    p, q, r = xy[tri].transpose(1, 0, 2)
    u, v = (q-p).T, (r-p).T
    det = u[0]*v[1] - u[1]*v[0]
    require((det > 0).all(), "invalid element orientation")
    a, b, c = potential[tri].T
    return np.stack(((u[0]*(c-a) - v[0]*(b-a)) / det, (u[1]*(c-a) - v[1]*(b-a)) / det))


def check(a, data, result, xy, tri):
    rhs, native, reference = data.T
    norm = np.linalg.norm(rhs)
    require(norm > 0., "expected magnet excitation")
    residual = np.linalg.norm(a @ result - rhs) / norm
    native_residual = np.linalg.norm(a @ native - rhs) / norm
    potential = result * (4.e-5 * np.pi)
    delta_a = np.max(np.abs(reference - potential))
    delta_b = np.linalg.norm(field(xy, tri, reference - potential), axis=0).max()
    scale_b = np.linalg.norm(field(xy, tri, reference), axis=0).max()
    require(residual < 1.e-9, f"relative full residual {residual}")
    require(delta_a <= 1.e-7 + 1.e-7*np.max(np.abs(reference)), f"potential error {delta_a}")
    require(delta_b <= 1.e-6 + 1.e-5*scale_b, f"flux density error {delta_b}")
    return dict(relative_residual=residual, native_relative_residual=native_residual,
                max_A_Wb_per_m=delta_a, max_B_T=delta_b)


def measure(solve, rhs):
    times = []
    for _ in range(7):
        start = perf_counter()
        result = solve(rhs)
        times.append(perf_counter() - start)
    return result, float(np.median(times))


def run(prefix):
    elements, xy, flags, pairs, _ = read_mesh(prefix + ".mesh")
    tri = elements[:, :3]
    a, zero = read_system(prefix + ".zero", len(xy))
    second, loaded = read_system(prefix + ".loaded", len(xy))
    require((a != second).nnz == 0, "drive changed matrix, numerical reuse refused")
    require(not np.array_equal(zero[:, 0], loaded[:, 0]), "drive did not change the load")
    del second
    moved, shifted = read_system(prefix + ".moved", len(xy))
    drives = [("zero", a, zero), ("loaded", a, loaded), ("moved", moved, shifted)]
    # Independent full sparse elimination. Reuse its factors on a load edit
    # and refactor the complete system when the AGE changes.
    references = {}
    for drive, matrix, data in drives:
        setup = 0.
        if drive != "loaded":
            start = perf_counter()
            direct = factor(matrix, "full system")
            setup = perf_counter() - start
        result, elapsed = measure(direct.solve, data[:, 0])
        references[drive] = result
        errors = check(matrix, data, result, xy, tri)
        yield dict(nodes=len(xy), partition="full", drive=drive, interiors=0,
                   retained=len(xy), schur_nnz=0, setup_s=setup, median_solve_recover_s=elapsed,
                   full_lu_delta_A=0., **errors)
    del direct
    for name, owners in read_owners(prefix + ".owners", elements):
        for drive, matrix, data in drives:
            setup = 0.
            if drive == "zero":
                start = perf_counter()
                owner = classify(tri, owners, flags, pairs)
                model = Condensed(matrix, owner)
                setup = perf_counter() - start
            elif drive == "moved":
                start = perf_counter()
                model.update_interface(matrix)
                setup = perf_counter() - start
            result, elapsed = measure(model.solve, data[:, 0])
            errors = check(matrix, data, result, xy, tri)
            delta = np.max(np.abs(result - references[drive])) * (4.e-5 * np.pi)
            require(delta < 1.e-9, f"full LU discrepancy {delta}")
            yield dict(nodes=len(xy), partition=name, drive=drive, interiors=len(model.blocks),
                       retained=len(model.keep), schur_nnz=model.schur.nnz,
                       setup_s=setup, median_solve_recover_s=elapsed, full_lu_delta_A=delta, **errors)
        del model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefixes", nargs="+")
    parser.add_argument("--csv", required=True, type=Path)
    args = parser.parse_args()
    results = []
    for path in args.prefixes:
        for row in run(path):
            print(row, flush=True)
            results.append(row)
    write_csv(args.csv, results)
