"""Read an instanced_solver_benchmark --partition-input export. No Schur assembly."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def require(test, reason):
    if not test:
        raise ValueError(reason)


def read_mesh(path):
    with open(path) as stream:
        n, e, p, q = map(int, stream.readline().split())
        elements = np.loadtxt(stream, dtype=np.int32, max_rows=e, ndmin=2)
        nodes = np.loadtxt(stream, max_rows=n, ndmin=2)
        pairs = (np.loadtxt(stream, dtype=np.int32, max_rows=p, ndmin=2)
                 if p else np.empty((0, 3), dtype=np.int32))
        quad = np.loadtxt(stream, dtype=np.int32, ndmin=2)
    require(elements.shape == (e, 8) and nodes.shape == (n, 3) and
            pairs.shape == (p, 3) and quad.shape == (q, 4) and q >= 2, "bad export")
    require(np.isfinite(nodes).all() and (np.abs(pairs[:, 2]) == 1).all(), "invalid data")
    for ids in (elements[:, :3], pairs[:, :2], quad):
        require(((ids >= 0) & (ids < n)).all(), "invalid node")
    flags = nodes[:, 2].astype(int)
    require((flags & 8).any(), "no explicit gauge anchor in this model")
    require(((flags[quad] & 7) != 0).all(), "missing AGE support")
    return elements, nodes[:, :2], flags, pairs, quad


def partitions(elements):
    instance, tile, local, kind = elements[:, 3:7].T
    rotor = tile == 0
    r = np.unique(instance[rotor]).size
    s = np.unique(instance[~rotor]).size
    require((r, s) in ((6, 36), (1, 6)), "expected machine ring or sector")
    require((instance[rotor] < r).all() and (instance[~rotor] >= r).all()
            and np.isin(tile, [0, 1]).all(), "unexpected template order")
    for i in range(r + s):
        ids = local[instance == i]
        require(ids.size and np.array_equal(ids, np.arange(ids.size)), "missing or duplicate element")
    yield "tiles", instance
    if r == 6:
        for a, b in [(2, 2), (3, 6), (1, 3)]:
            yield f"groups-{a}-{b}", np.where(rotor, instance // a, r + (instance - r) // b)
    yield "split-steel", 2 * instance + (kind == 2)
    for label, global_mask in [
            ("global-air", kind == 1), ("global-steel", kind == 2),
            ("global-air-steel", kind != 0), ("rotor-only", ~rotor), ("stator-only", rotor)]:
        yield label, np.where(global_mask, -1, instance)


def classify(tri, owner, flags, pairs):
    """All incident owners must agree, even if they meet at only one vertex."""
    require(owner.shape == (len(tri),) and (owner >= -1).all(), "bad element ownership")
    low = np.full(len(flags), owner.max() + 1, dtype=int)
    high = np.full(len(flags), -2, dtype=int)
    np.minimum.at(low, tri, owner[:, None])
    np.maximum.at(high, tri, owner[:, None])
    require((high >= -1).all(), "unreferenced field node")
    private = (low == high) & (low >= 0) & (flags == 0)
    private[pairs[:, :2]] = False
    return np.where(private, low, -1)


def stencils(q):
    # Five entries per ring, matching native_static2d, including endpoint copies.
    k = np.arange(len(q) - 1)
    after = np.where(k + 2 == len(q), 1, k + 2)
    before = (k - 1) % len(k)
    return np.column_stack([col for j in (0, 2) for col in
                            (q[before, j], q[k, j], q[k, j+1], q[k+1, j+1], q[after, j+1])])


def csr_bytes(rows, nnz):
    return 12 * int(nnz) + 4 * (int(rows) + 1)


def interface_nnz(retained, boundaries, outside, age, pairs):
    # Boolean scatter of dense traces, global elements and actual AGE stencils.
    # Keep both DOFs of every signed pair. Union their potential neighbours.
    n = int(retained.sum())
    lengths = np.concatenate(([len(b) for b in boundaries], np.full(len(outside), 3),
                              np.full(len(age), 10)))
    nodes = np.concatenate(boundaries + [outside.ravel(), age.ravel()])
    require(retained[nodes].all(), "eliminated global support")
    mapping = np.cumsum(retained) - 1
    ptr = np.r_[0, np.cumsum(lengths)]
    incidence = sparse.csr_matrix((np.ones(len(nodes), bool), mapping[nodes], ptr),
                                  shape=(len(lengths), n))
    if len(pairs):
        left, right = mapping[pairs[:, :2]].T
        links = sparse.csr_matrix((np.ones(len(left), bool), (left, right)), shape=(n, n))
        count, labels = sparse.csgraph.connected_components(links, directed=False)
        group = sparse.csr_matrix((np.ones(n, bool), (np.arange(n), labels)), shape=(n, count))
        incidence = (incidence @ group) @ group.T
    graph = incidence.T @ incidence
    require(graph.diagonal().all(), "missing retained row")
    return graph.nnz


def digest(*arrays):
    key = hashlib.sha256()
    for a in arrays:
        key.update(str(a.shape).encode())
        key.update(a.tobytes())
    return key.hexdigest()


def factor(xy, tri, private):
    """Unit-coefficient P1 interior experiment on physical triangles."""
    x = xy[tri]
    d = x[:, [1, 2, 0]] - x[:, [2, 0, 1]]
    area2 = d[:, 0, 0] * d[:, 1, 1] - d[:, 0, 1] * d[:, 1, 0]
    require((area2 > 0).all(), "inverted triangle")
    k = np.einsum("ijk,ilk->ijl", d, d) / (2 * area2[:, None, None])
    a = sparse.coo_matrix((k.ravel(), (tri.repeat(3, axis=1).ravel(), np.tile(tri, 3).ravel())),
                          shape=(len(xy), len(xy))).tocsr()
    ii = a[private][:, private].tocsc()
    ib = a[private][:, ~private]
    ii.sort_indices()
    numeric = digest(ii.indptr, ii.indices, ii.data)
    if not ii.shape[0]:
        return 0, 0, 0, 0, 0, 0, 0., numeric, []
    # A dense trace per connected interior component gives a tighter
    # graph bound when air or steel cuts a domain into several islands.
    count, labels = sparse.csgraph.connected_components(ii, directed=False)
    gather = sparse.csr_matrix((np.ones(len(labels), bool), (labels, np.arange(len(labels)))),
                               shape=(count, len(labels)))
    edges = ib.copy()
    edges.data[:] = 1  # include structurally present zeros
    trace = gather @ edges.astype(bool)
    components = np.split(trace.indices, trace.indptr[1:-1])
    require(all(len(c) for c in components), "floating interior component")

    rcm = sparse.csgraph.reverse_cuthill_mckee(ii, symmetric_mode=True)
    alternate = splu(ii[rcm][:, rcm].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.,
                     options={"SymmetricMode": True, "Equil": False})
    require(np.array_equal(alternate.perm_r, alternate.perm_c), "RCM pivoting")
    rcm_nnz = alternate.L.nnz
    del alternate
    lu = splu(ii, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.,
              options={"SymmetricMode": True, "Equil": False})
    require(np.array_equal(lu.perm_r, lu.perm_c) and (lu.U.diagonal() > 0).all(),
            "unexpected pivot or singular interior")
    rhs = np.ones(ii.shape[0])
    residual = np.linalg.norm(ii @ lu.solve(rhs) - rhs) / np.linalg.norm(rhs)
    require(residual < 1.e-8, "failed interior residual")
    work = int(np.sum(np.diff(lu.L.indptr).astype(np.int64)**2))
    return ii.nnz, ib.nnz, lu.L.nnz, lu.U.nnz, rcm_nnz, work, residual, numeric, components


def domain(name, index, rows, xy, node_owner):
    # First local encounter eliminates arbitrary global weld numbering.
    # Keep the actual local triangle order, also for adjacent groups.
    distinct, first, inverse = np.unique(rows[:, :3].ravel(), return_index=True, return_inverse=True)
    order = np.argsort(first)
    ids = distinct[order]
    tri = np.argsort(order)[inverse].reshape(-1, 3)
    mine = node_owner[ids] == index
    boundary = ids[~mine]
    require((node_owner[boundary] == -1).all(), "interior crosses domains")
    i, b = int(mine.sum()), len(boundary)
    ii, ib, l, u, rcm_l, work, err, numeric, components = factor(xy[ids], tri, mine)
    family = digest(tri, mine, rows[:, 4:6])
    candidate = digest(tri, mine, rows[:, 4:])
    return boundary, [boundary[c] for c in components], dict(
        partition=name, domain=int(index), tile="rotor" if rows[0, 4] == 0 else "stator",
        instances="+".join(map(str, np.unique(rows[:, 3]))), elements=len(rows),
        nonlinear_elements=int((rows[:, 6] == 2).sum()), interior=i, retained=b,
        ii_nnz=ii, ib_nnz=ib, L_nnz=l, U_nnz=u, rcm_L_nnz=rcm_l, column_square_sum=work,
        components=len(components), component_schur_bytes=8*sum(len(c)**2 for c in components),
        relative_residual=f"{err:.6g}", symbolic=family, candidate=candidate, exact=numeric,
        factor_bytes=csr_bytes(i, l), lu_bytes=csr_bytes(i, l) + csr_bytes(i, u),
        schur_bytes=8*b*b, symmetric_bytes=4*b*(b+1), recovery_bytes=8*i*b,
        coupling_bytes=csr_bytes(i, ib))


def analyze(name, owner, elements, xy, flags, pairs, quad):
    tri = elements[:, :3]
    n = len(xy)
    node_owner = classify(tri, owner, flags, pairs)
    retained = node_owner == -1
    b = int(retained.sum())
    outside = tri[owner == -1]
    boundaries, traces, records = [], [], []
    for index in np.unique(owner[owner >= 0]):
        boundary, components, record = domain(name, index, elements[owner == index], xy, node_owner)
        boundaries.append(boundary)
        traces.extend(components)
        records.append(record)
    require(sum(d["interior"] for d in records) + b == n, "DOF mismatch")
    require(sum(d["elements"] for d in records) + len(outside) == len(tri), "element mismatch")
    nnz = interface_nnz(retained, boundaries, outside, stencils(quad), pairs)
    direct = tri[retained[tri].any(axis=1)]
    keep = retained[direct]
    # Pad each retained edge or singleton with its own first retained ID.
    direct = np.where(keep, direct, direct[np.arange(len(direct)), keep.argmax(axis=1), None])
    tight = interface_nnz(retained, traces, direct, stencils(quad), pairs)
    require(tight <= nnz, "component graph larger than dense-domain estimate")
    # A conservative sweep envelope adds every possible AGE pair, including
    # periodic partners. Some edges already occur in the reference pattern.
    age_count = np.count_nonzero(flags & 7)
    sweep = min(b*b, nnz + (age_count + 2*len(pairs))**2)
    summary = dict(partition=name, field=n, elements=len(tri), global_elements=len(outside),
                   domains=len(records), retained=b, reduction_pct=round(100*(1-b/n), 4),
                   prescribed=int(((flags & 8) != 0).sum()), point_sources=int(((flags & 16) != 0).sum()),
                   age_nodes=int(((flags & 7) != 0).sum()), periodic=int((pairs[:, 2] == 1).sum()),
                   antiperiodic=int((pairs[:, 2] == -1).sum()), interface_nnz=nnz,
                   density_pct=round(100*nnz/b**2, 5), interface_bytes=csr_bytes(b, nnz),
                   component_nnz=tight, component_interface_bytes=csr_bytes(b, tight),
                   sweep_upper_bytes=csr_bytes(b, sweep), geometry_bytes=16*n,
                   workspace_bytes=8*(n + 2*b + 2*max(d["interior"] for d in records)))
    for field in ("symbolic", "candidate", "exact"):
        classes = {}
        for record in records:
            record[field] = classes.setdefault(record[field], len(classes))
        summary[field + "_classes"] = len(classes)
    for key in ("interior", "ii_nnz", "ib_nnz", "L_nnz", "U_nnz", "rcm_L_nnz", "column_square_sum",
                "components", "component_schur_bytes",
                "factor_bytes", "lu_bytes", "coupling_bytes", "schur_bytes", "symmetric_bytes",
                "recovery_bytes"):
        summary[key] = sum(d[key] for d in records)
    for key in ("factor_bytes", "schur_bytes", "recovery_bytes", "coupling_bytes"):
        summary["shared_" + key] = sum(max(d[key] for d in records if d["candidate"] == c)
                                       for c in range(summary["candidate_classes"]))
    summary["exact_factor_bytes"] = sum(max(d["factor_bytes"] for d in records if d["exact"] == c)
                                        for c in range(summary["exact_classes"]))
    summary["max_residual"] = max(float(d["relative_residual"]) for d in records)
    return summary, records


def write_csv(path, records):
    with open(path, "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("prefix")
    args = parser.parse_args()
    data = read_mesh(args.mesh)
    summaries, details = [], []
    for label, owners in partitions(data[0]):
        summary, records = analyze(label, owners, *data)
        print(label, summary["retained"], summary["factor_bytes"], summary["interface_bytes"], flush=True)
        summaries.append(summary)
        details.extend(records)
    write_csv(args.prefix + ".csv", summaries)
    write_csv(args.prefix + "-domains.csv", details)
