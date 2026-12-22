# Prescribed values on the moving full ring

**A wide search for each fixed segment endpoint took nearly all the
time previously attributed to prescribed boundaries.** Visiting the
sparse matrix once per batch reduced segment elimination from 72–77 s
to 0.58–0.67 s over nine positions. Ordinary packed PCG finished
8–11% sooner, serial exact Newton 23–30% sooner and the two-worker
prototype 20–26% sooner.

[Per-position results](packed-boundary.csv) ·
[Process summaries](packed-boundary-summary.csv) ·
[Runner](motion_cost.sh) · [Checks](fixed_motion.py) ·
[Previous PETSc optimisation](petsc-assembly.md)

## Paired measurements

Each cell gives the first order / reverse order. All rows use the same
240,906-node distorted mesh, nonlinear materials, excitation and
positions. Scalar and sparse differ only in the handling of consecutive
fixed segment values. The PETSc controls include the air-gap allocation
improvement from #157. Total charges setup, motion, validation, solve
and FPProc. Peak RSS includes the rejected edit, repeat and exports,
which are outside the nine-position totals.

| Native method | Segment elimination s | Assembly s | Solve s | Total s | Peak MiB |
|---|---:|---:|---:|---:|---:|
| Ordinary packed, scalar | 76.50 / 77.00 | 87.75 / 88.41 | 662.77 / 659.28 | 693.43 / 688.21 | 443.5 / 443.6 |
| Ordinary packed, sparse | 0.67 / 0.60 | 13.09 / 11.93 | 605.93 / 581.41 | 635.41 / 610.84 | 444.3 / 444.3 |
| Serial exact, scalar | 76.36 / 76.60 | 87.21 / 87.85 | 299.72 / 302.37 | 328.85 / 330.91 | 612.0 / 612.0 |
| Serial exact, sparse | 0.61 / 0.58 | 11.38 / 10.76 | 223.57 / 206.50 | 252.91 / 233.14 | 611.4 / 611.2 |
| Two-worker exact, scalar | 71.82 / 73.16 | 82.34 / 83.72 | 239.75 / 239.00 | 266.70 / 265.97 | 607.2 / 607.4 |
| Two-worker exact, sparse | 0.65 / 0.61 | 11.96 / 11.05 | 184.80 / 169.04 | 214.60 / 196.81 | 607.3 / 607.2 |
| Template GAMG | 0.22 / 0.18 | 24.65 / 24.59 | 266.11 / 269.03 | 295.04 / 297.18 | 658.3 / 658.0 |
| Global GAMG | 0.20 / 0.20 | 25.62 / 26.21 | 265.19 / 282.90 | 292.87 / 312.48 | 674.0 / 675.4 |

The remaining scans, point operations and recording together took
0.52–0.63 s per packed sweep. Segment elimination itself fell by over
99% in every matched pair. On the unchanged repeat with zero PCG
iterations, the same operation fell from 0.888–1.015 s to 0.007–0.013 s.
Peak RSS changed by less than 1 MiB in each matched pair.

Linear time varied on the shared host. For instance, ordinary packed
linear work took 18 s longer in the first sparse run, while serial
exact linear work took 18 s less in the reverse run. Use the segment
and assembly measurements for attribution. Two orders are insufficient
to predict a precise wall-time saving on another host.

## Does condensation now pay?

The best ordinary method was global GAMG in run 1 and template GAMG
in run 2. Against that baseline, the dense-ring conclusion from
[#157](petsc-assembly.md) changes again.

| Sparse path | Total saving vs best ordinary | First sustained lead vs best ordinary | Total saving vs sparse serial exact |
|---|---:|---:|---:|
| Serial exact | 13.6% / 21.6% | Position 2 / 1 | — |
| Two-worker exact | 26.7% / 33.8% | Position 1 / 1 | 15.1% / 15.6% |

The lead compares each cumulative prefix with the fastest ordinary
prefix at that length and requires a win through position nine.
Ordinary packed still uses the least memory. Its linear solves alone
cost 568–591 s, limiting the effect of faster assembly.

The two-worker path now meets the [original O2 gate](fixed-motion.md#decision-and-stop-conditions)
in both orders on this case. The worker comparison uses the **same
sparse elimination on both sides**. Local work fell from 115.27 /
106.38 s to 72.96 / 65.83 s. The 72–77 s saved by the boundary
change is independent of parallelism.

Use serial exact as a candidate for this dense eccentric sweep.
The [coarse repeat and four-CPU pool study](coarse-packed-boundary.md)
found no consistent isolated benefit from the helper on that mesh.
Keep it opt-in. A comparison on a second host remains outstanding.
This measurement does not establish a win for a sector, a different
steel curve, an untiled redraw or a different number of workers.

## Numerical checks

The bank passed all 144 distinct-position solves and 16 residual-only
repeats. All 60 matched scalar/sparse pairs had byte-identical exported
coordinates and nodal potentials. The printed residuals, iteration
counts, forces, torques and circuit values agreed exactly. Every binary
also matched its corresponding export from the earlier #157 campaign.
All paths made 79 assemblies and 70 Newton corrections per sweep.
Linear counts were 86,616 for ordinary packed, 14,881 for each exact
method, 4,045 for template GAMG and 3,879 for global GAMG.

Across controls, maximum absolute differences were below 8.49e−14 in
nodal potential, 3.03e−11 N in either force component, 7.74e−13 N m
in torque and 1.32e−14 Wb-turn in linkage. Currents and voltages
matched. The maximum final nonlinear residual was below 8.29e−14.
Reprocessing the raw exports reproduced both CSVs byte for byte.

The machine has no periodic node pairs. The compact `legacy_pcg`
regression compares every matrix entry and RHS value against the
scalar implementation before and after both periodic signs. It covers
nonzero and repeated conflicting values, shared neighbours, the two
band limits, stored zeros and a new coupling after reassembly.

## Why this helped

PCG packs the matrix **after** applying boundary conditions. Real native
assembly still works on the legacy symmetric linked lists. Each scalar
`CBigLinProb::SetValue(i, x)` probes a range of possible neighbours,
calls `Get` for each and clears the nonzero couplings after shifting
their contributions into the right-hand side. The welded ring with
template ordering has a bandwidth of 212,476 for 240,906 rows. Each
call therefore examines at least 212,476 positions. With 720 endpoint
calls per assembly and 79 assemblies, the scalar implementation makes
over 12 billion candidate probes per sweep. This lower bound follows
from the search interval and measured call counts.

The new native real path collects just the consecutive fixed segment
endpoints. For a wide batch it walks the stored upper triangle once
and indexes entries arriving from earlier rows for the constrained
columns. Later columns are directly accessible from each row.
The replay preserves the scalar search interval, diagonal and
subtraction order. In particular, if the same endpoint is prescribed
twice with different values, the first visit shifts its neighbours
and clears its edges. The last value determines its own RHS. Sorting
or keeping only the last value would change that result.

There is a separate correctness question for models that prescribe
an air-gap node directly. Native bandwidth comes from volume
connectivity. A fixed node coupled beyond that band can have an
entry outside the scalar search interval. The batch deliberately
preserves the scalar interval, including its asymmetric endpoints.
The moving-ring comparison does not qualify such a boundary placement.

The index uses one temporary integer per system row (about 0.92 MiB
here) plus lists of incoming edges to constrained columns. It expires
before the matrix changes again. A new batch sees new entries after
a wipe, motion or periodic row union. Short and narrow batches use
the scalar path when there is at most one value or the number of
values times the positive bandwidth is at most the row count. This
is a cost heuristic. No timing claim is made for other bandwidths.

- Point loads and point prescriptions stay interleaved in input order.
  Periodic and antiperiodic constraints still follow all fixed values.
- The optimisation also applies if linked PCG is selected in the same
  native path. Measurements here use packed PCG. PETSc uses the
  scalar interface for each endpoint. The independent materialised
  solver, complex solver, PCG kernels and solver defaults are unchanged.
- The same full-field assembly precedes ordinary and exact Newton
  work. The segment timer covers only the call applying the batch on
  that matrix, including construction of its sparse index. The outer
  prescribed timer also covers scans, point operations, value evaluation
  and recording. Both are included in assembly. Do not sum these clocks.

## Reproduction

Use the [#157 workload and hardware configuration](petsc-assembly.md#protocol-and-timing-boundaries)
and [fixed-motion recipe and hashes](fixed-motion.md#protocol). All
paths use the same 12-pole, 36-slot full ring with 478,500 triangles,
annealed carbon steel, bonded magnets and (5, −2.5, −2.5) A. The
50 µm stator-fixed offset and 50 µm rotor ovality are unchanged.
The nine positions span 0–30° in 3.75° steps. All nine start cold
because coordinates change. An invalid movement must be rejected.
A final repeat must use the previous field and take zero iterations.

The control at `d06acb94a85144b4457885a887fe39019a7aa4e5` adds the
ordered segment list and timers to #157 and replays scalar SetValue
calls. The sparse implementation is `9909955266758d17c56a149b912a76ebaf24a611`.
Run the scripts from `3449093e306c2c073e008d03ab73097cece5c84e` or
this documentation revision. Rebuild C++ clients for the extra
backend method and report fields. Use separate worktrees because
CMake places the executables in cfemm/bin.

```bash
set -eu
scratch=$(mktemp -d)
git worktree add --detach "$scratch/control" d06acb94a85144b4457885a887fe39019a7aa4e5
for src in "$scratch/control" "$PWD"; do
  cmake -S "$src/cfemm" -B "$src/build-bc" -DCMAKE_BUILD_TYPE=Release \
    -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON
  cmake --build "$src/build-bc" -j2 --target native_machine_g5_5_test
done
cmake --build build-bc -j2 --target legacy_pcg_test
ctest --test-dir build-bc -R '^legacy_pcg$' --no-tests=error --output-on-failure
python3 -B docs/benchmarks/test_native_qualification.py
bash docs/benchmarks/motion_cost.sh build-bc/bank boundary \
  "$scratch/control/cfemm/bin/native_machine_g5_5_test"
python3 -B docs/benchmarks/fixed_motion.py boundary build-bc/bank
```

Allow about 0.93 GB for binary exports. The first order pairs scalar
then sparse for serial exact, ordinary packed and two-worker exact,
followed by template and global GAMG. The second reverses the full
sequence. The local campaign paused between the first two processes
to build and smoke-test the change. Builds and other simulations were
outside the timed runs. The machine was shared. The runner limits each
process to 70 minutes and rejects peaks of 5 GiB or more. The Release
build used GCC 14.2, PETSc 3.22.5 complex and the local pinned Tangle
checkout at `b5d51ad8639526a83576b42aee5ce1ef82d96e9b` on a Xeon Platinum
8573C with a four-CPU quota and 16 GiB memory. One MPI rank, one BLAS
thread and one OpenMP thread were used throughout. Only paired exact
launches a second worker.
