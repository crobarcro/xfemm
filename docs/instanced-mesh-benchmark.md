# Instanced solver performance benchmark

`cfemm/fsolver/test/instanced_solver_benchmark.cpp` (target
`instanced_solver_benchmark`) measures the cost of the three magnetostatic mesh
paths on the checked-in RNFoundry radial-machine fixtures:

| method | mesh | solve |
| --- | --- | --- |
| `conventional` | mesh the full redrawn `.fem` with Tangle | materialized `FSolver` |
| `materialized` | mesh each tile once, expand `InstancedMesh` into a `SolverMesh` | materialized `FSolver` |
| `native` | mesh each tile once, build a compact `LogicalMeshView` | `Static2DNative` |

Each row reports node/element counts, stored and expanded mesh bytes, mesh/view
and solve wall time, matrix bandwidth, a field checksum (`sum A^2`), and the
process peak resident set size. Run one method per process so the RSS is not
contaminated by an earlier method.

## Running

```bash
cmake --build <build-dir> --target instanced_solver_benchmark
./test/rmbench/benchmark_instanced.sh --repeats 3 --pin 2          # 60-degree sector
./test/rmbench/benchmark_instanced.sh --full --with-conventional \
  --redraw mfemm/testing/radial_machine/data/radial_machine_sliding_full.fem
```

The shell runner defaults to `--instance-divisor 6`, which divides every tile's
repeat count and switches the closure to periodic, turning the 360-degree
machine into a 60-degree sector. The sector keeps the same materials, magnets,
circuits, AGE coupling, and nonlinear steel as the full fixture while running in
roughly one sixth of the time. `--full` uses the complete checked-in
`radial_machine_tiled.json`.

Direct invocation exposes the individual methods and a rotor-position sweep:

```bash
cfemm/bin/instanced_solver_benchmark --method native \
    --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
    --instance-divisor 6 --repeats 2 --position 15 0
```

## Historical measurements

Older benchmark RSS results are not a valid compressed-path baseline.
The former native setup called `AnalysisSession::ensureMesh()`, which
expanded and retained the mesh even though the actual solve used the
logical view. The revised benchmark uses `synchronize()` and fails if the
native run materializes or imports topology. Run one method per process
to measure the peak RSS of that method itself.

## Notes

- The opt-in **Instanced solver baseline** workflow runs independent
  conventional, materialized, and native measurements for sector
  and full-ring inputs on both backends. The benchmark's historical
  `--redraw` argument can also accept a sliding-AGE conventional file.
- `mesh_s` is the Tangle meshing time for the tiles (instanced) or the whole
  model (conventional). `setup_s` is subsequent session synchronization,
  including the materialized mesh or logical view and solver ordering.
- `first_s` reports the first solve after setup. `median_s` includes all
  solves, including the first. Repeats reuse the analysis session and do
  not warm start across nonlinear solves.
- `store_MB` is `LogicalMeshView::storedByteCount()` for the native path and the
  `SolverMesh` byte size otherwise; `expand_MB` is the equivalent expanded size.
- `--position INNER OUTER` sets the AGE rotor position before solving, which is
  useful for a sweep without remeshing.
- The full 360-degree machine is intended for release/extended runs; the sector
  is the CI-friendly default.


## G5.6 full-ring zero-current qualification

The Extended machine validation Actions workflow runs both backends on
request and keeps the verbose logs as artifacts. It is not part of
ordinary pull-request CI. The temporary `validation/g5-6-*` branch
trigger allows running the workflow itself before it lands on master.

Use an out-of-tree Release build with the Tangle revision pinned in
`.github/workflows/cmake.yml`. On systems where PETSc uses Open MPI, configure
with an MPI-aware C++ compiler if CMake cannot find the MPI headers:

```sh
cmake -S cfemm -B build-g56 -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build-g56 --target native_machine_g5_5_test -j
env -u PETSC_OPTIONS XFEMM_SOLVER_BACKEND=legacy OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 /usr/bin/time -v \
  ctest --test-dir build-g56 -L '^extended-machine$' -V > g56-legacy.log 2>&1
env XFEMM_SOLVER_BACKEND=petsc PETSC_OPTIONS=-ksp_converged_reason \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /usr/bin/time -v \
  ctest --test-dir build-g56 -L '^extended-machine$' -V > g56-petsc.log 2>&1
```

`-ksp_converged_reason` only reports KSP convergence status and iterations.
It does not change the KSP, preconditioner, stopping tolerance or iteration
limit. The test uses the checked-in 6-rotor/36-stator tiled fixture at zero
current. It runs 0° → 5° → 15° with one topology and ordering setup per
solver path, then constructs two fresh sessions and solves directly at 5°.
Each operating point starts its own nonlinear solve. A linear initial guess
from the preceding Newton iteration is not a warm start from the previous
operating point.

Per-path solve timings include diagnostic matrix capture. The separately
reported comparison and post-processing time includes the test-only sparse
matrix and residual oracle, expanded FPProc objects and stress masks, and
not just the production integrals. Peak RSS is for the complete test
process, which runs both solver paths. It is not the native solver's
standalone peak RSS. Stored/expanded mesh byte counts describe topology,
not sparse matrices, preconditioners, nonlinear working arrays or FPProc
storage. The test checks the materialization counter and that the native
solver retains no expanded node or element arrays. All production solving
is unchanged.


## Corrected isolated-process baseline (2026-12-10)

[Workflow 48625079260](https://github.com/crobarcro/xfemm/actions/runs/48625079260)
completed all four combinations on commit `6600de2`. Each method ran in
its own process pinned to logical CPU 2, three solves per session at
zero current and initial AGE angle 0°. CMake Release, Ubuntu 24.04,
GCC 13.3.0 and pinned Tangle `b5d51ad8`. PETSc was complex 3.19.6 with
default CG + ILU(3), and only convergence-reason logging enabled.
Runner CPUs differ: sector/legacy AMD EPYC 7763, sector/PETSc and
full/legacy AMD EPYC 9V45, full/PETSc Intel Xeon 6975P-C. Do not
interpret time differences between runner configurations as solver speedups.

Both extents use `radial_machine_tiled.json` for instancing and the
independently drawn conventional sliding fixtures for the conventional
method. Their node counts are intentionally different. The full-ring
conventional benchmark is a timing reference, not passing evidence
for the independent G5.8 tolerances.

| Extent | Backend | Method | Nodes | Elements | Stored / expanded MiB | Mesh (s) | Setup (s) | First (s) | Median (s) | Peak RSS (MiB) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| sector | legacy | conventional | 19,052 | 37,333 | 2.91 / 2.91 | 0.21 | 0.03 | 2.89 | 2.96 | 28.4 |
| sector | legacy | materialized | 40,329 | 79,750 | 6.12 / 6.12 | 0.04 | 0.10 | 5.70 | 6.04 | 72.0 |
| sector | legacy | native | 40,329 | 79,750 | 1.59 / 6.12 | 0.04 | 0.03 | 5.34 | 5.49 | 30.4 |
| sector | petsc | conventional | 19,052 | 37,333 | 2.91 / 2.91 | 0.18 | 0.02 | 1.71 | 1.48 | 79.9 |
| sector | petsc | materialized | 40,329 | 79,750 | 6.12 / 6.12 | 0.03 | 0.07 | 3.11 | 2.86 | 130.8 |
| sector | petsc | native | 40,329 | 79,750 | 1.59 / 6.12 | 0.03 | 0.02 | 3.06 | 2.84 | 104.1 |
| full | legacy | conventional | 101,773 | 201,717 | 15.50 / 15.50 | 0.98 | 0.06 | 23.76 | 28.74 | 130.8 |
| full | legacy | materialized | 240,906 | 478,500 | 36.67 / 36.67 | 0.03 | 0.75 | 67.83 | 88.46 | 381.0 |
| full | legacy | native | 240,906 | 478,500 | 2.03 / 36.67 | 0.03 | 0.08 | 104.58 | 102.79 | 124.7 |
| full | petsc | conventional | 101,773 | 201,717 | 15.50 / 15.50 | 0.99 | 0.07 | 20.62 | 20.62 | 291.7 |
| full | petsc | materialized | 240,906 | 478,500 | 36.67 / 36.67 | 0.03 | 0.78 | 91.64 | 73.66 | 604.5 |
| full | petsc | native | 240,906 | 478,500 | 2.03 / 36.67 | 0.03 | 0.10 | 74.49 | 74.53 | 420.9 |

Here mesh storage includes geometry and connectivity only. Process RSS
also includes solver-side working vectors, sparse storage and
preconditioner memory. The baseline executable performs no field/torque
post-processing and does not capture the linear-system matrix for
equivalence; the separate G5.6 test above reports comparison and
post-processing time. `setup` includes the logical-view or expanded
topology construction and ordering, not element or AGE assembly.
The solve column includes both forms of assembly and the linear
solves; PETSc iteration logs are retained per process. The benchmark
smoke test and the actual native runs check zero materialization and
zero reference topology imports. Repeated solves reuse just the
session topology and ordering, not a previous nonlinear solution.
