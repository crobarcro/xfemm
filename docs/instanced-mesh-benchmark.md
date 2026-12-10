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
