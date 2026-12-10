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
./test/rmbench/benchmark_instanced.sh --full --with-conventional   # whole machine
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

## Sample results

Linux x86-64, pinned to one core, `--repeats 2` (reused analysis session),
60-degree sector of `radial_machine_tiled.json` (40 413 nodes, 80 038 elements,
nonlinear 1117 steel and NdFeB magnets):

| method | nodes | elements | store MB | expand MB | mesh s | solve s | band | sum A^2 | rss MB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| materialized | 40413 | 80038 | 6.14 | 6.14 | 1.36 | 76.49 | 1132 | 1.243 | 68.4 |
| native | 40413 | 80038 | 1.57 | 6.14 | 1.24 | 74.17 | 1132 | 1.243 | 47.7 |

The identical `sum A^2` confirms the compressed native path reproduces the
materialized field. The native path stores about a quarter of the mesh bytes and
uses about 70% of the peak RSS, because it never builds the expanded `SolverMesh`
(only the solver's per-element working arrays are sized by the logical element
count). Solve time is comparable for this excited nonlinear problem; on a
zero-excitation fixture the assembly overhead dominates and the materialized
path is faster.

## Notes

- `mesh_s` is the Tangle meshing time for the tiles (instanced) or the whole
  model (conventional); `view_s` is currently not reported separately.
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


### G5.6 hosted results (2026-12-10)

[Extended run 48618288930](https://github.com/crobarcro/xfemm/actions/runs/48618288930)
passed both backends on commit `4b09122`. It used Ubuntu 24.04 x86-64
(4 virtual CPUs, Intel Xeon 6975P-C), GCC 13.3.0 Release, Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b` and complex PETSc 3.19.6
with default CG + ILU(3). [Ordinary CI](https://github.com/crobarcro/xfemm/actions/runs/48618298409)
also passed all seven jobs, including the original coarse issue #81 tests.

| State | Legacy solve, mat./native (s) | PETSc solve, mat./native (s) | Comparison and post-processing, legacy/PETSc (s) | Max. B error, legacy/PETSc (T) | Max. torque error, legacy/PETSc (N·m) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0° fresh | 51.29 / 72.24 | 75.90 / 75.76 | 10.12 / 10.05 | 1.67e-12 / 1.59e-10 | 2.35e-13 / 1.96e-12 |
| 5° reused | 51.89 / 81.70 | 68.97 / 74.46 | 9.89 / 10.56 | 5.83e-12 / 3.20e-10 | 5.36e-13 / 7.19e-13 |
| 15° reused | 52.16 / 90.04 | 66.46 / 69.31 | 9.92 / 10.69 | 5.72e-12 / 4.66e-11 | 2.66e-12 / 2.83e-12 |
| 5° fresh | 50.17 / 68.21 | 68.32 / 73.76 | 9.75 / 10.07 | 5.83e-12 / 3.20e-10 | 5.36e-13 / 7.19e-13 |

Every magnetic solve used nine static assemblies (the initial linear solve
and eight nonlinear updates). PETSc returned `CONVERGED_RTOL` at every
assembly, with identical KSP counts for both paths:

| Angle | PETSc iterations per assembly |
| --- | --- |
| 0° | 600, 562, 531, 508, 502, 437, 69, 35, 4 |
| 5°, reused and fresh | 600, 576, 535, 528, 523, 449, 66, 37, 4 |
| 15° | 599, 577, 548, 529, 504, 482, 65, 37, 4 |

Across all states, the largest A error was 9.46e-14 Wb/m for legacy
and 4.58e-13 Wb/m for PETSc. The largest RMS B errors were 7.07e-13 T
and 4.69e-12 T respectively. The normalized true residual never
exceeded 3.93e-9 for legacy or 1.97e-10 for PETSc. The largest
circuit linkage differences were 9.41e-15 and 2.03e-14 Wb·turn.
See the retained verbose logs for the per-angle matrix, RHS, H, energy,
force and coenergy diagnostics. Fresh and reused 5° gave **zero**
difference in nodal A (including without a gauge shift), circuit
linkage, energy/coenergy, stress force/torque and AGE torque on each path.

The mesh had 240,906 nodes and 478,500 elements. The stored logical mesh
was 2,127,622 bytes versus 38,452,048 expanded-equivalent bytes.
Meshing the templates took about 0.03 s. Initial materialized setup
(including ordering) took 0.76–0.83 s, versus 0.09–0.10 s for the native
view and ordering. End-to-end elapsed time was 561.40 s and 618.15 s, and
peak process RSS was 841,300 KiB and 1,275,632 KiB, for legacy and PETSc
respectively. These are single instrumented runs per backend, not
statistical performance results or standalone native-RSS figures.
