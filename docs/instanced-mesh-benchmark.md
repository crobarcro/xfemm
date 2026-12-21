# Instanced solver performance benchmark

[Performance guide from meshing to nonlinear motion](benchmarks/performance-guide.md) compares the recorded techniques, timings and memory costs.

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

## H1 isotropic stiffness cache

Call `FSolverAnalysisBackend::setNativeStiffnessCache(true)` before solving to
enable the experimental cache. The default is off. Each native solve attempt
starts with empty storage keyed by template and local triangle. For
`LamType == 0` and equal x and y permeabilities, rigid rotation preserves
the geometric stiffness matrix `Mx + My`. The first assembly computes this
matrix from each occurrence's canonical welded coordinates. It accepts reuse
when every upper-triangle entry agrees with the first eligible occurrence
within `1e-12 * max(1, abs(entry))`. Otherwise that occurrence uses ordinary
assembly throughout the attempt. Subsequent Newton steps skip the geometric
matrix calculation for accepted elements. Material response, tangent updates,
currents, magnetisation and boundary terms remain local to each occurrence.

Compare the same sector with and without caching in a Release build. Run
from the repository root and use the same CPU for each process.

```bash
for backend in legacy petsc; do
  for mode in off on on off off on; do
    XFEMM_SOLVER_BACKEND=$backend taskset -c 3 cfemm/bin/instanced_solver_benchmark \
      --method native --instance-divisor 6 --repeats 1 --stiffness-cache "$mode"
  done
done
```

Use only `legacy` for a build without PETSc. With the flag present, stderr
reports the median time spent in volume assembly across solves, including
first-pass validation and matrix insertion. The ordinary solve time also
includes cache allocation, setup within the solve, constraints and the
linear solver. Counts describe the last solve. Each accepted application
after an entry's first use counts as a reuse, including the first assembly's
validated matches. The cache and logical-element pointers use temporary
solver memory, reflected in peak RSS and excluded from stored mesh bytes.

The `native_static2d` H1 cases compare the final constrained matrix, RHS and
nodal solution against uncached native assembly. The
`native_h1_stiffness_cache_benchmark` smoke test requires actual reuse on a
tiled ring. Wall-clock times are not CI pass criteria.

### H1 sector measurements

A Release build with Tangle and complex PETSc produced the following
medians over three processes per setting using the sequence above on a
shared Linux worker. The 60° sector had 40,329 nodes and 79,750 elements.
Both modes took nine assemblies and printed the same rounded checksum
(1.242). The cache held 15,232 entries and recorded 465,719 reuses.

| Backend | Cache | Volume assembly (s) | Peak RSS (MiB) |
| --- | --- | ---: | ---: |
| Legacy | off | 0.314 | 37.6 |
| Legacy | on | 0.290 | 39.8 |
| PETSc | off | 0.596 | 79.8 |
| PETSc | on | 0.512 | 81.8 |

Timing varied with concurrent workloads. In a separate three-repeat PETSc
run the cached volume time increased from 0.511 to 0.640 s. Total solve
times varied by more than the observed assembly savings. Keep the cache
opt-in pending measurements on an isolated machine.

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
  ctest --test-dir build-g56 -R '^native_machine_g5_6_full_zero_current$' -V > g56-legacy.log 2>&1
env XFEMM_SOLVER_BACKEND=petsc PETSC_OPTIONS=-ksp_converged_reason \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 /usr/bin/time -v \
  ctest --test-dir build-g56 -R '^native_machine_g5_6_full_zero_current$' -V > g56-petsc.log 2>&1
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

### Qualified independent full-ring test

The later G5.8 [size-only qualification](https://github.com/crobarcro/xfemm/actions/runs/48643613868)
passed four operating points under legacy and default PETSc. It uses
249,405 independently meshed conventional nodes and 304,968 tiled
nodes, unlike the as-authored benchmark inputs above. The full
three-path qualification took 2,078 s with legacy and 1,507 s with
PETSc and peaked at 1.35 and 2.14 GiB respectively. These totals
include both tiled paths, the conventional solve, matrix/residual
capture, expanded test post-processing and the force masks. They are
not isolated native timings and cannot be used to infer a speedup.
The exact mesh controls and observable errors are in the radial-machine
fixture provenance.

## H2 volume batches

Enable `FSolverAnalysisBackend::setNativeVolumeBatching(true)` or add
`--batch-volume` to a native benchmark. Batches share a template, material,
resolved circuit and constant magnet direction where relevant. Functional
magnetisation keeps separate label groups and uses per-element evaluations.
Series turns are already reflected in the solver's per-label circuits.
The opt-in order can change floating-point summation. In a mixed model,
linear batches retain six upper-triangle entries and three load values per
element for subsequent Newton steps within the same attempt.

For a Release build with Tangle and the legacy backend, compare
`--method native --instance-divisor 6 --repeats 3 --stiffness-cache off`
with the same arguments plus `--batch-volume`. The 60° machine used 18
batches and nine assemblies. Grouping alone gave 0.259 s versus 0.257 s
for ordinary volume assembly. With linear contributions retained, the
median was 0.174 s versus 0.235 s, with peak RSS increasing from 38.6 to
42.7 MiB. Both printed 1.242 for the field checksum. These shared-worker
measurements are indicative. The H2 cases in `native_static2d` compare
the constrained system and nodal field with ordinary native assembly,
including mixed materials, alternating signed turns and magnet directions.

## Extension benchmarks

[I1 measurements](benchmarks/i1.md), [L1 feasibility](benchmarks/l1.md)
and [L9 linear qualification](benchmarks/native-qualification.md)
include commands, measured data, estimates and limitations. The
[M1 sector experiment](benchmarks/native-newton.md) checks every nonlinear
update and the final field. The [M2 winding reversal](benchmarks/native-tooth.md)
compares individual steel triangles under local saturation.
[M3](benchmarks/native-symbolic.md) repeats the reversal with and without
symbolic reuse, then changes the partition in the same session.
[M4](benchmarks/native-hybrid.md) compares ordinary, fully condensed
and hybrid Newton solutions under light, saturated and asymmetric
excitation. [M5](benchmarks/native-warm.md) repeats those checks with
full-field seeds, an AGE change and a forced cold retry.
[M6](benchmarks/native-lagged.md) repeats the M5 drives with full-space
PCG preconditioned by frozen block factors. These diagnostics
include additional full solves, which preclude timing comparisons with L9.
[M7](benchmarks/native-newton-qualification.md) separates validation
from timed nonlinear runs and compares every path with cold and warm
packed PCG and both GAMG orderings. Charge setup, failed linear trials,
factor replacement and post-processing to the same drive sequence.
[N4](benchmarks/nonlinear-motion.md) checks nonlinear motion and
[N6](benchmarks/motion-cost.md) measures the rotor-fixed oval ring
in separate processes including FPProc. Rejected motion and a warm
repeat are separate diagnostic points. The [stator-fixed extension](benchmarks/fixed-motion.md)
checks each moved coordinate set, keeps Newton evaluations inside the
steel table and compares reusable GAMG in both orderings with packed
controls. Its magnet and steel differ from N6. Use the
[serial machine study](benchmarks/serial-machine.md), [PETSc convergence
check](benchmarks/petsc-322-ring.md) and [packed PCG comparison](benchmarks/packed-pcg.md)
to choose controls. Time them again in the same build and on the same input
as each candidate. The historical timing fixture and G5.8 qualification
meshes differ.

### I1 controls available today

From the repository root, with a Release build including PETSc and the
benchmark target, run one cold full-ring control per process. These commands
use the currents in the checked-in JSON. For loaded points follow the
[phase and angle recipe](benchmarks/serial-machine.md#repeating-the-timings)
and use identical input bytes for each pair.

```sh
bench=cfemm/bin/instanced_solver_benchmark
machine=mfemm/testing/radial_machine/data/radial_machine_tiled.json
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed \
  "$bench" --method native --tiled "$machine" --position 5 0 --repeats 1
export XFEMM_SOLVER_BACKEND=petsc
export PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_converged_reason"
"$bench" --method native --tiled "$machine" --position 5 0 --repeats 1 --multigrid
"$bench" --method native --tiled "$machine" --position 5 0 --repeats 1 --multigrid --template-ordering
```

Keep the unoptimised native and materialised paths as correctness controls.
Run the [circuit jobs](circuit-verification.md) separately. Record xfemm,
Tangle and backend revisions, build flags, fixture hash, winding, angle,
offset frame, current vector, precision, tolerances, options, CPU and thread
counts. Keep H1, H2, template persistence and warm starts independently
selectable. A repeated `solve()` on unchanged inputs measures a different
workload from a moving rotor or a changing load.

### L1 partition survey

Use the [ownership rules](instanced-mesh-condensation.md#partition-and-ownership)
on the 12-pole, 36-slot fixture. Start with six rotor and 36 stator
occurrences. Compare single occurrences, adjacent groups and splits that
leave moving air or nonlinear steel global. For each candidate report

- private DOFs per domain, retained DOFs per domain and the number of
  **unique** global retained DOFs after welds, with constraints identified,
- local nonzeros, estimated factor fill for each ordering, candidate
  equivalence classes and bounds with and without sharing,
- bytes for factors, dense blocks, retained sparse matrix, workspace,
  recovery and any geometry buffers.

For $b_s$ local retained DOFs, storing symmetric dense local blocks in
double precision takes $8\sum_s b_s(b_s+1)/2$ bytes before sharing.
A dense recovery matrix adds $8\sum_s i_s b_s$ bytes for $i_s$ interior
DOFs. Include indices, allocator costs and the assembled interface
separately. Compare estimates with measured peaks once a prototype exists.
A small retained dimension alone cannot predict time or memory. If dense
storage exceeds the case budget, use a small explicit reference and evaluate
implicit application or a different partition for the full ring.

### Linear rotor sweep

The [offline sweep](benchmarks/linear-sweep.md) compares cumulative times
with full sparse refactorisation on 17 matched AGE systems. Use its field
and residual checks during L2–L6. [L9](benchmarks/native-qualification.md)
measures the native workflows including assembly, recovery, verification,
FPProc and isolated peak RSS. It compares both ordinary controls, warm
starts and fresh elimination against cached explicit and implicit solves.

### Qualification runs

| Workload | Vary | Compare |
| --- | --- | --- |
| Linear repeated solves | Independent coil loads, then successive angles | Ordinary native, explicit and implicit Schur, reuse off and on |
| Nonlinear ring | Zero current, light load, saturation and asymmetric excitation | Ordinary Newton, full condensation, hybrid and preconditioned solves |
| Moving geometry | Static, dynamic and mixed offsets, rotor ovality, general modes | Full rebuild and selective invalidation at identical coordinates |
| Combined sweep | Identical ordered points, first cold then eligible warm starts | Best qualified full solver versus each candidate including recovery |

Use a fresh process per variant and repeat paired runs in alternating order.
Report first solve, median and spread, cumulative sweep time and peak RSS.
For each step separate meshing, geometry validation, assembly, symbolic
analysis, numeric factorisation, Schur construction or application,
interface solve, recovery and residual checks. Avoid double counting nested
timers. Count cache hits and misses by reason, local solves, Krylov and
Newton iterations, retries, materialisations and ordering builds. Measure
FPProc expansion separately and include it in end-to-end user workflows.

Report the first sweep length at which cumulative candidate time including
setup beats the fastest applicable control and stays ahead over the measured
range. If there is no crossover, say so. Require numerical and
[physical acceptance](circuit-verification.md#eccentric-machine-checks)
before claiming a benefit. Publish failures, memory limits and uncertainty.
Keep wall-clock comparisons out of routine PR pass criteria.
