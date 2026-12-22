# Live AMD Cholesky on the eccentric full ring

**Single-worker exact Newton finished 46.3% sooner on the coarse mesh
and 34.6% sooner on the dense mesh** when we replaced packed PCG on the
reduced interface with AMD-ordered sparse Cholesky. The complete time
includes preparation, rotor movement, validation, assembly, solution,
field recovery and post-processing at nine positions. These are measured
whole-machine results. Both methods used the same local elimination,
constraints, nonlinear tolerance and ordering of the full field.

[Coarse runs](coarse-newton-amd-summary.csv) ·
[Coarse points and errors](coarse-newton-amd.csv) ·
[Dense runs](newton-amd-summary.csv) · [Dense points and errors](newton-amd.csv) ·
[Enable the option](#opt-in-from-c) · [Reproduce](#reproduction)

## Matched measurements

Times are seconds. The first pair gives total time in the forward and
reverse **method** orders. The positions always advance from 0° to 30°.
The next two columns are arithmetic means over those passes. Solve
includes assembly and recovery. Peak RSS is the higher isolated
process maximum in MiB. Percentage savings use the ratio of mean times.

| Coarse, 101,784 nodes and 200,616 triangles | Total by pass | Mean total | Mean solve | Peak MiB |
|---|---:|---:|---:|---:|
| Exact Newton, AMD Cholesky | 66.64 / 70.92 | **68.78** | 54.24 | 287.1 |
| Exact Newton, packed PCG | 127.06 / 129.02 | 128.04 | 114.23 | 266.9 |
| Ordinary packed PCG | 215.27 / 220.86 | 218.07 | 205.60 | 206.4 |
| Ordinary PETSc GAMG, global | 140.62 / 135.54 | 138.08 | 124.95 | 311.8 |
| Ordinary PETSc GAMG, template | 149.19 / 151.23 | 150.21 | 137.25 | 313.2 |

| Dense, 240,906 nodes and 478,500 triangles | Total by pass | Mean total | Mean solve | Peak MiB |
|---|---:|---:|---:|---:|
| Exact Newton, AMD Cholesky | 207.13 / 224.40 | **215.77** | 180.52 | 591.8 |
| Exact Newton, packed PCG | 348.42 / 311.71 | 330.06 | 291.90 | 613.5 |
| Ordinary packed PCG | 761.51 / 816.35 | 788.93 | 750.70 | 475.1 |
| Ordinary PETSc GAMG, global | 353.37 / 443.99 | 398.68 | 360.14 | 677.9 |
| Ordinary PETSc GAMG, template | 431.53 / 325.02 | 378.28 | 341.65 | 676.5 |

- **Against the previous exact method**, AMD saved 47.6% / 45.0%
  coarse and 40.6% / 28.0% dense. It led from the first position and
  stayed ahead in every cumulative comparison, including against the
  fastest ordinary prefix. No multi-position amortisation was needed.
- **Against ordinary solvers**, the mean saving was 68.5% coarse and
  72.7% dense versus packed PCG. Against the faster GAMG ordering by
  mean time it was 50.2% coarse and 43.0% dense. Global and template
  GAMG traded the dense lead between passes. There is no matched
  untiled redraw for this motion and no historical speed ratio here.
- **Memory** increased by 20.2 MiB coarse and decreased by 21.7 MiB
  dense against exact packed. These are process high-water marks,
  including the rejected edit, repeat and binary exports. The difference
  does not isolate the factor's memory. Ordinary packed remained the
  smallest. Compressed mesh storage was the same for every method,
  1,135,142 bytes coarse and 2,257,270 bytes dense.
- **Scope** is the nonlinear, stator-fixed ring with the 42-tile
  partition. This does not establish a winner for other partitions,
  sectors, linear problems or concurrent jobs. No worker was added.

## Where the time went

All cells are mean seconds per nine-position sweep. Local work includes
private factorization, local Schur formation and insertion. Interface
assembly precedes the interface solve. For AMD, the solve includes
conversion from the live constrained matrix. Post-processing includes
explicit geometry expansion. The listed phases omit other work such as
motion and residual checks.

| Mesh and method | Local work | Interface assembly | Interface solve | Post-processing |
|---|---:|---:|---:|---:|
| Coarse packed exact | 26.39 | 3.20 | 70.45 | 8.81 |
| Coarse AMD exact | 29.75 | 3.41 | **5.93** | 9.47 |
| Dense packed exact | 150.00 | 4.65 | 104.98 | 22.08 |
| Dense AMD exact | 138.96 | 4.40 | **7.97** | 20.10 |

| AMD interface | Rows | Conversion s | Symbolic work s | Numerical factor s | Triangular solve s | Peak factor slots |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 5,340 | 0.86 | 0.38 | 4.48 | 0.22 | 1,921,988 |
| Dense | 6,120 | 1.01 | 0.53 | 6.20 | 0.23 | 2,578,192 |

The interface clock fell by **11.9× coarse and 13.2× dense**. The earlier
[standalone comparison](trace-replay.md) used already contiguous arrays
and suggested 53% and 29% whole-machine savings. The measured results
include conversion, a different memory footprint and timing variation
elsewhere. The dense first pass in particular spent 24.1 s less on
unchanged local work, while in reverse it spent 2.0 s more. Counting
only the difference in mean interface clocks gives 64.52 s coarse and
97.01 s dense, or 50.4% and 29.4% of the respective packed exact totals.
This isolates the scale of the opportunity without attributing the
whole observed difference to Cholesky.

**The next bottleneck is local elimination.** It accounts for 43% of
the coarse total and 64% of the dense total with AMD. First profile
private numerical factorization separately from multiple-RHS solves,
Schur updates and insertion. Compare batched dense kernels with the
current local implementation on identical tangents. The remaining
interface solve is only 9% / 4% of total time. Keep the existing
two-worker option independent, with one worker as the default, so an
outer job pool can control concurrency. This experiment gives no
evidence for changing that default.

## Correctness and reuse

The analytical cubic Newton test solves both the field and correction
systems through the direct interface for ten steps, with a prescribed
value and two private interiors. Every recovered component must agree
with the analytical solution and iterative control within 1e−11.
Additional checks cover periodic and antiperiodic pairs, an indefinite
trace, symbolic invalidation, plan changes, a changed-current warm
solve, forced cold retry and failure of both attempts.

For both machine passes, all methods took 80 assemblies coarse and 79
dense, excluding the unchanged repeat. The direct solver performed
nine symbolic analyses and 71 / 70 numerical factorizations, including
nine corrections on each mesh. The packed interface required 15,392 /
14,881 iterations. No direct solve used a Krylov iteration. No position
needed a cold retry. Every rejected movement preserved the previous
solution. Both fresh sessions started directly at 30° and reproduced
the sweep's coordinates and potentials exactly, including the repeat.
The two `amd-fresh` rows per mesh are additional correctness controls,
excluded from timings and summaries.

Maximum absolute differences for AMD across the two sweeps include
comparisons with exact packed, all three ordinary controls and the
previous pass. Currents and voltages agreed exactly.

| Mesh | Potential Wb/m | Force x N | Force y N | Torque N·m | Flux linkage Wb-turn |
|---|---:|---:|---:|---:|---:|
| Coarse | 7.99e−14 | 2.07e−11 | 2.31e−11 | 6.95e−13 | 1.02e−14 |
| Dense | 8.11e−14 | 4.82e−11 | 3.23e−11 | 1.09e−12 | 1.10e−14 |

| Relative residual | Coarse maximum | Dense maximum | Existing limit |
|---|---:|---:|---:|
| Nonlinear | 5.03e−14 | 8.25e−14 | 1e−12 |
| Interface | 2.37e−11 | 1.76e−11 | 1e−5 |
| Private | 3.21e−11 | 3.31e−11 | 1e−8 |
| Recovered full equation | 3.40e−11 | 3.38e−11 | 1e−5 |

These upper bounds are rounded up. The checks use the unrounded
outputs and the existing [field and circuit tolerances](native_qualification.py).
They assess agreement on identical meshes. They do not repeat the
independent physical redraw qualification.

## Live solver and reuse boundary

The exact path still assembles and constrains the full Newton tangent,
eliminates the same tile interiors and assembles the same retained
system. The optional solver reads the **constrained** upper triangle
from the selected backend. It retains explicit zeros and the solver row
map. Packing rows contiguously gives CHOLMOD the lower triangle in CSC
order by symmetry. The direct solve returns its vector to the usual
retained backend. Existing checks then evaluate the actual retained
equations, recover the interiors and check the full field or correction.
Each answer drives the next nonlinear evaluation.

One CHOLMOD context belongs to one Newton attempt. AMD ordering and
the symbolic factor are reused only for identical row IDs, offsets and
column indices. The numerical factor is rebuilt on every step. A
different attempt, including a cold retry, starts from scratch. There
is no shared mutable CHOLMOD state between sessions. This deliberately
forgoes cross-position symbolic reuse. The [captured systems](trace-replay.md)
changed pattern on every move. A stationary excitation sweep could
benefit from a longer-lived symbolic cache in future.

The original full field can seed a warm Newton solve. A direct solve
does not take a linear starting vector. An unchanged warm repeat passes
the residual check without a factorization. If a seeded attempt fails,
the existing retry policy uses the same direct method cold. Failure
on a non-positive pivot, unavailable ordering or unsupported build
does not select a different solver. Installing any new plan restores
the default iterative method. Local worker selection remains independent
and disabled by default.

## Opt in from C++

Configure with `-DXFEMM_ENABLE_NEWTON_CHOLMOD=ON` and rebuild C++ clients.
Both this option and `XFEMM_ENABLE_TRACE_REPLAY` are off by default.
The latter builds the separate benchmark and does not enable the
live solver. Use SuiteSparse CHOLMOD with AMD and supernodal support,
a suitable BLAS/LAPACK and the development headers. This study used
the system shared library.

**Distribution caveat.** The tested CHOLMOD header identifies the
Supernodal module as GPL-2.0-or-later. The
[fsolver license](../../cfemm/fsolver/LICENCE.txt) is the Aladdin Free
Public License. Review compatibility or obtain appropriate permissions
before distributing linked binaries. The build option is intended for
local experimentation. No CHOLMOD code or enabled binaries are bundled.

With an instanced nonlinear model already installed in an
`AnalysisSession` whose backend is an `FSolverAnalysisBackend`:

```cpp
session.setNativeInstanced(true);
session.setNativeSolver("newton");
backend->setNativeNewtonCholesky(true);
session.prepareMesh();
auto result = session.solve();
```

Call `setNativeNewtonCholesky(false)` to switch back. Only exact Newton
accepts this setting. Hybrid, lagged and reusable GAMG combinations
are rejected. Use the backend's `nativeSolveReport()` to inspect
`newtonSteps[i].direct`. A successful direct step reports one factor
and zero Krylov iterations. The solver does not set process-wide BLAS
thread limits. Set those outside the process, especially for concurrent
optimisation jobs. No new language bindings are required by the default
build or provided by this experiment.

## Reproduction

The timed C++ and runner source is
`b03fef2054ae21e161d2a12fe9c7b7763c4fe8af` on the
[standalone replay](trace-replay.md) branch at
`84b5d7dcb1d812f212c535f364362eddb1adde15`. The additional fresh endpoint check and final report scripts are at
`15153718c8576dfdb84f19536e73f17aa6365b8e`. The two comparisons use
the same [stator-fixed recipe](fixed-motion.md#protocol) and
`stator.json` SHA-256
`e4370c53e86cdd147040233fc5ec9d4c59884b970cde91872b772b1979e8067b`.
It contains the validated 29-point annealed carbon steel curve and
bonded magnets. The 12-pole, 36-slot model has six rotor and 36 stator
tiles. Phase currents are (5, −2.5, −2.5) A. The centre offset is
50 µm in the stator frame. Rotor ovality has 50 µm amplitude and
22.5° phase. Nine absolute positions cover 0–30° in 3.75° steps.

The coarse and dense meshes retain the exact same geometry and triangles
between methods within each resolution. H1 and H2 are on. Template
ordering is used except for the global GAMG control. Both ordinary
PETSc controls use reusable interpolation, relative tolerance 1e−12
and a 4,000 iteration limit. Packed PCG on the reduced equations uses
1e−14. The full nonlinear residual limit is 1e−12. All solves after
coordinate changes start cold. The final repeat at 30° checks rejection
of an invalid move and warm eligibility.

The Release build used GCC 14.2, pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, complex PETSc 3.22.5
on one rank, CHOLMOD 5.3.1 from SuiteSparse 7.10.1 and pthread
OpenBLAS 0.3.29. The shared Xeon Platinum 8573C host had four CPUs
of quota and 16 GiB RAM. Each method ran alone, with one BLAS and
OpenMP thread and one local solver worker. Open MPI emitted container
socket warnings during initialization.

Run from the repository root. The local build supplied the pinned
Tangle checkout via `-DTANGLE_PROVIDER=local -DTANGLE_SOURCE_DIR=...`
and specified `CHOLMOD_INCLUDE_DIR` and `CHOLMOD_LIBRARY`. Set
`TIME_BIN` for GNU time if needed. Adjust the OpenBLAS directory for
your system. Check both BLAS and LAPACK resolution before comparing
times.

```sh
cmake -S cfemm -B build-amd -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON \
  -DXFEMM_ENABLE_NEWTON_CHOLMOD=ON -DXFEMM_ENABLE_TRACE_REPLAY=ON \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build-amd -j3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=/usr/lib/x86_64-linux-gnu/openblas-pthread:${LD_LIBRARY_PATH:-}
ldd cfemm/bin/native_machine_g5_5_test | grep -E 'blas|lapack|cholmod'
for solver in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$solver ctest --test-dir build-amd --output-on-failure \
    -R '^native_(retained_system|static2d|trace_replay_small)$'
done
python3 -B docs/benchmarks/test_native_qualification.py
root=$(mktemp -d)
bash docs/benchmarks/motion_cost.sh "$root/coarse" coarse-amd
python3 -B docs/benchmarks/fixed_motion.py amd "$root/coarse" --coarse
bash docs/benchmarks/motion_cost.sh "$root/dense" amd
python3 -B docs/benchmarks/fixed_motion.py amd "$root/dense"
```

The runner uses isolated processes with a 70-minute timeout and a
5 GiB RSS acceptance limit. It runs AMD, exact packed, template GAMG,
global GAMG and ordinary packed, then reverses the method order. The
report checks input identity, motion, solver settings, steel range,
all logical coordinates, every nodal potential and all physical outputs.
The CSVs contain individual runs. Means are descriptive, with no
confidence interval from two passes.
