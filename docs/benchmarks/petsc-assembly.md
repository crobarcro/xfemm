# PETSc air-gap assembly on the moving full ring

**Follow-up.** The [packed boundary study](packed-boundary.md)
repeated this comparison after accelerating endpoint elimination on
the packed paths. Serial and paired exact Newton then beat the
ordinary PETSc controls in both orders. The figures below isolate
the earlier PETSc change.

**Reserving sparse storage for the air-gap stencil cut assembly time
by 82–87% and nine-position elapsed time by 23–44%.** Peak RSS also
fell. For this workload, ordinary PETSc with GAMG is now a better
starting point than serial exact Newton when elapsed time matters most.
Packed PCG still uses the least memory.

[Issue #155](https://github.com/crobarcro/xfemm/issues/155) ·
[Process summaries](petsc-assembly-summary.csv) ·
[Per-position results and errors](petsc-assembly.csv) ·
[Original comparison](fixed-motion.md)

## Paired measurements

Each cell gives run 1 / reverse order. Seconds are summed over nine
positions. Solve includes assembly and linear work. Total includes
preparation, motion and postprocessing. RSS is the peak of a single
isolated process. The last column is a separate diagnostic with **zero
linear iterations**.

| Native path | Assembly s | Solve s | Total s | RSS MiB | Repeat assembly s |
|---|---:|---:|---:|---:|---:|
| Template GAMG before | 144.71 / 159.63 | 371.56 / 405.61 | 400.55 / 435.32 | 706.8 / 706.6 | 14.67 / 14.46 |
| Template GAMG after | 25.22 / 28.28 | 274.81 / 305.63 | 304.20 / 337.00 | 674.4 / 676.7 | 0.46 / 0.45 |
| Global GAMG before | 157.53 / 189.80 | 394.09 / 456.88 | 423.69 / 495.51 | 754.2 / 754.4 | 16.16 / 14.10 |
| Global GAMG after | 26.03 / 24.41 | 274.84 / 249.55 | 304.40 / 277.56 | 674.1 / 676.0 | 0.44 / 0.51 |
| Ordinary packed PCG | 89.15 / 85.63 | 664.06 / 639.75 | 693.17 / 668.40 | 444.3 / 444.5 | 1.16 / 1.10 |
| Serial exact tiles | 97.50 / 87.65 | 331.05 / 300.13 | 361.49 / 329.00 | 611.8 / 611.8 | 1.24 / 1.18 |
| Paired exact tiles (O2) | 93.95 / 83.01 | 275.25 / 237.90 | 305.46 / 266.05 | 607.3 / 607.3 | 1.26 / 1.27 |

Template saved 96.35 / 98.32 s overall and global saved 119.28 /
217.95 s. The largest elapsed change includes a 41.57 s drop in
global linear time despite unchanged iteration counts. In both template
runs the linear phase got slower. Treat the assembly measurement as
the direct evidence. The wall-time range includes host variability.
The drop in peak memory is consistent with avoiding large allocation
peaks, but RSS includes the entire solver and postprocessor.

### Testing the cause

| PETSc path | AGE s | Volume s | Prescribed s | Begin + end s | Equation residual s |
|---|---:|---:|---:|---:|---:|
| Template before | 121.434 / 134.751 | 22.31 / 23.97 | 0.86 / 0.80 | 0.227 / 0.158 | 0.243 / 0.235 |
| Template after | 0.310 / 0.330 | 23.98 / 26.89 | 0.81 / 0.93 | 0.176 / 0.198 | 0.242 / 0.284 |
| Global before | 132.148 / 160.725 | 24.42 / 28.02 | 0.82 / 0.90 | 0.151 / 0.174 | 0.254 / 0.338 |
| Global after | 0.345 / 0.304 | 24.74 / 23.23 | 0.82 / 0.76 | 0.156 / 0.149 | 0.255 / 0.239 |

Every PETSc sweep made 56,880 prescribed-value calls and 56,959
explicit matrix finalisations over 79 assemblies. All finalisations
together cost under 0.23 s. The welded full ring has no periodic
pairs. The periodic timer measures an empty loop here. The change
removed **all 12,960 matrix reallocations per sweep** and all 1,440
on the repeat. The repeat alone shows why improving the preconditioner
could never have removed this cost.

### Consequences for condensation and further work

- **Serial exact.** Against the best ordinary cumulative time it
  took 18.8% / 18.5% longer and never broke even within nine poses.
  Its peak was about 63–64 MiB lower. The earlier 18.6% / 13.4%
  savings were measured against the old allocation policy.
- **Two workers.** Against freshly timed serial exact, O2 saved
  15.5% / 19.1%. Local wall time fell from 126.95 / 115.40 to
  79.09 / 62.47 s. Against the best ordinary total O2 took 0.4%
  longer / 4.1% less. The first sustained cumulative lead was absent
  in run 1 and at pose 6 in run 2. Only run 2 passed the
  [joint target](fixed-motion.md#decision-and-stop-conditions).
  Keep O2 experimental. No part of the PETSc saving is parallel speedup.
- **Next measurements.** The linear phase now takes 223–275 s of
  the PETSc sweep. Separate GAMG setup and applications before tuning
  further. On packed paths the prescribed interval alone takes 73–86 s.
  It includes source scans and endpoint handling. Profile
  `CBigLinProb::SetValue`, which searches a bandwidth range for each
  call, before considering a sparse traversal. Validate duplicate and
  nonzero boundary values, RHS shifts, symmetry and signed constraints
  separately. No packed optimisation was made here.

### Equivalence

All 126 position solves and 14 repeats passed the [existing checks](fixed-motion.md#protocol).
All 40 matched PETSc before/after pairs produced byte-identical x, y
and nodal potential arrays. The printed loads, circuit values, peak
fields, iteration counts and residuals were identical within each
pair. The template and global cases respectively made 4,045 and 3,879
linear iterations per sweep. Packed PCG made 86,616 and both exact
paths made 14,881. Paired and serial exact fields also matched bitwise.

Across the ordinary-control and reverse-run comparisons, maximum
absolute differences were below 8.49e−14 in nodal potential, 3.03e−11 N
in either force component, 7.74e−13 N m in torque and 1.32e−14 Wb-turn
in linkage. Current and voltage differences were zero. The largest
nonlinear residual was below 8.29e−14. Full, private and trace residuals
were below 3.37e−11, 3.11e−11 and 2.33e−11 respectively. These are
same-mesh checks. They do not establish physical accuracy for a new
material, a different resolution or an independent redraw.

## What changed

The old sequential AIJ allocation allowed 16 entries per row. That
usually covers a volume row. Each air-gap element (AGE) couples five
nodes on each side. Overlapping windows on a regular ring can reach
nine columns on each side of a row before volume assembly starts.
Growing short rows repeatedly can move a large sparse storage array.
Each changed geometry, and even the final seeded repeat, creates a new
matrix. Within a solve, Newton updates reuse its structure.

The native planar PETSc path now reserves up to 16 + 18 slots for the
rows named by either the reusable rings or fixed quadrature. It maps
them through the actual permutation. Other rows keep their usual
allowance. The hints are temporary and capped by dimension. They add
no entries to the graph. Irregular stencils and periodic row unions can
still grow. There is no adjacency rebuild or new persistent mesh cache.
The materialised solver and solver defaults are unchanged.

The proposed batching of prescribed values would have changed a
sensitive part of the solver for very little gain here. Each call
reads a finalised symmetric row, shifts neighbouring right-hand sides
and sets the prescribed row. That order, the diagonal, and subsequent
periodic and antiperiodic transformations all stay intact. The compact
asymmetric full-ring CTest compares the constrained matrix and fields
with the materialised solve under two excitations and both orderings.
Before the fix the first solve reported 144 reallocations. It now
requires a positive finalisation count and zero reallocations.

## Protocol and timing boundaries

Use the [fixed-motion workload, material checks and input hashes](fixed-motion.md#protocol).
All paths use the same 240,906 nodes, 478,500 triangles, annealed
steel, bonded magnets, (5, −2.5, −2.5) A, 50 µm stator-fixed offset
and 50 µm rotor ovality. There is no matched untiled redraw for this
motion. The control for each PETSc ordering is the same native solver
with profiling alone. Both use H1, H2 and reusable GAMG interpolation,
one rank, relative tolerance 1e−12 and a 4,000 iteration ceiling.

The runner executes template before/after, global before/after,
serial exact, paired exact and ordinary packed, then reverses the
entire sequence. Each isolated process has a 70 minute timeout and a
5 GiB RSS acceptance limit. The cumulative total charges setup once,
then edits, validation, solution including ordering, and postprocessing
at all nine cold positions from 0° to 30° in 3.75° steps. Peak RSS
and process time also include exports, a rejected move and a seeded
repeat at 30°. These diagnostics are outside the nine-position total.
Two orders on a shared VM give a check on variability.

- AGE, volume, prescribed and periodic clocks are consecutive sections
  within assembly. Assembly also covers setup such as clearing the
  system. The prescribed interval includes finding the constraints.
- MatAssemblyBegin and MatAssemblyEnd are nested in operations that
  request a flush. Count one explicit pair per matrix, excluding
  PETSc internals such as GAMG setup. Do not add these times again.
  MatInfo.mallocs counts main-matrix growth during insertion, separate
  from the initial reservation and unrelated process allocations.
- The residual clock covers native relative equation checks outside
  assembly, including any flush there. It excludes KSP's internal
  convergence tests. Zero PETSc counters on packed paths are inapplicable.

## Reproduce

Use a clean checkout at `bf1b69f6ae900430d29468f3a82968b8c4cc9132`
or this documentation revision. The instrumented baseline is master
`0d13e4df086673391684d9cc66f4ccbcf40c8d28` plus the two profiling
commits through `ea9a3e52fbcfb005ba703164ebffc187853a66b7`.
Production changes are in `045bbe15456011a409aa4c062ea526da37326be6`.
Build in separate worktrees because both executables go in cfemm/bin.
Rebuild C++ clients for the extended reports and backend interface.

```bash
set -eu
scratch=$(mktemp -d)
git worktree add --detach "$scratch/control" ea9a3e52fbcfb005ba703164ebffc187853a66b7
for src in "$scratch/control" "$PWD"; do
  cmake -S "$src/cfemm" -B "$src/build-155" -DCMAKE_BUILD_TYPE=Release \
    -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle
  cmake --build "$src/build-155" -j2 --target native_machine_g5_5_test
done
cmake --build build-155 -j2 --target tiled_model_airgap_test petsc_sparse_preallocation_test
ctest --test-dir build-155 --output-on-failure --no-tests=error \
  -R '^(native_petsc_age_preallocation|petsc_sparse_preallocation)$'
python3 -B docs/benchmarks/test_native_qualification.py
bash docs/benchmarks/motion_cost.sh build-155/bank assembly \
  "$scratch/control/cfemm/bin/native_machine_g5_5_test"
python3 -B docs/benchmarks/fixed_motion.py assembly build-155/bank
```

Allow about 0.81 GB for raw arrays. Set `TIME_BIN` to the path of GNU
time if needed. The local Release build used GCC 14.2, complex PETSc
3.22.5, pinned Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`
from a local checkout, a Xeon Platinum 8573C with four CPUs of quota
and 16 GiB memory. Open MPI printed container socket warnings. PETSc
ran on the requested backend.
