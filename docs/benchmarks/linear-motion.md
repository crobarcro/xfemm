# N3 | Linear recovery on distorted machines

[Sliding results](linear-motion.csv) ·
[Ring results](linear-motion-ring.csv) ·
[Redraw errors](linear-motion-redraw.csv) ·
[N2 reuse decisions](motion-reuse.md)

**Both air partitions passed the linear checks.** On the full ring
the recovered principal forces differed from the redraw by at most
0.171%. Ordinary native PETSc had the lowest measured session time at
both offsets. Keep condensation opt-in.

## Controls

Use cold linear field starts throughout. Compare ordinary compressed
assembly, explicit Schur recovery and implicit recovery against a fresh
materialised solve for **each** pair. Use the same instanced reference
mesh, absolute motion and excitation. Retain the ordering and only the
last successful generation of exact local operators. Neither recovery
path changes the production defaults.

The existing G5 harness checks coordinate association, connectivity,
assembled constrained coefficients, RHS, full residuals, nodal A,
element B, H, circuits, energy and coenergy. The J7 magnetic directions
use functions of position. On that machine the existing FPProc check
compares each magnet angle and computes H with its own drive state
instead of using the constant-direction helper. Verify that every
native session stays compressed. Public postprocessing uses temporary
geometry. Check the force-vector difference below 1e-5 N and torque
difference below 1e-5 N m on common triangles.

The explicit path uses packed legacy PCG or PETSc CG/GAMG on the
retained matrix. The implicit path uses [L8](../instanced-mesh-condensation.md#l8-implicit-trace-solve)
matrix-free PCG with its factored trace preconditioner with **both**
backend selections. The backend column identifies the full-system
and explicit solver selection. The implicit solve must apply the
operator and perform private solves without building any explicit
Schur blocks. The recovered full and private relative residual caps
remain 1e-5 and 1e-8.

## Sliding machine

Use the [level-two N2 fixture](motion-reuse.md#rotating-machine).
Start with the dynamic offset (+0.30, −0.15) mm. Rotate the AGE by
13.125°, shorten the collar to 41.25 mm, add the stator-fixed offset
(+0.20, 0) mm at −6.375°, then apply the two-lobed and three-lobed
shapes. Each pose replaces the previous displacement in reference
coordinates. The last position is 0°. Measure force and torque using
the AGE integrals. The case with the shorter collar moves just the
intermediate air row.

The four rotor air quadrants either form separate panels or stay
global. Stator air stays with the stator tiles. The ordinary field
has 3,713 rows. The explicit and implicit plans have the same retained
dimensions and hit counts. The 512 moving air triangles in the global
plan are assembled directly.

| Motion | Panels, 613 rows, builds / hits | Global, 737 rows, builds / hits |
|---|---:|---:|
| Initial | 12 / 0 | 8 / 0 |
| Rigid orbit | 0 / 12 | 0 / 8 |
| Collar only | 4 / 8 | 0 / 8 |
| Mixed, oval or three lobes | 8 / 4 | 4 / 4 |

All 60 pairs passed. The largest full relative residual was 4.03e-11
and the largest private relative residual was 1.48e-13. The peak
absolute differences were 6.64e-14 Wb/m in A, 4.75e-11 T in B,
1.49e-6 A/m in H, 2.60e-14 Wb-turn in linkage, 2.38e-10 N in resultant
force and 6.90e-12 N m in torque.

## Full-ring redraw

Use [J7](static-offset.md) with linear steel (relative permeability
1777), translated magnet origins, mechanical angle 0° and phase
currents (1.25, −0.625, −0.625) A. The 360° welded field has 319,368
nodes and 636,864 triangles. Neither the candidate nor the redraw
carries periodic cuts or a sliding boundary. Start directly at
(+0.10, 0) mm. Change to (0, −0.20) mm to exercise a different
direction, the largest J7 displacement and reuse together. J7 covers
the centre and the opposite signs on the ordinary paths.

For every position generate an independent conventional mesh from the
full drawing. Translate the rotor geometry, shaft hole and labels
before meshing a continuous air annulus. The redraw shares no candidate
triangles or displacement evaluator. Use the same ten J7 gates on
each of the four paths, including the materialised control. These
cover gauge-adjusted A and air B and H at 288 stator-frame probes,
RMS B in 72 coils, linkage by both circuit and signed winding
integrals, energy, coenergy, rotor torque about the stator origin and
both force components. Require positive pull along the displacement.
Retain the existing clearance rejection check after the second pose.

All 24 same-mesh pairs and all **320 independent checks** passed. The
latter count is ten gates × four solutions × two positions × two air
partitions × two backend selections. These are repeated comparisons
at two physical positions. The largest fraction of a gate used was
33.51% for the air fields.

| Offset (mm) | Redraw nodes | Welded Fx / Fy (N) | Redraw Fx / Fy (N) | Welded / redraw torque (mN m) |
|---|---:|---:|---:|---:|
| (+0.10, 0) | 273,838 | +92.5297 / +0.0004 | +92.6859 / −0.0120 | −1.119 / −0.332 |
| (0, −0.20) | 273,785 | −0.0023 / −185.2361 | −0.0366 / −185.5531 | −1.176 / −1.605 |

All candidate paths agree at the displayed precision. The principal
force components differ from the independent mesh by at most 0.171%.
The direction of small transverse forces and the significance of small
torques remain unresolved under [J7 refinement](static-offset.md#redraw-sensitivity).
The worst area ratio was 0.699 and the minimum triangle angle was
29.96°. Each job rejected the later 0.30 mm x displacement for
insufficient collar clearance without losing the ordinary native result.

| Maximum absolute difference | Same triangles vs materialised | Independent redraw |
|---|---:|---:|
| A (Wb/m) | 7.26e-13 | 2.93e-6 |
| B (T) | 1.25e-10 | 0.01737 |
| H (A/m) | 2.66e-5 | 1.382e4 |
| Circuit linkage (Wb-turn) | 4.23e-13 | 1.904e-6 |
| Energy (J) | 9.31e-13 | 0.002006 |
| Coenergy (J) | 3.61e-11 | 0.002162 |
| Force (N) | 3.10e-9 | 0.3171 |
| Torque (N m) | 8.83e-11 | 0.000787 |

The two columns answer different questions. The left compares every
node and element, with force measured as a vector norm. The right
compares common physical probes and integrals, with force measured
by the largest component difference. The peak winding-integral
difference was 1.904e-6 Wb-turn and the maximum coil RMS B difference
was 5.07e-5 T. The largest full relative residual on the welded mesh
was 6.32e-12 and the largest private relative residual was 2.15e-13.
Maximum coefficient and load differences were 1.78e-15 and 1.34e-15
in solver units.

## What changed the cost?

The table reports session seconds for the first / second positions.
The materialised column uses the control paired with ordinary native.
Separate controls for the two recovery paths appear in the ring CSV.

| Backend | Air | Materialised | Ordinary native | Explicit | Implicit |
|---|---|---:|---:|---:|---:|
| Packed PCG | Panels | 39.37 / 51.89 | 34.51 / 36.56 | 64.22 / 29.44 | 37.58 / 29.68 |
| Packed PCG | Global | 34.73 / 30.09 | 27.71 / 24.84 | 51.46 / 33.95 | 30.73 / 16.71 |
| PETSc CG/GAMG | Panels | 21.09 / 14.87 | 9.46 / 8.79 | 149.33 / 134.37 | 30.35 / 24.39 |
| PETSc CG/GAMG | Global | 20.88 / 22.10 | 10.91 / 10.94 | 54.83 / 65.70 | 22.07 / 15.37 |

- Both methods kept 36 stator factors after the move. Panels rebuilt
  42 factors and retained 11,034 rows. Keeping all 34,560 moving air
  triangles global rebuilt six factors and retained 25,254 rows.
  The explicit method also kept 36 Schur blocks.
- The smaller interface required **more** implicit work. With panels,
  656 / 666 applications performed 51,168 / 51,948 local solves. With
  global air, 505 / 525 applications required 21,210 / 22,050 local
  solves. The larger trace preconditioner took longer to set up, but
  each application had fewer interiors to visit.
- On the second panel position, the explicit PETSc retained solve
  alone took 126.07 s. The entire ordinary native call took 8.79 s.
  Reusing exact interiors does little to address this difference.
  With packed PCG the global-air implicit path was faster than its
  matched ordinary control on the second position, slower on the first.

**Keep recovery opt-in.** Ordinary native PETSc was fastest in each
PETSc comparison. For follow-up linear measurements prioritise
implicit recovery with global air on legacy workloads. Keep ordinary
cold and eligible warm controls when starting N4. Changing permeability
can remove the numerical hits measured here.

| Extended job | Seconds | Peak RSS (KiB) |
|---|---:|---:|
| Packed PCG, panels | 846.63 | 2,742,596 |
| Packed PCG, global | 662.27 | 2,713,316 |
| PETSc, panels | 798.70 | 3,486,716 |
| PETSc, global | 518.35 | 3,358,548 |

## How to read the measurements

- `reference_s` and `session_s` are steady wall seconds inside the G5
  solve calls, including snapshot capture. The materialised control
  solves three times per position in a persistent session. The native
  paths each solve once. Exclude motion validation before the call,
  initial meshing, comparisons, FPProc and the independent reference.
  `redraw_mesh_s` and `redraw_s` describe one shared control per offset
  and job. They repeat across matching rows.
- `rows` counts full or retained equations, including prescribed rows.
  `local_s` covers local elimination and contributions to the trace.
  `assembly_s` is retained assembly after contributions. `solve_s`
  times the retained solve, including backend setup. The implicit
  `setup_s` is a subset of that time. Explicit preconditioner setup
  stays inside the backend call. `recovery_s` is back substitution.
  These times do not sum to session time. Zeros in retained-only
  columns on the ordinary path mean inapplicable.
- `ref_R`, `R` and `private_R` are relative residuals on the original
  constrained equations, with the last restricted to private rows.
  `dK` and `dRhs` are maximum absolute differences in solver units.
  `dA`, `dB`, `dH`, `dFlux`, `dE`, `dW`, `dF` and `dT` compare with
  materialised results in Wb/m, T, A/m, Wb-turn, J, J, N and N m.
  `dF` is the norm of the vector difference. In the separate redraw
  CSV the force gate uses the largest component difference. Angles are
  mechanical degrees except `angle_deg`, the minimum triangle angle.
  `ratio` is the smallest area relative to the original triangle.
- The resource limit covers a whole job, including the drawing, all
  four paths, matrix snapshots and temporary postprocessing. Peak RSS
  cannot be assigned to an individual method. Measurements are single
  runs on a shared host. Up to two extended jobs and ordinary regression
  tests ran concurrently. Use these for qualification. An isolated
  performance study would need separate processes, repeated runs and
  equal end-to-end timing boundaries.

## Reproduce

The solver and test source is xfemm
`7c522e4f17bd295919baa18f9ec1fd8d4f15042d`. Use the export script
from this report's revision. Release GCC 14.2, pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, complex PETSc 3.22.5,
one MPI rank, one BLAS thread, Xeon Platinum 8573C with a four-CPU
quota. The [L6 hashes](native-recovery.md#reproduce) identify the
checked-in inputs and G5.8 preparation. No RNFoundry installation
is needed. Use global ordering. The compact problem precision is
1e-11, the ring 1e-12. The CTests request packed storage and set
`PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000`.

From the checkout root with Bash and GNU time and timeout, the
following commands run the motion jobs sequentially and regenerate
the three CSVs. The exporter also checks the pose and path sequences,
the independent gates and the clearance rejection.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build -j2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for b in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$b
  ctest --test-dir build --no-tests=error -V \
    -R '^eccentric_machine_linear_motion$' > "build/compact-$b.log" 2>&1
  for air in panels global; do
    test_name="native_machine_linear_motion_$air"
    name="build/$test_name-$b"
    /usr/bin/time -o "$name.time" -f '%e %M' timeout --kill-after=30s 70m \
      ctest --test-dir build --no-tests=error -V \
        -R "^${test_name}$" > "$name.log" 2>&1
    read -r seconds kib < "$name.time"
    test "$kib" -lt 5242880
  done
done
python3 docs/benchmarks/linear_motion.py build
```

### Targeted regressions

The related CTests passed on pinned Tangle with legacy (41/41) and
PETSc (41/41) and on Triangle with legacy and PETSc disabled (40/40).
The selection includes the native machine, ordering and multigrid,
warm-start, circuit, retained and implicit tests. It excludes extended
machine jobs, which are reported separately above. The MPI runtime
printed socket warnings in the sandbox. Single-rank PETSc completed
without a backend change.

```bash
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
filter='^(eccentric_machine.*|analysis_session.*|native_.*|instanced_linear_.*|fpproc_inmemory_circuit|.*template_ordering.*)$'
for b in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$b ctest --test-dir build --no-tests=error \
    -LE extended-machine -j1 -R "$filter" --output-on-failure
done
# Use a separate checkout for Triangle. The build places binaries in cfemm/bin.
cmake -S cfemm -B build-triangle -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=OFF -DXFEMM_MESHER_BACKEND=Triangle
cmake --build build-triangle -j2
XFEMM_SOLVER_BACKEND=legacy ctest --test-dir build-triangle --no-tests=error \
  -LE extended-machine -j1 -R "$filter" --output-on-failure
```
