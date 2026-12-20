# N6 | Warm nonlinear sweeps on the oval 12-pole ring

[Series totals](motion-cost-summary.csv) · [Points and errors](motion-cost.csv) ·
[Runner](motion_cost.sh) · [Checks](motion_cost.py) ·
[Session options](../native-session-options.md)

**Packed exact tiles were fastest in both three-position sweeps.**
They took 119.33 and 108.92 s including setup, saving 19.9% and
22.7% against ordinary PETSc GAMG and 48.7% and 51.2% against
ordinary packed PCG. The measured crossover was **one position**
in both orders. The first win over GAMG was only 1.44 s in run 1.
The 29.59 and 32.01 s leads after three positions provide stronger
evidence. Peak RSS was about 55 MiB above ordinary packed and
95 MiB below GAMG.

Try `setNativeSolver("newton")` with packed PCG, template ordering
and warm starts for this repeated full-ring workload. Keep the
ordinary default. The agreement is numerical. Steel exceeds its
tabulated range and the geometry stays fixed in rotor coordinates.

## Scope of the evidence

| Workload | Qualified comparison | Recommendation |
|---|---|---|
| Ordinary planar machine | Materialised and native G5, independent winding, force and redraw checks | Keep the existing default. Enable native mode and eligible warm starts explicitly. |
| Linear, distorted ring | [N3](linear-motion.md) checked explicit and implicit recovery with panels and global air against ordinary and materialised fields, then an independent linear redraw at two offsets | Start with ordinary native PETSc where available. N3 session timings include verification. |
| Nonlinear sector | [M7](native-newton-qualification.md) compared exact, hybrid and lagged methods with packed and PETSc cold and warm controls | Ordinary won both schedules. |
| Nonlinear sliding annulus | [N4](nonlinear-motion.md) checked exact panels and global air, hybrid global air and lagged panels, asymmetric currents, saturation, rejected moves and a separate redraw | Use ordinary for the compact sequence. Retain the others as opt-in methods. |
| Nonlinear 12-pole ring | N4 compared ordinary and exact tiles against fresh sessions. N6 compares the costs of warm ordinary packed, ordinary PETSc and packed exact tiles | Try packed exact tiles for this sweep. Prefer ordinary packed if minimising peak memory. |

The [N5 method and partition table](../native-session-options.md#choose-a-method)
describes the C++, Python, MATLAB and Octave selectors. The compact
interface fixture exercises the public contract. The cost experiment
uses the C++ session on the full ring. It gives no timing for scripting
overhead, hybrid or lagged ring solves, PETSc trace solves, global
ordering, reusable GAMG interpolation, H1/H2, or changing mesh coordinates.
The [N4 PETSc trace](nonlinear-motion.md#extended-12-pole-ring) was
slower than its ordinary control.

## Experiment

Start each process with the same checked-in tiled JSON. Set precision
to 1e−12 as in N4. Mesh both templates from scratch with pinned Tangle.
Retain all 240,906 nodes, 478,500 triangles and independent fields in
six rotor and 36 stator tiles. Magnetisation functions use the moving
rotor origin. Set template ordering, native mode and warm starts on
all paths. Use the N4 backend settings. Keep the ordinary full
equations on packed PCG and PETSc CG/GAMG. Use the N5 `newton` selector
on packed PCG with one owner per tile and 6,120 retained rows.

1. Drive phases 1, 2 and 3 at (5, −2.5, −2.5) A. Use the N4 dynamic
   x offset of +0.05 mm and a two-lobed radial displacement of 0.05 mm
   at phase 22.5°. Displace through radius 56.501 mm and taper to zero
   1 µm inside the inner AGE trace. Apply each absolute pose to
   `ID: 2 - gap`.
2. Start cold at 5.25°. Turn to 5.50° and 5.75° mechanical. Both
   offset and ovality are fixed to the rotor. The coupling changes
   while the drawn coordinates stay fixed. The two later solves must
   use the previous field. A stator-fixed eccentricity that changes
   drawn coordinates would clear the seed.
3. Attempt +3 mm at 25°. Require a clearance failure with unchanged
   view, angles, field availability, forces, torque and linkage.
   Repeat the last valid solve unedited. Require one assembly, no
   linear work, no new factors and a bitwise unchanged nodal field.
   Exclude these two operations from all crossover calculations.

Run exact, GAMG, packed, then packed, GAMG, exact. Each series runs
alone in a new process. Add setup once to cumulative elapsed times,
including the pose edit, session solve, recovery and FPProc at every
position. Compare against the faster **cumulative** ordinary cost at
each length, keeping each run separate. The crossover is the first
strict win sustained through the last measured position. A tie breaks
a lead. Two warm moves and two repetitions measure sensitivity to run
order, with too few samples for general timing predictions.

## Measured costs

Times are seconds. The first three columns of numbers are cumulative
and include setup. The median and range describe individual warm
moves. The last two columns are outside the sweep.

| Path and run | 1 pose | 2 poses | 3 poses | Warm median (range) | Peak MiB | Repeat s | Reject and check s |
|---|---:|---:|---:|---:|---:|---:|---:|
| Packed 1 | 136.78 | 184.81 | 232.40 | 47.81 (47.59–48.03) | 527.0 | 2.86 | 1.37 |
| GAMG 1 | 69.84 | 107.29 | 148.92 | 39.54 (37.45–41.63) | 677.7 | 16.66 | 1.57 |
| Exact 1 | 68.40 | 93.92 | 119.33 | 25.47 (25.41–25.53) | 582.5 | 2.96 | 1.56 |
| Packed 2 | 125.73 | 173.17 | 223.10 | 48.68 (47.44–49.93) | 527.2 | 2.99 | 1.42 |
| GAMG 2 | 71.05 | 104.75 | 140.93 | 34.94 (33.70–36.19) | 678.0 | 16.53 | 1.42 |
| Exact 2 | 60.56 | 84.42 | 108.92 | 24.18 (23.86–24.51) | 582.7 | 3.53 | 1.57 |

Every solver used 13, 6 and 6 assemblies, including the final
equilibrium check at each point. There were no retries or solver
mesh materialisations. Each process built one ordering and two
views (reference and displaced). The reported compressed storage
was 2,257,270 bytes. Setup including the initial mesh took 0.09–0.11 s.

| Three poses | Linear iterations | Assembly s, runs 1 / 2 | Linear work s | FPProc s |
|---|---:|---:|---:|---:|
| Ordinary packed | 28,174 | 29.22 / 28.97 | 194.37 / 185.47 | 6.65 / 6.59 |
| Ordinary GAMG | 1,486 | 53.64 / 46.05 | 86.02 / 86.30 | 7.21 / 6.61 |
| Exact packed | 4,885 | 31.73 / 28.82 | 78.58 / 71.42 | 6.43 / 6.22 |

Exact elimination saved most of its time against ordinary packed
inside the linear solve. Against PETSc, the assembly difference
alone accounted for 21.91 and 17.23 s of the lead. Even the PETSc
repeat with zero iterations spent most of its time in assembly.
Iteration counts alone would favour GAMG and miss both effects.

Each exact sweep built 42 symbolic patterns and hit them 882 times.
The 22 Newton steps still needed 924 numerical factorisations,
924 Schur blocks and 924 local loads. There were zero numeric hits.
Local work took 45.12 / 40.67 s, including 25.61 / 23.24 s in
factorisation. Trace assembly took 1.50 / 1.20 s, trace solution
28.50 / 26.57 s and recovery 0.43 / 0.38 s.

**Before further solver development**, repeat this measurement on
a longer application sweep within a validated B-H range. Include
ordinary GAMG with interpolation reuse and H1/H2 where applicable.
Profile the first warm assembly. Its cost could change the ranking.
If local elimination still dominates, O2 could test parallel local
work against serial exact tiles and the fastest ordinary control.
Stop if the end-to-end advantage disappears or peak memory exceeds
the workload budget. The measured recovery time provides little
incentive to store a dense recovery operator.

## Numerical checks and limits

Reuse the [N4 gates](nonlinear-motion.md#gates-and-csv-columns).
Before timing comparisons, require identical ordered coordinates
and compare every recovered A against both ordinary fields with no
gauge adjustment. Require distinct fields at successive angles.
Compare both signed force components, signed torque about the gap centre,
all three flux linkages and voltage drops. FPProc checks actual complex
currents against the requests within 1e−12 A. Also compare the first
loads and linkages with the archived N4 fresh oval control. No test
compares different remeshes node by node.

All 18 position solves and six unchanged repeats passed. Each
variant reproduced its exported coordinates and nodal A bit for bit
between run orders. Across the paired comparisons, the largest
absolute discrepancies were 1.26e−12 Wb/m in A, 3.60e−14 Wb-turn
in linkage, zero in voltage, 5.77e−11 N in Fx, 5.10e−11 N in Fy
and 1.80e−12 N m in torque. Final equilibrium residuals stayed
below 7.22e−14. Full, trace and private step residuals stayed
below 2.50e−10, 2.07e−10 and 2.23e−10 respectively.

| Mechanical angle | Fx (N) | Fy (N) | Torque (N m) |
|---|---:|---:|---:|
| 5.25° | +46.39524813 | +4.55694378 | +0.09050275 |
| 5.50° | +46.37131624 | +4.74943371 | +0.20214739 |
| 5.75° | +46.33728202 | +4.94726566 | +0.32058480 |

Peak steel fields ranged from 2.888 to 2.898 T.

The original 1117 Steel data stop at 2.46 T. This full ring exercises
the code's extrapolation and qualifies numerical consistency only.
The compact N4 redraw provides nonlinear physical evidence. The
independent 12-pole N3 redraw is linear. Neither validates extrapolated
steel or constitutes a new nonlinear redraw for these angles.

### Reading the CSVs

- `setup_s` includes file reading, model and template meshing
  (`mesh_s`), session creation, solver and partition selection, mesh
  preparation and current edits. It is charged on row 0 only.
  `point_s` includes `edit_s` (including displacement validation),
  `solve_s` and `post_s` (including `expand_s` for opening FPProc).
  `order_s` records the single ordering build. Nested timers must
  never be added to their parents.
- `assembly_s` and `linear_s` are inside the session solve.
  Local work (`local_s`) includes `factor_s`, Schur formation and
  load work. Initial symbolic discovery and numerical elimination
  share one pass. `symbolic_builds` and `symbolic` distinguish
  discoveries and hits. `factors` and `hits` count numeric builds
  and hits. `schur` and `loads` count local rebuilds. Trace assembly,
  trace solution and private recovery have separate timers.
  Equation checks are included in the solve. Their cost and the
  symbolic part of the first factorisation are not separately timed.
- `residual` is final nonlinear equilibrium. `full_R`, `private_R`
  and `trace_R` are worst recovered step residuals. Zero placeholders
  denote inapplicable work on ordinary or repeat rows. The phase
  names and currents are the checked drive schedule. `max_current`
  compares these requests. The actual current check runs in C++.
  Errors are maxima against both ordinary paths within a run.
- `first_s` excludes setup. `total_s` includes it. The last row's
  `cumulative_s` stays flat. `reject_check_s` includes re-opening
  FPProc and checking the last valid result. `process_s` and
  `peak_KiB` cover the entire process, including the rejected edit,
  repeat and binary field export. `stored_bytes` is the session's
  compressed mesh estimate. FPProc uses temporary expanded geometry.
  `materializations` counts solver mesh expansions only.

## CI and reproduction

Routine [PR checks](../../.github/workflows/cmake.yml) run the compact
session, motion, circuit and solver tests plus the Python benchmark
unit tests. They have no speed requirement. The optional
[Extended machine validation](../../.github/workflows/extended-machine-validation.yml)
`motion-cost` selection runs the six sweeps serially on one runner,
with a 135-minute job timeout. Each process has a 70-minute timeout
and a post-run peak RSS gate below 5 GiB. The workflow retains
logs, fields, resource records and any partial output for 14 days.
The existing N3 and N4 extended CTests remain separate.

Benchmark executable and runner at
`b62ea478b77a653504f2e8b644484d33a32e725a` on N5
`daaf49f2f38fba5aa03f20d67c52c72e24e18167`. Use the checker from
this report. Input `mfemm/testing/radial_machine/data/radial_machine_tiled.json`
SHA-256 `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
No RNFoundry installation needed. Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, GCC 14.2 Release
(`-O3 -DNDEBUG`), complex PETSc 3.22.5, one MPI rank, one BLAS
and OpenMP thread. Xeon Platinum 8573C, four CPU quota, 16 GiB
container. Use Bash, GNU time and timeout, Python with NumPy and SciPy.
The runner selects packed storage and sets
`PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000"`.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle
cmake --build build -j2 --target native_machine_g5_5_test \
  eccentric_machine_test analysis_session_options_test
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -j1 --no-tests=error \
    -R '^(analysis_session_options|eccentric_machine_(linear|nonlinear)_motion)$' \
    --output-on-failure
done
python3 -B docs/benchmarks/test_native_qualification.py
bash docs/benchmarks/motion_cost.sh build/motion
python3 -B docs/benchmarks/motion_cost.py build/motion build/motion
```

### Validation record

- The initial [compact CI](https://github.com/crobarcro/xfemm/actions/runs/50677870312)
  passed all 121 enabled CTests on each of Tangle and Triangle. Five
  existing file checks were disabled in each build. The MATLAB R2024b
  motion case passed independently of Octave.
- The Python test initially failed on the Ubuntu 26.04 runner.
  The N5 compact reference had 17,216 nodes. The Python build generated
  17,188 and returned +0.92256466 N in x, a difference of 0.000537 N.
  A [separate ordinary solve](https://github.com/crobarcro/xfemm/actions/runs/50678412057/job/156378216959)
  on those triangles gave the same signed loads as recovery.
  The test keeps the 1e−5 absolute check against the corresponding
  ordinary reference for each layout. An unrecognised node count
  requires inspection. Python and MEX also check A and all three
  loads directly against the ordinary solver on the same mesh.
- [Python](https://github.com/crobarcro/xfemm/actions/runs/50678840937/job/156379569189)
  passed 22 interface tests and 10 benchmark checks. The strengthened
  [MATLAB legacy](https://github.com/crobarcro/xfemm/actions/runs/50678412057/job/156378216856),
  [MATLAB PETSc](https://github.com/crobarcro/xfemm/actions/runs/50678412057/job/156378216809)
  and [Octave](https://github.com/crobarcro/xfemm/actions/runs/50678412057/job/156378216839)
  jobs passed. Both MEX runtimes measured 17,216 nodes with both
  backends and reproduced the N5 signed loads.
- After the serial cost study, the three compact CTests above and
  both Python motion tests passed locally on legacy and PETSc.
  Reprocessing the exports regenerated both CSVs byte for byte.
  Negative checks on copies of the first run rejected modified
  backend labels, seeds, symbolic counts, repeats, angles, residuals,
  fluxes, coordinates, fields and resource records.
- The full cost runs used the local Release build. MPI emitted
  socket warnings in the container. The one-rank PETSc processes
  completed on the selected backend. No speed threshold applies.
