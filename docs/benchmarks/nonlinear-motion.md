# N4 | Nonlinear recovery on eccentric and oval machines

[Sliding results](nonlinear-motion.csv) ·
[Independent redraws](nonlinear-motion-redraw.csv) ·
[12-pole results](nonlinear-motion-ring.csv) ·
[Exporter](nonlinear_motion.py)

**Use ordinary native solves with eligible warm starts as the control
for N5.** Both exact air partitions, hybrid elimination and lagged PCG
passed the compact motion sequence. None beat ordinary native time on
that sequence. Most of the reduction in Newton work came from accepting
the unchanged field after a rejected move.

## Sliding machine

Use the [K6](eccentric-machine.md) complete annulus at level 2 with
3,713 nodes and global ordering. The four rotor and four stator
quadrants have independent field DOFs away from welds. Keep all
eight signed 80-turn regions. Put the first stator quadrant on its
own circuit and apply 70 A to the field and 42 A to the armature.
Use the K6 nonlinear steel curve on both sides. A pilot with 80 A,
48 A and a reversed −24 A slot reached 3.93 T, beyond the table.
The selected sequence requires every sliding solution to exceed
1.5 T somewhere in the iron and stay at or below 2 T everywhere.
Observed peaks were 1.539–1.923 T.

Apply these absolute positions in order. Dimensions are mm. Keep
previous settings except where specified. The dynamic centre offset
is in the rotor frame, the static offset in the stator frame.

| Point | Change | Warm seed |
|---|---|---|
| initial | Dynamic (+0.30, −0.15), 0°, collar ends at 41.5, slot 42 A | No |
| rigid | Turn to 13.125° at the sliding band | Yes |
| collar | Move the fixed end of the collar to 41.25 | No |
| mixed | Add static (+0.20, 0), turn to −6.375° | No |
| asymmetric | Reduce the slot to 37 A | Yes |
| oval | Add radial cosine of amplitude 0.12, order 2, phase 0° | No |
| repeat | Reject a clearance violation and repeat the oval point | Yes |
| lobed | Order 3, phase 17°, turn to 0° | No |

At every point build a new ordinary native session from the reference
mesh. Compare each persistent solve with this cold control. The
`-cold` runs clear the seed between points and re-enable residual
checking. The `-warm` runs let the session decide and assert each
decision. An AGE-only turn can seed the solve. Changes to nodal geometry
must discard the old field. Each persistent path builds one ordering,
never materialises the mesh and converges on the first attempt.

After solving the oval point, try a 3 mm dynamic x offset at 25°.
Require a clearance error, the same logical view and band angles,
and a still-readable solved document. Reopening FPProc must give
identical force components, torque and all three linkages. The next
eligible solve must accept the old field in one assembly. Its full
field is checked again against a fresh session.

### Work and accuracy

Each cell in the two timing columns sums eight calls in seconds,
**cold / warm**. Counts for both backends agree on 69 / 57 assemblies.
The asymmetric drive took 10 / 7 assemblies, the repeat 10 / 1 and
the rigid turn 7 / 7. For the rigid turn the ordinary packed iteration
count fell from 1,204 to 1,001 and PETSc from 295 to 242.

| Method | Rows | Packed s | PETSc s | Warm local builds / hits |
|---|---:|---:|---:|---:|
| Ordinary | 3,713 | 1.04 / 0.85 | 2.64 / 2.22 | – |
| Exact, panels | 613 | 1.37 / 1.16 | 3.36 / 2.60 | 588 / 0 |
| Exact, global air | 737 | 1.41 / 1.17 | 5.87 / 3.85 | 392 / 0 |
| Hybrid, global air | 2,721 | 4.24 / 3.51 | 5.69 / 4.69 | 56 / 336 |
| Lagged, panels | 3,713 | 5.82 / 3.28 | 3.43 / 2.74 | 91 preconditioner blocks |

- Panels split four rotor-side air regions from the solids, giving
  12 owners. Global air leaves those elements in the trace and has
  eight owners. Stator air stays with the stator in both. Each exact
  update refactors all owners. Warm runs had 552 and 360 symbolic
  hits respectively. A symbolic hit gives no permission to reuse
  a numerical factor under changing permeability.
- Hybrid keeps all nodes touching nonlinear elements global. It
  reuses linear factors and Schur contributions within a solve and
  rebuilds loads every update. The smaller factor count came with
  a larger trace. Warm back substitution alone took under 0.01 s
  across the eight points on each exact and hybrid path.
- Lagged uses the M6 full-field PCG with a block preconditioner in
  both columns. The selected backend provides the assembled system.
  There are 12 local blocks plus one trace block per setup. A
  converged repeat needs none.

| Largest error against fresh native | Packed | PETSc |
|---|---:|---:|
| Nodal A (Wb/m) | 1.51e−15 | 1.70e−15 |
| Linkage (Wb-turn) | 9.62e−15 | 1.06e−14 |
| Voltage (V) | 0 | 0 |
| Fx (N) | 3.79e−12 | 4.07e−12 |
| Fy (N) | 3.77e−12 | 2.42e−12 |
| Torque (N m) | 1.08e−13 | 1.17e−13 |
| Full step relative residual | 3.24e−12 | 1.95e−8 |
| Private relative residual | 9.69e−13 | 9.64e−13 |
| Final nonlinear relative residual | 1.54e−13 | 1.52e−13 |

### Independent controls

At each point the G5 circuit and energy harness compares separately
created materialised and native sessions with their standard stopping
rule and K6 residual allowance of 0.02. Their reported B and H
differences were zero. Comparing the materialised field with the
residual-checked fresh field gave at most 4.41e−12 Wb/m in A.

The physical control draws a complete disk from the radii, shape and
stator-frame centre, with 160 angular columns, conforming air and no
AGE. Compare its weighted stress on the rotor iron and windings with
the fresh sliding solution's AGE integrals. Independently integrate
the signed windings as well as evaluating FPProc linkage. Across both
backends the largest discrepancies were 0.0424 N in Fx, 0.0258 N in
Fy, 0.00264 N m in torque, 0.0653% in coenergy and 0.000122 Wb-turn
in linkage. These discretisation differences exceed the differences
between solver paths on identical triangles.

Keep the K6 limits of 0.1 N plus 15% of the larger absolute reference
force component, 0.02 N m plus 15% of absolute torque, 3% relative
coenergy and 2e−6 Wb-turn plus 5% of each absolute reference linkage.
The independent comparison uses the fresh control. Each candidate
separately has to match that control on the sliding mesh.

## Extended 12-pole ring

Use the checked-in 36-slot machine at its original resolution, with
240,906 nodes, template ordering and the original 1117 Steel curve.
Keep all six rotor and 36 stator instances, signed circuits, the
circular sliding band and rotor-centred magnetisation functions.
Use one exact Newton owner per instance. Compare persistent ordinary
and exact solves against a new cold ordinary session at each point.
All sessions start from the same undeformed compressed mesh.

At 5.25° apply a 0.05 mm dynamic x offset with currents (5, −2.5,
−2.5) A. Add 0.05 mm ovality at phase 22.5°. Try the invalid movement
and solve again without editing either persistent session. Finally
switch to (−1.25, 0.5, 0.25) A with the same oval geometry. Only the
repeat and current change are eligible to use the previous solution.

| Four points | Assemblies | Iterations | Factor builds | Symbolic hits | Session s |
|---|---:|---:|---:|---:|---:|
| Packed fresh | 51 | 62,997 | – | – | 569.69 |
| Packed ordinary warm | 34 | 40,073 | – | – | 354.67 |
| Packed exact warm | 34 | 6,504 | 1,260 | 1,218 | 153.74 |
| PETSc fresh | 51 | 3,290 | – | – | 323.26 |
| PETSc ordinary warm | 34 | 2,102 | – | – | 261.61 |
| PETSc exact warm | 36 | 5,876 | 1,344 | 1,302 | 648.94 |

The cold control used 13 assemblies for the repeat and 12 for the
asymmetric point. All four persistent paths used one and seven
respectively, with no retries. The exact PETSc offset needed 15
assemblies against 13 for ordinary PETSc. No numerical factors were
reused. Exact local factorisation and recovery took 34.33 and 0.61 s
with packed PCG, 41.10 and 0.79 s with PETSc.

The **6,120-row exact trace** cut packed session time by 57% but
increased PETSc time by a factor of 2.48. The PETSc trace took more
Krylov iterations than its ordinary control despite a 97.5% smaller
system. Prioritise an isolated comparison of packed exact recovery
against warm ordinary packed and PETSc solvers in N6. Reverse the run
order, charge setup and time several non-repeated positions before
drawing a break-even conclusion.

The largest differences against fresh were 6.15e−13 Wb/m in A,
2.53e−14 Wb-turn in linkage, zero in voltage, 4.34e−11 N in Fx,
3.75e−11 N in Fy and 1.91e−12 N m in torque. Maximum full and
private step residuals were below 1.52e−10 and 1.41e−10 respectively.
Final relative residuals stayed below 7.59e−14. Peak steel fields
ranged from 2.883 to 2.891 T.

| Extended CTest | Elapsed s | Peak RSS (KiB) |
|---|---:|---:|
| Packed PCG | 1,130.89 | 790,792 |
| PETSc | 1,287.57 | 1,179,084 |

This ring tests numerical consistency. The steel data end at 2.46 T.
Above that point `CMMaterialProp::GetH` extrapolates with the terminal
slope. Do not use these peaks to validate material behaviour. The
independent nonlinear redraw is the compact full annulus. The
[N3 independent 12-pole redraw](linear-motion.md) was linear.

## Gates and CSV columns

Use the [M7](native-newton-qualification.md) step limits of 1e−5 for
the full and trace or lagged PCG residuals and 1e−8 for the private
equations. Require one more assembly than solved steps on the Newton
paths, including the final nonlinear residual check at 1e−11 on the
compact model and 1e−12 on the ring. For every candidate use G5
one-to-one geometric node matching within 1e−7 m and require the
maximum absolute A discrepancy to be at most 1e−7 Wb/m plus 1e−7
times peak reference A, with no gauge shift. Compare the three
currents to the requests within 1e−12 A. Further absolute plus
relative limits use the corresponding absolute fresh value.

| Observable | Absolute | Relative |
|---|---:|---:|
| Fx, Fy | 1e−6 N | 1e−3 |
| Torque | 1e−7 N m | 1e−3 |
| Linkage | 1e−9 Wb-turn | 1e−5 |
| Voltage | 1e−10 V | 1e−6 |

- `rows` counts full or retained rows, including prescribed values.
  `seed` indicates actual use. `iterations` sums the reported linear
  iterations. `factors`, `hits`, `symbolic` and `lagged` count numerical
  builds, numerical hits, symbolic hits and lagged block builds.
  `residual` is final nonlinear equilibrium. `full_R` and `private_R`
  are maxima over Newton step reports. Zeros for inapplicable step
  data, including ordinary solves and accepted repeats, are placeholders.
- `solve_s` measures the entire session solve call, excluding initial
  meshing, drive edits, postprocessing and comparisons. `factor_s` and
  `recovery_s` sum reported local factorisation and back substitution
  times inside it. The lagged path has neither of these timings.
  Runs shared the host with other tests. Do not infer a sustained
  crossover or isolated solver memory from this qualification.
- `peak_T` is the maximum element flux density magnitude in nonlinear
  steel. `I0` to `I2` and corresponding `flux` columns follow circuit
  order. Fields prefixed by `d` give maximum absolute differences
  against fresh, with `dT` for torque. The redraw CSV gives weighted
  stress values, absolute errors against AGE, relative coenergy error
  `relW`, maximum circuit linkage error `dFlux`, materialised versus
  fresh `dA` and G5 `g5_dB` (T) and `g5_dH` (A/m).

## Reproduce

Solver and test source `35b688777d8041ea7bde974d21cef1f5d5d3ef19`.
Use the exporter from this report's revision. The compact models
are generated by the CTest. Use the checked-in
`mfemm/testing/radial_machine/data/radial_machine_tiled.json` with
SHA-256 `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
No RNFoundry checkout is required. Release GCC 14.2, pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, PETSc 3.22.5 complex,
one MPI rank, Xeon Platinum 8573C with a four-CPU quota. CTest selects
packed legacy storage and supplies
`PETSC_OPTIONS=-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000`.

Run sequentially with Bash, GNU time and timeout. The elapsed time
and 5 GiB RSS check apply to the entire extended CTest process tree.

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
    -R '^eccentric_machine_nonlinear_motion$' > "build/compact-$b.log" 2>&1
  name="build/native_machine_nonlinear_motion-$b"
  /usr/bin/time -o "$name.time" -f '%e %M' timeout -k 30s 70m \
    ctest --test-dir build --no-tests=error -V \
      -R '^native_machine_nonlinear_motion$' > "$name.log" 2>&1
  read -r seconds kib < "$name.time"
  test "$kib" -lt 5242880
done
python3 -B docs/benchmarks/nonlinear_motion.py build
```

### Related regressions

The non-extended selection passed on pinned Tangle with legacy
(34/34) and PETSc (34/34) and Triangle with PETSc disabled (33/33).
It covers the session and eccentric-machine suites, G5, circuits,
warm starts, native template multigrid on Tangle and the sector
and tooth Newton checks. MPI reported socket warnings in the sandbox.
Single-rank PETSc completed without changing backend.

```bash
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
filter='^(eccentric_machine.*|analysis_session.*|native_.*|instanced_newton_.*|fpproc_inmemory_circuit|.*template_ordering.*)$'
for b in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$b ctest --test-dir build --no-tests=error \
    -LE extended-machine -j1 -R "$filter" --output-on-failure
done
# Use a separate checkout for Triangle because cfemm/bin is shared.
cmake -S cfemm -B build-triangle -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=OFF -DXFEMM_MESHER_BACKEND=Triangle
cmake --build build-triangle -j2
XFEMM_SOLVER_BACKEND=legacy ctest --test-dir build-triangle --no-tests=error \
  -LE extended-machine -j1 -R "$filter" --output-on-failure
```
