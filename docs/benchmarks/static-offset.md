# J7 stationary full ring

[Same mesh and raw force components](static-offset.csv) ·
[Independent comparisons](static-offset-redraw.csv) ·
[Geometry API](../instanced-mesh-distortion.md#j2-cartesian-displacements)

**The full 360° field passed all five stationary comparisons** on
packed legacy PCG and PETSc CG with GAMG. Both ordinary paths reused
one ordering each. No mesh regeneration was needed for a displacement.
The independent drawing was remeshed for every position.

| Offset (mm) | Redraw nodes | Native Fx (N) | Native Fy (N) | Redraw Fx (N) | Redraw Fy (N) | Native − redraw torque (mNm) |
|---|---:|---:|---:|---:|---:|---:|
| Centred | 274,236 | 0.000 | 0.000 | −0.008 | −0.024 | −1.144 |
| x +0.10 | 273,838 | 92.530 | 0.0004 | 92.686 | −0.012 | −0.787 |
| x −0.10 | 273,630 | −92.530 | −0.0004 | −92.686 | 0.003 | 0.154 |
| y +0.20 | 273,888 | 0.002 | 185.236 | −0.012 | 185.500 | −1.053 |
| y −0.20 | 273,785 | −0.002 | −185.236 | −0.037 | −185.553 | 0.429 |

These are PETSc values. At the four nonzero offsets, the main pull
component differed from the redraw by at most 0.171%. The independent
comparison used at most 39.45% of a gate, for pointwise air fields.
Across the five positions the largest absolute differences were
2.93e-6 Wb/m in gauge-adjusted A, 0.02044 T in B, 1.63e4 A/m in H,
5.06e-5 T in winding-region RMS B, 2.87e-6 Wb-turn in linkage and
0.317 N in either component of force. Use these as observed differences
between discretisations. The redraw has discretisation error of its own.

## Redraw sensitivity

Repeat the +0.20 mm y case on PETSc. Reduce positive maximum area
bounds by a factor of 0.64 for one set of regions at a time. For air,
use labels between 48 and 60 mm including the new annulus. For solids,
use every non-air region including the windings. Hold the arc controls
fixed. All ten comparisons passed against the original redraw.

| Drawing | Nodes | Fx (N) | Fy (N) | Torque (mNm) | Energy (J) | Phase 1 (Wb-turn) |
|---|---:|---:|---:|---:|---:|---:|
| Control | 273,888 | −0.01160 | 185.50046 | −0.12335 | 17.65988 | 0.05958593 |
| Finer air | 368,799 | −0.01278 | 185.54848 | 0.09364 | 17.65758 | 0.05958412 |
| Finer solids | 282,109 | 0.00493 | 185.50279 | 0.54719 | 17.65817 | 0.05964158 |

The main component varies by 0.0481 N or less. The signed transverse
force and torque change sign. Their directions are unresolved. The
phase linkage changed more under solid refinement than between the
original redraw and tiled solutions. This is a one-step sensitivity
study, insufficient to establish an asymptotic error bound.

## Same-mesh errors and resources

The two full sweeps used the same 6,031,118 bytes of logical mesh
storage versus 50,994,168 bytes expanded. This is about 11.8% of
the expanded payload. The temporary geometry checks, matrix snapshots,
both oracle solves and three postprocessors contribute to process RSS.

| Backend | Max residual, either path | Max ΔA (Wb/m) | Max ΔB (T) | Max ΔH (A/m) | Max Δlinkage (Wb-turn) | Wall (s) | Peak RSS (KiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Packed PCG | 3.49e-12 | 2.97e-13 | 2.27e-11 | 1.34e-05 | 1.71e-14 | 1104.98 | 1,888,744 |
| PETSc GAMG | 6.31e-12 | 3.89e-13 | 2.09e-11 | 3.59e-06 | 1.51e-14 | 903.30 | 2,321,516 |

The separate PETSc refinement check took 163.02 s and peaked at
1,141,004 KiB. The ordinary Release suites passed all 118 enabled
tests on each Tangle backend and 116 on Triangle with legacy.
Five pre-existing disabled tests were excluded in each configuration.
The suites overlapped with the machine work. After adding the optional
refinement command we rebuilt and repeated the distortion and loaded
sector tests on all three configurations.

Times are diagnostic. Each process ran on a shared four-CPU host with
other tests running. The CSV has one-time tile setup (repeated in
each row), native displacement validation, the two timed session solves
including preparation and assembly capture, and the fresh drawing's
setup and solve. The expanded path also validates geometry when it
materialises. Do not infer a production speedup from these timings.

## Interpretation

The five offsets are discrete measurements. The ±0.10 mm and ±0.20 mm
offsets consume 5% and 10% of the nominal gap. At the largest tested
magnitude there is 1.8 mm of nominal physical clearance and 0.4647 mm
of usable collar clearance. The minimum area ratio is 0.6991 and the
minimum angle is 29.96°. At +0.30 mm in x the configured minimum collar
clearance would be violated. The test requires an explicit diagnostic
and retention of the last valid view and solve. This acceptance rule
is conservative. It does not predict contact between rotor and stator
or certify all intermediate directions.

**Mesh bias matters for torque.** In a centred PETSc control at
`9e2279f`, all bridge diagonals pointed the same way. That gave
0.021449 Nm against −0.000032 Nm on the redraw. Both met the original
absolute-plus-relative gate. Alternating diagonals by column with
the same nodes reduced the difference from 0.02148 to 0.00114 Nm.
The earlier arrangement was retired after the centred comparison.
Both final sweeps use alternating diagonals. Keep absolute errors for
torque and the transverse component of force when the reference
signal is this small.

For K1–K2, keep this stationary case as a control before introducing
motion. Test circular interface geometry and clearance independently.
For K6, check multiple contours and virtual work as well as weighted
stress. Repeat with nonlinear steel and different drives before using
these numbers for force prediction. For N1, retain the common ordering
but invalidate numerical factors wherever the air changes shape.
A rigid translation alone does not prove identical loads or frames.

## Construction

Use the complete RNFoundry-derived 12-pole, 36-slot machine at zero
mechanical angle. All three paths use the original series winding at
(1.25, −0.625, −0.625) A, depth 88.9 mm and precision 1e-12. Use the
[L6](native-recovery.md) linear control with relative permeability
1777 in both steel regions. Evaluate the radial magnet expressions
about the displaced centre. There is no condensation, sector cut, sliding
element or warm start.

* **Candidate.** Generate six rotor and 36 stator occurrences with the
  refined G5.8 tile controls. Use the existing matching traces to build
  six radial layers of ordinary air triangles. Weld 2,880 columns at
  each edge, including the 360° wrap. The bridge is a single extra
  template used once. This fixture-specific construction avoids
  assuming that arbitrary nonmatching traces can be joined this way.
  Remove the sliding coupling and interior boundary markers. The full
  logical mesh has 319,368 nodes and 636,864 triangles.
* **Motion.** The nominal magnet-to-tooth clearance is 2 mm. Only the
  middle third deforms. Its two reference radii are 57⅙ and 57⅚ mm.
  The tiled file rounds arc endpoints, so the interpolation starts
  1 µm outside the inner trace and ends 1 µm inside the outer trace.
  Apply a world-frame translation to the entire inner body, interpolate
  in the collar and hold the outer body fixed. Require more than
  0.40 mm of collar clearance, at least half the original triangle
  area and at least 15° minimum angle. The area ratio compares to the
  local template before welding.
* **Same-mesh control.** Solve the ordinary materialised and compressed
  systems independently. Check one ordering per session, unchanged
  connectivity, absence of AGE and periodic constraints, matrix,
  load, residuals, nodal A, element B, FPProc H, circuit linkage, energy
  and coenergy. Compare weighted stress to 1e-5 N in resultant difference
  and 1e-5 Nm in torque. The logical solver must never materialise its mesh.
  FPProc creates its own temporary geometry.
* **Independent control.** Prepare the checked-in full drawing with
  the existing G5.8 Python fixture. Translate all rotor endpoints,
  labels and the shaft hole directly before each Tangle call. Remove
  the sliding boundary and replace the annular hole with air at
  0.1 mm maximum area-equivalent diameter. No tile, weld, displacement
  evaluator or candidate triangle enters the redraw. A first development
  run caught residual sliding constraints because Tangle reopens a
  titled problem from disk. Clear the path to mesh the edited records
  and check that the resulting mesh has neither coupling nor cuts.

Compare both candidate paths with the redraw using the existing ten
G5.8 non-AGE limits. Use 144 stator-frame points on each radius
56.9 and 58.15 mm, remove the mean difference in A, compare air B and
H, all 72 winding-region RMS B values, three phase linkages by both
circuit and signed winding integrals, energy, coenergy, rotor torque
and force. Use FPProc's weighted stress mask over the rotor steel and
magnets. Report force in stator axes and torque about the stator origin.
Require a positive projection onto each nonzero translation on both
meshes. The force gate uses the larger component magnitude as its
relative scale. Report both components even for a small transverse pull.

## Reproduce

The two sweeps used xfemm `780d15cdc882d4c3e114072ae27ec3491ad9e345`,
Release GCC 14.2, pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b` and complex PETSc 3.22.5
on one rank. The refinement command was added and run at
`7ea1032801bf2ce83be253d9275d54082086133b`. The [L6 input hashes](native-recovery.md#reproduce)
apply to both checked-in files and the CTest-prepared drawing.
No RNFoundry installation is required. Run from the checkout root
in a build environment with PETSc available.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build --target native_machine_g5_5_test -j2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ctest --test-dir build -R '^native_machine_g5_8_prepare_independent_fixture$' \
  --no-tests=error --output-on-failure
export XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS='-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000'
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  /usr/bin/time -f '%e %M' -o "$backend.time" timeout --kill-after=30s 70m \
    cfemm/bin/native_machine_g5_5_test \
    mfemm/testing/radial_machine/data/radial_machine_tiled.json --static-offset \
    build/fsolver/test/radial_machine_g58_qualification.fem > "$backend.log" 2>&1
  read -r seconds kib < "$backend.time"
  test "$kib" -lt 5242880
done
```

The CTest equivalent with automatic input preparation is
`ctest --test-dir build -R '^native_machine_static_offset$' --no-tests=error -V`.
Set `XFEMM_SOLVER_BACKEND` as above. Each `J7 dx_m` line starts a
position. `J7 nodes` gives same-mesh errors, `J7 path` gives redraw
errors with their limits, and `J7 source` gives signed results in N,
Nm and J. The final rejection must identify the clearance check.

Recreate the CSVs with
`python3 docs/benchmarks/static_offset.py legacy.log petsc.log`.
For a separate sensitivity run use the same prepared drawing and PETSc
settings. This also checks both refinements against the original redraw.

```bash
export XFEMM_SOLVER_BACKEND=petsc
/usr/bin/time -f '%e %M' -o refinement.time timeout --kill-after=30s 70m \
  cfemm/bin/native_machine_g5_5_test \
  mfemm/testing/radial_machine/data/radial_machine_tiled.json --static-refinement \
  build/fsolver/test/radial_machine_g58_qualification.fem > refinement.log 2>&1
read -r seconds kib < refinement.time
test "$kib" -lt 5242880
grep 'J7 refinement=' refinement.log
```
