# K6 eccentric pull and torque

The [rotating band](../instanced-mesh-distortion.md#k3-eccentric-positions)
carries rotation. The band stays circular and centred. A separate full
disk is drawn in physical coordinates and filled with ordinary triangular
air elements. This gives a force reference independent of the sliding
element, its angle interpolation and its harmonic postprocessor.

## Compact two-pole control

The [C++ generator](../../cfemm/fsolver/test/eccentric_machine_test.cpp)
uses metres and 80 mm depth. From the centre out, the nominal radii in
mm are 32 (iron), 40 (field winding), 44 (air), 52 (armature) and 60
(iron, A = 0). Each of four quadrants carries 80 turns per winding.
Field turns are positive on the upper half and armature turns positive
on the right half. The two return halves have opposite polarity. The
linear control uses relative permeability 50, 40 A field and 24 A
armature. Each side has its own area normalisation. The full disk has
no sector constraint. The regular mesh is deterministic and needs no
external generator.

At 9° mechanical, compare a centred control and an offset of
(+0.6, −0.3) mm in stator axes, 16.77% of the 4 mm gap. Minimum physical
clearance is 3.329 mm. The smallest inner collar clearance is 0.329 mm.
Hold currents and winding membership fixed. At level n the band has
64n intervals and width 2/n mm. The independent disk uses 80n intervals,
16n solid layers and 4n air layers. Rotate all rotor columns explicitly,
align stator columns to the nearest pitch and interpolate the residual
angle across the air. Neither perturbation switches the nearest column.

- Resolve forces in stator axes. Report moments about the fixed origin O
  and displaced rotor centre C. The band gives torque about O. Translate
  it with the measured resultant, using metres.
- For weighted stress on the conforming drawing select the rotor core
  and four field coil labels. Rebuild the mask. Do not carry a mask across
  the disconnected sliding traces.
- On the same drawing integrate Cartesian Maxwell traction at 41.6, 42.0
  and 42.4 mm with smoothed B and 1,024 and 2,048 midpoint samples.
- Differentiate the independent disk's coenergy at fixed currents. Use
  centred x and y translations of ±80 then ±40 µm and rotations about C
  of ±0.2 then ±0.1°, dividing by radians. At level 3 repeat rotation about
  O with C following its orbit. This checks the additional moment
  x Fy − y Fx. Repeat weighted stress with twice as many air layers
  and twice as many solid layers in separate runs.

Use absolute limits for this fixture. The two derivative estimates must
agree within 0.0001 N and 0.00001 Nm. Compare both moments and each force
component from every method with the smaller-step derivative. Require
0.1/n² N and 0.015/n² Nm, with a 1e-6 N limit for centred pull. Require
improvement from first to last level for torque and eccentric force.
The orbit derivative must agree with the translated moment within
0.00001 Nm. These are regression limits for the specified meshes.

### Independent redraw results

[All loads by backend, offset and refinement](eccentric-loads.csv).
The table gives signed components for the eccentric case. Torque is in
Nm, forces in N. The third-level contour row uses 2,048 points at 42 mm.

| Level | Method | Fx | Fy | Torque about O | Torque about C |
|---:|---|---:|---:|---:|---:|
| 1 | AGE | 1.163673 | −0.173774 | −1.819980 | −1.820225 |
| 1 | Virtual work | 1.108191 | −0.141349 | −1.822624 | −1.822872 |
| 2 | AGE | 1.172592 | −0.177075 | −1.824554 | −1.824800 |
| 2 | Virtual work | 1.159222 | −0.169037 | −1.825270 | −1.825516 |
| 3 | AGE | 1.174269 | −0.177725 | −1.825421 | −1.825666 |
| 3 | Virtual work | 1.168564 | −0.174188 | −1.825747 | −1.825993 |
| 3 | Weighted stress | 1.168731 | −0.174270 | −1.825542 | −1.825788 |
| 3 | Contour | 1.174393 | −0.177098 | −1.824760 | −1.825006 |
| 3 | Finer air, weighted | 1.169642 | −0.174768 | −1.825546 | −1.825792 |
| 3 | Finer solids, weighted | 1.169318 | −0.174400 | −1.825607 | −1.825853 |

For the eccentric case the maximum component discrepancy from virtual
work fell from 0.0555 to 0.0134 to 0.00571 N. The final y error is still
about 2% of that smaller component. The innermost and outermost refined
contours differed by 0.00244 N in x and 0.00237 N in y. Halving the
translation step changed the final virtual force by under 0.000019 N.
The orbit derivative was −1.82574715 Nm at 0.1°. Its difference from the
moment about C was 0.000246 Nm. This small term is resolved by the
same-drawing step check even though the absolute moment difference across
meshes is larger. The centred control has finite torque and essentially
zero net force. Do not infer a direction from a residual near zero.

### Electrical checks

Use the same geometry at level 2 with 56 MS/m winding conductivity.
Compare the original assembly, RHS, residual, A, B, H, linkages and
energies with the G5 equivalence code, including the existing 0.02 AGE
residual cap. Both in-memory postprocessors check circuit identity,
current, voltage and linkage. Compare signed winding integrals and
linkage with the redraw within 2 µWb-turn plus 5%, and coenergy within
3%. Use the G5.8 AGE component limits of 0.1 N plus 15% of peak component
and 0.02 Nm plus 15% for torque. The displaced drive cases use 11.25% of
the gap, leaving 3.55 mm. The independent drive takes one stator quadrant
out of the armature and assigns it to a separate −12 A circuit. The real
machine below retains its three-phase winding.

| Drive | Angle | Offset (mm) | AGE Fx (N) | AGE Fy (N) | Torque about O (Nm) | Relative coenergy difference |
|---|---:|---|---:|---:|---:|---:|
| Open, cancellation | 0° | 0 | 0 | 0 | 0 | 0.0677% |
| Open | 23° | +0.45 x | 1.0923 | 0.0903 | ≈0 | 0.0681% |
| Reversed armature turns | −14° | −0.45 x | −1.0135 | 0.3730 | 1.7991 | 0.0732% |
| Independent region | 6° | +0.45 y | −14.6562 | −1.0799 | −1.0454 | 0.0724% |
| Nonlinear, 80/48 A | 9° | −0.45 y | −1.8118 | −6.0501 | −9.3524 | 0.0628% |

Open armature linkage changes from below 1e-8 Wb-turn to −0.030170
Wb-turn (redraw −0.030177). The independent region gives −0.0069095
Wb-turn (redraw −0.0069089). The synthetic G5 steel curve reaches
1.797 T in the iron, above its 1.5 T knee. The fixed-current derivative
study uses linear iron. The nonlinear comparison covers the ordinary
full-field solutions only.

## 12-pole, 36-slot ring

Retain all six rotor tiles, all 36 stator tiles and independent field
unknowns. Use the [J7](static-offset.md) 1.25, −0.625, −0.625 A drive,
constant relative permeability 1777 for steel and magnet expressions
about the displaced centre. The nominal gap is 2 mm. A 0.1 mm offset
uses 5% and leaves 1.9 mm physical clearance. The inner air collar is
smaller, from 56.501 mm to one micron inside the 57.1667 mm ring.
The stator-side ring stays at 57.8333 mm.

Move rotor points, labels and the magnetisation origin in the original
full drawing before remeshing. Replace its sliding region with air.
Compare against the native sliding solution on 304,968 nodes. Both
ordinary paths retained one ordering over the move. Compare A, B and H
at common physical points in meshed air, rotating the rotor-side points
and vectors, and check all 72 coil regions, signed integrals, circuit
linkages, energy and coenergy using the G5.8 limits. For this comparison
pair the AGE with weighted stress on the independent conforming mesh.
The original G5.8 two-AGE comparisons remain unchanged.

| Position and offset | Method | Fx (N) | Fy (N) | Torque about O (mNm) |
|---|---|---:|---:|---:|
| 0°, +0.1 mm x | AGE | 93.17937 | 0.00060 | −0.97738 |
| | Redraw, 273,838 nodes | 92.68590 | −0.01197 | −0.33230 |
| 5.25°, −0.1 mm y | AGE | 0.00027 | −94.77799 | 102.27629 |
| | Redraw, 273,751 nodes | −0.00211 | −94.26682 | 102.54716 |

These are packed PCG results. The main component differed by 0.532%
and 0.542% of the redraw values, respectively. Peak B difference at
the common air points was 0.01394 T or less, and linkage differed by
at most 1.91e-6 Wb-turn. The near-zero transverse forces and the small
0° torque are below the scale needed to establish a reliable sign.
Use the compact refinement and virtual work controls for the moment
convention. These two positions alone do not establish a force spectrum,
a saturated 12-pole torque curve or the performance of condensation.

## Reproduce

Source `d6c0a63` on #147 (based on #146), GCC 14.2 Release, complex
PETSc 3.22.5 and pinned Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`.
Use the normal [G5.8 fixture preparation](../circuit-verification.md).
The checked-in full drawing and JSON have the [L6 input identities](native-recovery.md#reproduce).
The compact generator lives in the test, with no runtime RNFoundry dependency.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build --target eccentric_machine_test native_machine_g5_5_test -j2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for b in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$b
  ctest --test-dir build -R '^eccentric_machine$' -V --no-tests=error
  for t in eccentric_machine_loads native_machine_eccentric_ring; do
    /usr/bin/time -f '%e %M' -o "$t-$b.time" timeout --kill-after=30s 70m \
      ctest --test-dir build -V --no-tests=error -R "^$t$" > "$t-$b.log" 2>&1
    read -r seconds kib < "$t-$b.time"
    test "$kib" -lt 5242880
  done
done
{
  echo 'backend,x_m,y_m,level,method,Fx_N,Fy_N,torque_O_Nm,torque_C_Nm'
  for b in legacy petsc; do
    sed -n "s/^.*K6,/$b,/p" "eccentric_machine_loads-$b.log"
  done
} > eccentric-loads.csv
```

The test environment selects packed PCG or PETSc CG with GAMG, relative
tolerance 1e-12 and a 4,000 iteration limit for PETSc. Each job has a
70-minute limit and 5 GiB peak RSS budget. Times include concurrent
regression work and are resource checks only.

| Job | Backend | Elapsed (s) | Peak RSS (KiB) |
|---|---|---:|---:|
| Compact loads | Packed PCG | 42.93 | 114,860 |
| Compact loads | PETSc GAMG | 65.74 | 163,548 |
| Physical ring | Packed PCG | 506.34 | 1,439,108 |
| Physical ring | PETSc ILU(3) | 945.29 | 2,118,544 |
| Physical ring | PETSc GAMG | 1,774.98 | 2,025,060 |

Packed and PETSc compact loads agreed to within 9e-10 N or Nm.
The largest centred force component including numerical derivatives was
1.82e-9 N. For the physical ring the packed row includes CTest fixture
preparation. The two PETSc runs used the prepared drawing directly and
logged iterations. To reproduce them after fixture preparation run

```bash
export XFEMM_SOLVER_BACKEND=petsc XFEMM_LEGACY_PCG_STORAGE=packed
for pc in default gamg; do
  export PETSC_OPTIONS='-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_monitor_short -ksp_converged_reason'
  if [ "$pc" = gamg ]; then export PETSC_OPTIONS="-pc_type gamg $PETSC_OPTIONS"; fi
  /usr/bin/time -f '%e %M' -o "ring-$pc.time" timeout --kill-after=30s 70m \
    cfemm/bin/native_machine_g5_5_test \
    mfemm/testing/radial_machine/data/radial_machine_tiled.json --eccentric-ring \
    build/fsolver/test/radial_machine_g58_qualification.fem > "ring-$pc.log" 2>&1
  read -r seconds kib < "ring-$pc.time"
  test "$kib" -lt 5242880
done
```

| PETSc preconditioner | Angle | Materialised | Native | Independent drawing |
|---|---:|---:|---:|---:|
| Default ILU(3) | 0° | 785 | 785 | 866 |
| Default ILU(3) | 5.25° | 785 | 785 | 872 |
| GAMG | 0° | 2,220 | 2,531 | 119 |
| GAMG | 5.25° | 2,459 | 2,156 | 113 |

The counts are for the field solves only. On these refined sliding
meshes GAMG needed more iterations than the default ILU(3) at both
positions. On the conforming redraw GAMG needed fewer. Recheck the
preconditioner for each mesh family before drawing speed conclusions.
In particular, the old concentric timing studies do not predict the
cost of these refined eccentric meshes. No automatic retry between
preconditioners is used.

The two PETSc configurations passed the same physical checks as packed
PCG. The largest difference in any AGE force component from packed PCG
was below 6e-9 N. The full-ring comparison is much more sensitive to
the choice of mesh than to the linear solver at these tolerances.

## Regression scope

All enabled ordinary tests passed during development, 119 each on
Tangle with legacy and PETSc and 117 on Triangle with legacy. Each
configuration had five pre-existing disabled tests. After the closed-span
roundoff fix and test additions, 12 focused Tangle tests per solver and
four Triangle tests passed on the rebuilt binaries. The compact load tests
and the 12-pole extended jobs above are separate from the ordinary
suite. The compact geometry and sweep test runs in the ordinary suite.
