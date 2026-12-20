# N1 | Which subdomains change after a rotor shift?

[Per-owner measurements](partition-shift.csv) ·
[Trace API](../instanced-mesh-condensation.md#n1-partition-changes) ·
[Stationary machine](static-offset.md)

The 0.1 mm horizontal rotor shift preserved all **36 stator blocks**.
All six rotor blocks and the air bridge changed under L7's exact
coefficient comparison. The private sparsity patterns, local maps and
global ordering survived throughout.

## Method

Use J7's 12-pole, 36-slot full ring with 319,368 logical nodes and
636,864 triangles, including the six-layer welded air bridge. Keep
the rotor at 0° mechanical and apply (1.25, −0.625, −0.625) A.
The two steel regions use constant relative permeability 1777.
The permanent magnets use the translated origin. The nominal 2 mm
gap decreases to 1.9 mm on the positive x axis. The centre third of
the air deforms. No AGE or field symmetry is present.

Give each tile one L3 owner and the complete bridge its own owner.
Solve the centred case, then move the rotor to (+0.1, 0) mm in the
same session. Compare the shifted system with two controls.

1. The materialised session starts at the shifted position and assembles
   the complete field equations. Use the G5 matrix, RHS, residual, nodal
   potential, element B, circuit and energy checks. The G5 direct H
   comparison is disabled for functional magnetisation as in J7. J7
   covers those fields with FPProc and the separate physical redraw.
2. A fresh native session rebuilds ownership and the full assembly from
   the same reference mesh at the shifted position. Its independent block
   observer checks the gather maps, private row counts, every column,
   coefficient and load against the centred assembly in original insertion
   order. Require the resulting five change flags to match the trace for
   every owner. Also check the rebuilt field against the moved session.

Count changed positions independently from the two trial coordinate
arrays in solver order. The counts below include both memberships of
each moved shared node, while the global count of **73,812** includes
each welded node only once. A triangle is touched when any corner moves.
This includes rigid-body translations.

| Owners | Moved nodes per owner | Touched triangles per owner | Changed coefficients | Changed load |
|---|---:|---:|---|---|
| Rotor 0–5 | 9,991 | 19,264 | Private, coupling and trace | Private |
| Stator 6–41 | 0 | 0 | None | None |
| Bridge 42 | 17,280 | 34,560 | Private, coupling and trace | None |

The bridge has no volume source. Its private factor and coupling change,
so the generic condensed-load dependency also changes. A zero load is
still zero in this example. Each of the 2,880 inner bridge nodes belongs
to both the air and the rotor. The outer trace stays fixed. All 150,144
touched triangles are accounted for.

## Numerical checks

The CSV lists the flags for the upper triangle of each private block
(ii), private-to-trace coupling (ib), trace block (bb) and the two
parts of the uncondensed volume load (fi and fb). The peak columns
give the largest absolute entry in the centred block or load. The delta
columns give the largest absolute entrywise difference after movement.
Both are in internal solver units. Both backend runs produced the same
reported values and flags for every owner.

| Quantity | Packed PCG | PETSc CG/GAMG |
|---|---:|---:|
| Owners checked against fresh assembly | 43 | 43 |
| Max A difference from fresh native (Wb/m) | 0 | 0 |
| Max A difference from materialised (Wb/m) | 1.03e-13 | 2.10e-13 |
| Max B difference from materialised (T) | 1.58e-11 | 1.13e-11 |
| Max linkage difference from materialised (Wb-turn) | 9.24e-15 | 1.34e-14 |
| Elapsed time (s) | 158.40 | 84.54 |
| Peak RSS (KiB) | 1,113,304 | 1,417,224 |

The native path built one ordering and never materialised a solver mesh.
The resource checks include fixture setup, both shifted controls, cold
block storage and the comparison harness. Other tests were running on
the same host. These measurements establish that the test fits the
resource budget. They cannot estimate speedup or production memory.

## Implications for N2

The largest rotor matrix delta was 1.98e-13 against a peak of 4.66,
a ratio of 4.25e-14. The largest rotor load ratio was 1.14e-14.
Both are consistent with roundoff when forming differences and
evaluating magnet directions at translated coordinates. The air bridge
matrix changed by 0.20245 against a peak of 4.03151, a ratio of 5.02%.
All stator deltas were exactly zero.

Start with the 36 stationary owners as candidates for exact reuse.
Reassemble the bridge, and test keeping it global as a separate control.
The six translated rotors fail L7's exact same-owner comparison. Do
not round cache keys. Investigate evaluating a rigid isotropic
operator in reference coordinates only if welded coordinates, frames,
coefficients and boundary terms admit a proven invariant. Keep load
evaluation separate. [N2](motion-reuse.md) measures the actual builds
and hits with forced rebuilding as the control. Both bridge treatments
kept all 36 stators without cross-owner sharing.

The small PR tests use a four-quadrant conforming ring, including the
same collar assigned first to a local owner and then to global volume.
They check a failed assembly, a rejected shift, a repeated pose, a
current-only change and a trace-only permeability change. Separate
checks cover AGE motion with fixed volume and a tensor change at fixed
welded coordinates. The latter compares the invalidations against
actual L7 builds and fresh factors. The ordinary suite needs no full
machine redraw.

## Reproduce

Use xfemm `959e2e09b8751732dfaf4c1fa904fdaec7712789`, Release GCC
14.2, complex PETSc 3.22.5, pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b` and the checked-in
[J7 input files](native-recovery.md#reproduce). CTest prepares the
G5.8 drawing to verify material law identity before linearisation.
The numerical comparison uses the same J7 geometry on all three paths.
No external RNFoundry installation is needed.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build -j2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for b in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$b
  ctest --test-dir build --no-tests=error --output-on-failure \
    -R '^(analysis_session_distortion|analysis_session_machine|native_static2d)$'
  name="native_machine_partition_shift-$b"
  /usr/bin/time -o "$name.time" -f '%e %M' timeout --kill-after=30s 70m \
    ctest --test-dir build --no-tests=error -V \
      -R '^native_machine_partition_shift$' > "$name.log" 2>&1
  read -r seconds kib < "$name.time"
  test "$kib" -lt 5242880
done
{
  echo 'backend,owner,moved_nodes,touched_elements,ii,ib,bb,fi,fb,peak_K,delta_K,peak_f,delta_f'
  for b in legacy petsc; do
    awk -v backend="$b" '/N1 owner=/ {
      printf "%s", backend
      for (i = 1; i <= NF; ++i) {
        if (split($i, field, "=") == 2) printf ",%s", field[2]
      }
      print ""
    }' "native_machine_partition_shift-$b.log"
  done
} > partition-shift.csv
```
