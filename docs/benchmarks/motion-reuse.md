# N2 | Reusing interiors during motion

[Decision API](../instanced-mesh-condensation.md#n2-motion-reuse) ·
[Sliding machine CSV](motion-reuse.csv) ·
[Full-ring CSV](motion-reuse-ring.csv) ·
[N1 shift](partition-shift.md)

A rigid turn through the sliding band kept all 12 local operators.
Moving just one air row kept eight. Changing the shape of the rotor
kept four. On the full ring, translation preserved all 36 stators but
changed all six rotor blocks at floating-point precision.

## What a hit buys

Both sessions assemble the current linear equations from the same
compressed mesh. L6 builds every numerical factor and local Schur
block. L7 checks the assembled sparse coefficients exactly and shares
operators across owners or successive solves. The new per-owner report
checks **which** factor and block were reused. On these two machines
all hits were from the same owner in the last successful solve. Factor
and Schur counts were identical. No geometry classification overrides
the numerical check.

Each path projects the current loads, assembles the retained matrix
including global constraints, solves from a cold field start and
reconstructs the private field. The retained and recovered full
relative residual gates are 1e-5 and the private gate is 1e-8.
We use the existing G5 nodal comparison. The experiments measure the
effect of reusing local operators within the same partition. They
do not establish a crossover against an ordinary full solve.

### Exactly representable motion

`native_static2d` moves one unit square with a distinct permeability
by (0.125, 0.25) m. Its coordinates change while both keys stay equal.
Stretching the three squares independently by 12.5%, 25% and 37.5%
in x requires three builds. Undoing the stretch requires two builds
and one within-solve hit. Only the immediately preceding generation
is available. `native_retained_system` covers sharing between owners,
changing the trace alone, implicit factors, a one-representable-step
matrix edit and a failed generation.

## Rotating machine

The K3/K6 level-two machine has four welded rotor quadrants and four
stator quadrants. Separate rotor air from each rotor solid. Keep
stator air with the stator. Compare N1's independently traced
forced rebuild with each L7 decision on all 12 owners, on both
packed PCG and PETSc CG/GAMG. Both sessions build one ordering,
never expand the solver mesh and project all 12 loads every time.

| Change | States | Moved nodes | Builds per state | Hits per state |
|---|---:|---:|---:|---:|
| Initial dynamic offset | 1 | cold | 12 | 0 |
| Rigid orbit through the AGE | 4 | 0 | 0 | 12 |
| Shorter interpolation collar | 1 | 128 | 4 | 8 |
| Mixed eccentricity | 4 | 2,177 | 8 | 4 |
| Static eccentricity | 3 | 2,177 | 8 | 4 |
| Same position plus one turn | 1 | 0 | 0 | 12 |
| Oval rotor | 1 | 2,108 | 8 | 4 |
| Three-lobed rotor | 1 | 2,176 | 8 | 4 |
| Rejected move, then reversed armature current | 1 | 0 | 0 | 12 |

Start with a rotor-fixed offset of (+0.30, −0.15) mm. The physical
centre orbits as the coupling turns, while the drawn coordinates
remain fixed. Shortening the outer interpolation radius from 41.50
to 41.25 mm changes only the intermediate air row. The 40 mm rotor
edge and the inner band trace stay fixed. A 1 pm margin separates
the reference rows from the interpolation cutoffs.

Add a stator-fixed +0.20 mm x offset, then remove the rotor-fixed
component. Each new angle pulls the static component into the rotor
frame. A full-turn wrap at 13.125° preserves the geometry and the
coupling. The last two shapes use a radial harmonic of amplitude
0.12 mm, first with two lobes at 0°, then three lobes at 17°. Reject a
3 mm dynamic x offset before reversing the armature from +24 A to
−12 A. Only the stator loads change. The previous operators survive
the rejected edit.

All 34 paired checks gave **zero** maximum nodal potential difference,
relative RMS B difference at 128 air probes in the common drawn
frame, force-vector difference, torque difference, coenergy difference
and maximum circuit linkage difference. Peak recovered relative
residuals were 4.03e-11 on packed PCG and 4.12e-12 on PETSc.
The CSV reports mechanical degrees, canonical node counts, A in
Wb/m, force in N, torque in N m, coenergy in J and linkage in Wb-turn.
`R` is the recovered full residual. These comparisons use the same
discretisation. See [K6](eccentric-machine.md) for independent physical
checks of the underlying sliding model.

## Welded full ring

Use the [J7 machine and N1 excitation](partition-shift.md#method).
Keep the 319,368 nodes, 636,864 triangles, six rotor tiles, 36 stator
tiles and six-layer welded bridge. Use the linear steel control
(relative permeability 1777), translated magnet origins and currents
(1.25, −0.625, −0.625) A. There is no AGE or imposed field symmetry.
Solve the centred case, then x offsets +0.1 and −0.1 mm in sequence.
A change from positive to negative is a 0.2 mm displacement.

- **Panels** divide the 2,880 bridge columns into 36 owners of 80
  columns each, one slot pitch. Each has 960 triangles, 395 private
  rows and 172 trace rows. This avoids forming one dense 5,760-row
  bridge block. The radial cuts retain 180 extra nodes between panels.
- **Global** keeps all 34,560 bridge triangles in the global system.
  Both air traces stay retained in both plans.

| Air | Retained rows | Forced builds | Cached builds after shift | Same-owner hits | Key / factor / Schur payload (MiB) |
|---|---:|---:|---:|---:|---:|
| Panels | 11,034 | 78 | 42 | 36 | 24.66 / 75.03 / 29.51 |
| Global | 25,254 | 42 | 6 | 36 | 23.25 / 73.53 / 25.42 |

Both plans build all operators at the centre. The hits at both shifts
are precisely stator owners 6–41. Every translated rotor and every
local bridge panel rebuilds. All global air terms are assembled on
each solve. Each backend builds one ordering. The key, factor and
packed Schur byte counters count unique payloads in one cached
generation. They exclude maps, handles, allocator overhead, the full
and retained systems and simultaneous old and new generations.

### Timings and accuracy

The table sums the two **shifted** positions for each path, in seconds.
Each cell compares forced rebuild / cache enabled. The CSV includes
the centred solves. The paths alternate which one runs first.
Use steady wall time from applying the displacement through return of
the recovered trial, including assembly, solve and residual checks.
Exclude initial meshing, partition setup and the comparison itself.
N1 tracing is off. Local time covers the retained system's local
block processing, including dense contributions, load projection and
recovery setup. Solve time covers the retained backend call. Other
work, including global assembly and recovery, is included in total.

| Backend | Air | Local (s) | Retained solve (s) | Total (s) |
|---|---|---:|---:|---:|
| Packed PCG | Panels | 36.78 / 11.18 | 33.32 / 26.15 | 96.49 / 60.20 |
| Packed PCG | Global | 44.38 / 15.07 | 42.56 / 37.97 | 129.05 / 91.20 |
| PETSc CG/GAMG | Panels | 44.60 / 10.30 | 209.21 / 187.94 | 268.57 / 213.19 |
| PETSc CG/GAMG | Global | 32.45 / 10.46 | 83.10 / 80.82 | 125.99 / 101.76 |

Maximum nodal potential difference was **zero** for every pair. Both
paths also had identical reported residuals and iterations. The last
two columns include the fixture, both sessions and the test harness
for all three positions. Peak RSS cannot be assigned to either path.

| Backend | Air | Iterations at 0, +0.1, −0.1 mm | Peak full residual | Job (s) | Peak RSS (KiB) |
|---|---|---:|---:|---:|---:|
| Packed PCG | Panels | 492, 494, 494 | 1.48e-12 | 239.54 | 814,080 |
| Packed PCG | Global | 731, 739, 740 | 1.45e-12 | 332.07 | 786,068 |
| PETSc CG/GAMG | Panels | 309, 309, 309 | 4.28e-13 | 735.96 | 1,377,636 |
| PETSc CG/GAMG | Global | 333, 335, 335 | 1.04e-12 | 384.58 | 1,309,532 |

The ring CSV records offsets in metres, retained DOFs, factor counts
(also the explicit Schur counts), wall seconds, backend iterations,
payload bytes, recovered full relative residuals and maximum absolute
nodal differences in Wb/m. `fresh` means forced local builds in a
persistent session. All tests stayed below 70 minutes and 5 GiB.

### Interpretation and next check

Reusing the stators lowered the time spent processing local blocks
in all four runs. Packed PCG took fewer iterations and less time with
panels. PETSc ran faster with global air despite having more retained
rows and iterations. The two shifted PETSc panel solves spent 188 of
213 cached seconds in the backend. Reducing the retained dimension
alone does not predict the cost of solving a denser interface matrix.

Treat the times as single observations. Ordinary tests and builds
overlapped the ring jobs, especially the panel runs. The forced and
cached paths differ in wall time even on the centred case where both
build everything. The timings cannot isolate the speedup from caching
or establish the best partition. For N3 keep both controls. Compare
against ordinary and materialised fields on identical geometry first.
Repeat with isolated runs and measure retained setup and iteration
costs separately. Include implicit application and independent physical
redraws before recommending a default.

All enabled ordinary CTests passed. Tangle ran 120 with legacy and
120 with PETSc, Triangle ran 118 with legacy and PETSc disabled.
Five existing tests stayed disabled in each configuration. The final
square and sliding tests also passed targeted reruns on all three
configurations. The single-rank MPI runtime printed interface socket
warnings under the sandbox. PETSc completed without a backend change.

## Reproduce

Use xfemm `6da510e658a41b9faeae0e280f3a123f3df91b3d`. The ring jobs
started on `5df0bb2afaa6be3fd866c1f61316ff301abf512c`. The two
subsequent commits only extend the square and sliding tests. Release
GCC 14.2, pinned Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`,
complex PETSc 3.22.5, one rank, one BLAS thread, shared Xeon Platinum
8573C with a four-CPU quota. The three [fixture hashes](native-recovery.md#reproduce)
match L6. CTest prepares the G5.8 drawing to check the material laws
before linearisation. No RNFoundry runtime is required.

Use global native ordering with the default assembly settings. The
tests set packed PCG or PETSc CG/GAMG with `-ksp_rtol 1e-12
-ksp_max_it 4000` for the motion comparisons. The sliding problem uses
precision 1e-11, the ring 1e-12. Run from the repository root in Bash
with GNU time and timeout.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build -j2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export XFEMM_LEGACY_PCG_STORAGE=packed
for b in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$b
  ctest --test-dir build --no-tests=error --output-on-failure \
    -R '^(native_static2d|native_retained_system)$'
  ctest --test-dir build --no-tests=error -V \
    -R '^eccentric_machine_reuse$' > "motion-$b.log" 2>&1
  for air in panels global; do
    test_name="native_machine_reuse_$air"
    name="$test_name-$b"
    /usr/bin/time -o "$name.time" -f '%e %M' timeout --kill-after=30s 70m \
      ctest --test-dir build --no-tests=error -V \
        -R "^${test_name}$" > "$name.log" 2>&1
    read -r seconds kib < "$name.time"
    test "$kib" -lt 5242880
  done
done

extract_n2() {
  awk '/N2 (pose|air)=/ {
    backend = FILENAME ~ /-petsc.log$/ ? "petsc" : "legacy"
    header = "backend"
    row = backend
    for (i=1; i<=NF; i++) {
      if (split($i, f, "=")==2) {
        header = header "," f[1]
        row = row "," f[2]
      }
    }
    if (!n++) print header
    print row
  }' "$@"
}
extract_n2 motion-{legacy,petsc}.log > motion-reuse.csv
extract_n2 native_machine_reuse_{panels,global}-{legacy,petsc}.log > motion-reuse-ring.csv
test "$(wc -l < motion-reuse.csv)" -eq 35
test "$(wc -l < motion-reuse-ring.csv)" -eq 13
```
