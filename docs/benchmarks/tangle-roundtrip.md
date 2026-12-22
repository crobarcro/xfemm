# Preserving Tangle input precision

[Tangle PR #1](https://github.com/crobarcro/tangle/pull/1) changes the
in-memory FEMM writer from six significant digits to
`std::numeric_limits<double>::max_digits10`. That keeps the existing
parser and lets it recover the supplied doubles. It leaves the file
overload, subdivision algorithm, weld tolerance and solver defaults
unchanged. It also changes region sizes and interior triangulations.
The [original investigation](seam-precision.md) measures the cost of
the conversion and explains why the 5° torque shift needed checking.

## Seam geometry and mesh identity

The Tangle library regression failed on the old implementation with
`record vertex moved`. On the fix it passed for a sector centred at the
origin and after translating it by 0.5 m. It checks the original points,
the region area and the whole rotational match including generated
subdivisions. In xfemm the radial machine probe measured at most
1.94e−18 m input movement and 2.80e−17 m mismatch across all corresponding
seam vertices. The CTest now requires 1e−12 m for this fixture. The
production weld guard remains 1e−6 m.

| Tiled mesh | Old nodes | New nodes | New triangles | Retained, tiles / stator triples |
|---|---:|---:|---:|---:|
| Coarse 60° | 19,061 | 18,898 | 37,012 | 1,094 / 690 |
| Dense 60° | 40,329 | 40,694 | 80,496 | 1,184 / 756 |
| Coarse 360° | 101,784 | 102,462 | 201,972 | 5,430 / 3,150 |
| Dense 360° | 240,906 | 243,108 | 482,976 | 6,048 / 3,480 |

These are the [matched study](matched.py) controls, with a 15° minimum
angle and forced size of 1.265625 mm for the coarse sector and 1.428125 mm
for the coarse ring. The earlier seam experiment used the **sector** size
for its symmetry-matched coarse ring, hence its 112,512 nodes. Dense uses
30° and default sizing. The physical comparisons below use separate local
refinement controls. No performance ranking follows from these counts.
Keep historical benchmark datasets and their count checks paired with the
source and Tangle versions recorded in those studies.

## Independent sector refinement

[All 24 pairs](torque-refinement.csv) compare a separately drawn 60°
sliding FEMM model with one rotor and six stator instances. Both use the
fixture's nonlinear 1117 steel, 20° minimum angle, cold ordinary solves,
single-rank complex PETSc GAMG and expanded FPProc. We halve the local
diameter and arc caps together in the same radial bands on both paths.
Existing tighter limits are retained away from the AGE. The meshes are
independent, so actual AGE intervals and node counts can differ. This
checks discretisation sensitivity.

Each level covers 4.75°, 5° and 5.25° at zero current and again at
(1.25, −0.625, −0.625) A. The two centre torque columns are loaded.
The maximum is over all six pairs and includes both neighbouring angles.
All torques are full-annulus AGE integrals in N·m.

| Diameter (mm) / arc (°) | Drawing / tiled nodes | AGE intervals | Drawing 5° | Tiled 5° | Max absolute difference |
|---|---:|---:|---:|---:|---:|
| 0.8 / 0.25 | 23,992 / 25,290 | 240 / 240 | +0.000432 | −0.000281 | 0.003955 |
| 0.4 / 0.125 | 28,350 / 29,655 | 500 / 480 | −0.000359 | +0.001327 | 0.004642 |
| 0.2 / 0.0625 | 41,297 / 43,247 | 970 / 960 | +0.000105 | −0.000781 | 0.001446 |
| 0.1 / 0.03125 | 87,465 / 89,574 | 1,940 / 1,920 | −0.000538 | −0.000262 | 0.000443 |

At 5° under load the old unrefined dense tiled result was −0.017834 N·m
and the same controls with full-precision input gave −0.003082 N·m.
**Both refined solutions put the torque much closer to zero.** On the
finest meshes the loaded difference at 5° is 0.000276 N·m. At 4.75°
and 5.25° it is 0.000131 and 0.000443 N·m respectively. The maximum
difference in phase linkage on that level is 2.21e−5 Wb-turn.
All pairs fall inside the existing G5.8 AGE torque envelope of
0.02 N·m plus 15% of the larger magnitude. The runner enforces it on
the finest level. The other levels and sector linkages are diagnostics.

The centre torque changes sign on intermediate meshes. The two paths
share physics, parts of the mesher and FPProc, so close agreement does
not certify an exact zero or an asymptotic convergence rate. Use absolute
error near cancellation. For design decisions that depend on the sign,
refine the local air regions and repeat the positional sweep.

## Independent full ring

[All path and state comparisons](tangle-full-redraw.csv) use the
[existing G5.8 check](../circuit-verification.md). The independent
360° drawing and its mesh controls are unchanged. It has 249,405 nodes,
492,081 triangles and 3,000 AGE intervals. The separately refined tiled
ring has 307,272 nodes, 606,984 triangles and 2,880 intervals. It retains all
six rotor and 36 stator instances, with no field symmetry or projection.
Both tiled solvers are compared to the independent drawing at 0° and
2.5° open circuit, then at 5° with balanced current and with one local
winding reversed.

All 96 comparisons passed. The table reports the largest absolute
difference across the two tiled paths and four states. The final column
shows the largest fraction of the applicable limit, which may occur at
a different operating point.

| Quantity | Max difference | Highest fraction of limit |
|---|---:|---:|
| Gauge-adjusted A (Wb/m) | 4.44e−6 | 1.0% |
| Air B (T) | 0.01340 | 26.6% |
| Air H (A/m) | 10,664 | 26.6% |
| Coil RMS B (T) | 8.09e−5 | 23.4% |
| Circuit linkage (Wb-turn) | 2.21e−5 | 61.2% |
| Winding linkage (Wb-turn) | 2.21e−5 | 61.2% |
| Energy (J) | 0.002061 | 0.4% |
| Coenergy (J) | 0.002007 | 0.1% |
| AGE torque (N·m) | 0.005226 | 4.4% |
| Rotor torque (N·m) | 0.01399 | 31.7% |
| AGE force (N) | 0.04524 | 42.4% |
| Rotor force (N) | 0.08598 | 76.2% |

The reversal changed local B by 0.003318 T in the independent model
and 0.003254 T in the tiled solutions. The differential field error was
6.40e−5 T against a 1.995e−4 T limit. The corresponding AGE force
changes were 0.1481 and 0.1440 N. The independent test took 3,675 s
with 2,233,756 KiB peak RSS. Resource measurements include concurrent
work and are for checking the workflow bounds only.

## Full-ring circuit verification

The [two additional sweeps](tangle-circuits.csv) compare native and
materialised solutions on the **same** 243,108-node, 482,976-element
ring. The table gives maximum absolute differences over all states.
These are solver-equivalence checks. The independent drawing above
tests the separate question of mesh sensitivity.

| Sweep | States | Linkage (Wb-turn) | Force (N) | Torque (N·m) | Time (s) | Peak RSS (KiB) |
|---|---:|---:|---:|---:|---:|---:|
| Balanced | 5 | 1.32e−13 | 7.41e−10 | 6.02e−11 | 1,953 | 1,996,472 |
| Electrical | 6 | 1.19e−12 | 1.06e−9 | 5.70e−11 | 1,922 | 2,459,900 |

Both passed the existing [circuit checks](../circuit-verification.md).
The balanced sweep includes the high-current state and phase change.
Across 202,320 steel elements the high-current RMS change was 0.2123 T
with 0.01019 T RMS departure from linear scaling. The electrical sweep
uses the full-pitch winding, four open-circuit samples including the
60° repeat, a single-phase drive and an unbalanced drive.

## Cache and regression checks

[H3 version 2](../meshed-template-cache.md) rejects the old header
and keys on the Tangle writer source. Use a new path and rebuild the
session MEX. A real 19,061-node version 1 file from the previous study
failed with an unsupported-version diagnostic and kept its SHA-256.
A fresh 18,898-node cache, a reload and an uncached
control produced byte-identical six-point field exports. The new Python
module wrote a cache that the rebuilt Octave MEX read unchanged.

Both the candidate and final pinned build passed 127 enabled
non-extended CTests per backend (legacy and PETSc) after updating
exact mesh counts. Five disabled tests per configuration stayed
disabled. The extended hybrid Newton test also passed all three
points with 29,768 retained unknowns in 14 domains. Its per-label
partition keeps interfaces between separate winding regions.

A separate Triangle-default build passed 22 selected compatibility tests. Python
passed all 22 tests and Octave passed the session, motion, instancing,
tiling and authoring smoke tests. MATLAB was unavailable. A fresh
CMake fetch resolved the merged SHA and passed the strict seam, H3 and
tiled air-gap tests. The Octave source locator accepted the same SHA
without a revision override.

## Reproduction

Candidate runs used the xfemm source on top of `df7f7a3` with the
refinement driver in `4d2c0fa`. The candidate Tangle commit
`e888db6fa00b3a3a3709401cb497a83722f234fc` and fork merge
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc` have the identical Git tree
`22c604c3589e1b4a662cea8c67c08ed5db792b33`. The local checkout was
tested before updating the dependency. Start with a fresh build directory.
An existing CMake cache can retain a previous `XFEMM_TANGLE_REVISION`.

We used GCC 14.2 Release, complex PETSc 3.22.5, single-threaded OpenBLAS
and one MPI rank. The C++ build also enabled trace replay and Newton
CHOLMOD, unused by the physical comparison. Use the checked-in RNFoundry
fixtures. Neither regenerating them nor installing RNFoundry is required.

| Input | SHA-256 |
|---|---|
| radial_machine_tiled.json | `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08` |
| radial_machine_sliding.fem | `522bcf4d68b54ac444d090c2e11b0c19e1f04859287400d7acfda7701055c415` |
| CTest-generated G5.8 independent drawing | `fec45974bfa8e5ddbecf49d4384f912df051eaf07fbae25c434feccfa9f97b15` |

The sector CSV includes the hashes of each generated input. From the
xfemm root on Linux with PETSc, Python, NumPy and GNU time installed,
run the following in Bash. The default fetch uses the merged revision.
To check a local candidate, replace `-DTANGLE_PROVIDER=fetch` with
`-DTANGLE_PROVIDER=local -DTANGLE_SOURCE_DIR=/path/to/tangle`.

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export XFEMM_SOLVER_BACKEND=petsc
unset XFEMM_LEGACY_PCG_STORAGE PETSC_OPTIONS
cmake -S cfemm -B build-roundtrip -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_MESHER_BACKEND=Tangle -DTANGLE_PROVIDER=fetch \
  -DXFEMM_USE_PETSc=ON -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build-roundtrip -j2
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build-roundtrip \
    -LE extended --output-on-failure
done
mkdir -p records
for test in native_machine_g5_8_independent_full circuit_full_balanced circuit_full_electrical instanced_newton_hybrid; do
  /usr/bin/time -o "records/$test.time" -f '%e %M' timeout -k 30s 70m \
    ctest --test-dir build-roundtrip --no-tests=error -R "^$test$" -V \
    > "records/$test.log" 2>&1
  read -r seconds kib < "records/$test.time"
  test "$kib" -lt 5242880
done
python3 docs/benchmarks/torque_refinement.py records/refine --output records \
  --independent-log records/native_machine_g5_8_independent_full.log
python3 docs/benchmarks/i1_controls.py records/circuit_full_{balanced,electrical}.log \
  > records/tangle-circuits.csv
```

Use `--report-only` to recheck saved refinement exports. For the
upstream regression, run the build command in
[record_precision.cpp](https://github.com/crobarcro/tangle/blob/9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc/tests/record_precision.cpp)
from the Tangle checkout and run `./record_precision`.
