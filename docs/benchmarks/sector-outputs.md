# Native machine outputs on a 60° tiled sector

[Point records](sector-outputs.csv) · [Run summaries](sector-outputs-summary.csv) ·
[C++ usage](../native-instanced-results.md#sector-conventions) ·
[Reproduction](#reproduction)

**The native query matched expanded FPProc on all 216 sector
solutions.** It cut the time spent getting winding and air-gap
outputs by 33–68× across 28 standard pairs and reduced peak process
memory by 15–51 MiB. The largest opportunity is a short linear solve.
For nonlinear solves the time saved on outputs was 3.9–6.3% of
the original total. See the [timing table](#isolated-sector-timings)
and the [ring comparison](#measured-agreement) for the effect of
rounding at the cuts.

## What a sector result means

The query reads the completed native planar DC field, maps the positioned
air-gap stencil to solver rows and reuses FPProc's harmonic calculation.
It never constructs the post-processing mesh. For a 60° periodic cut the
harmonic orders are 0, 6, 12, … . For a 60° antiperiodic cut they are
3, 9, 15, … . At the cut, the signed stencil changes as well as the
frequencies. The result records the sign and six copies. A partial gap
that cannot repeat, or an odd number of alternating sectors, fails
before harmonic integration. Circuits can still be queried without a gap.

| Output | Meaning on the sector | Equivalent ring check |
|---|---|---|
| AGE torque | Whole repeated machine, N·m | Direct comparison. Multiplying by six would count the repetition twice. |
| AGE Fx, Fy | Symmetry-implied zero resultant, N | Check cancellation on an independently solved ring. This says nothing about local traction. |
| Winding Fx, Fy | Optional Lorentz force on the modelled coils, N | Check against FPProc block integrals 11 and 12. Six rotated copies sum to zero even for alternating cuts. |
| Phase current | Original circuit current, A | Unchanged for series copies |
| Linkage and voltage | Modelled labels only, Wb-turn and V | Sum six series copies. Reversing both turns and potential preserves the linkage contribution. |
| Peak steel B | Optional unsmoothed maximum over elements with a B-H curve, T | Compare magnitudes directly. Linear cases have no such elements. |

A force example from the aligned coarse linear periodic sector at 5° is
(−0.14677, −0.04175) N on its winding labels. A zero gap resultant and
a nonzero winding force are consistent. Winding force excludes the
iron and cannot stand in for rotor pull. A local fault, eccentricity
or any excitation that breaks the declared symmetry needs a larger
model. No new sector eccentricity approximation is made here.

## Verification design

The checked-in RNFoundry-derived fixture has a 12-pole rotor and
36 slots. Each sector contains one rotor tile and six stator tiles.
The full ring has six and 36 tiles respectively, welded around the
circle, without field symmetry constraints. The reference solves
all ring unknowns independently. Its field is never generated from
the sector.

| Mesh | Sector nodes | Sector triangles | Ring nodes | Ring triangles |
|---|---:|---:|---:|---:|
| Coarse | 19,061 | 37,320 | 113,454 | 223,920 |
| Dense | 40,329 | 79,750 | 240,906 | 478,500 |

Each ring uses the same Tangle templates as its sector. The coarse
maximum size setting is 0.001265625 m for **both** extents. The
101,784-node historical coarse ring had a different size setting and
is unsuitable for this check. Every material count must multiply by
six. The ring welds the sector's distinct constraint endpoints, so
the node count grows by slightly less than six.

* The periodic fixture repeats the same magnets and phase pattern.
  For a separate antiperiodic test machine we change the sign of
  both seam constraints and the gap. The matching full ring keeps a
  periodic 360° AGE and reverses magnetisation and winding turns in
  alternate 60° copies. This is a synthetic excitation and magnet
  pattern with a different physical solution.
* Both cases use 1117 steel with and without its B-H curve. The first
  solve is cold at 5° with (1.25, −0.625, −0.625) A. Warm solves move
  to 5.25° and 11.25°, then at 11.25° apply (5, −2.5, −2.5) A,
  (−1.25, 0.5, 0.25) A and zero current. Phase imbalance repeats
  across the cuts. The final point exercises the zero-current linkage
  formula.
* Each standard sector run uses packed PCG, PETSc GAMG, or explicit
  tile condensation, with implicit tiles also included for linear
  steel. All use template ordering, H1, H2 and precision 1e−12. Each
  native run has a separate expanded FPProc control on the same
  solver path. The full-ring reference uses explicit tiles with
  packed PCG for linear steel and the AMD interface and local sparse
  Gram updates for exact Newton. All controls use one solver worker.
* The runner requires matching coordinates and potentials bit for bit
  in the paired sector exports. It checks mesh, assembly, solver,
  seed, residual, reuse and expansion diagnostics. The load and
  current differences must be zero, linkage within 1e−10 Wb-turn and
  voltage within 1e−9 V. The additional force and peak comparisons
  require absolute agreement within 1e−10 N and 1e−10 T.
* For the ring check we rotate every sector node through each of six
  angles and reverse A on odd copies for the alternating case. Each
  copy must map injectively, every ring node must be covered and
  shared endpoints can occur twice. The aligned check uses a 1e−12 m
  coordinate bound and the existing field, load and circuit limits in
  `native_qualification.py`. The full-ring winding resultant and
  peak difference must be below 1e−6 N and 1e−6 T respectively.

## Why there are two ring comparisons

The standard mesher permits the leading and trailing seam points to
differ within xfemm's 1 µm weld tolerance after rotation. The closed
ring takes one coordinate at each weld. The open sector constrains
the two endpoint potentials but keeps both coordinates. As a result,
rotating this sector does not exactly reproduce all ring triangles.
The standard ring differences are diagnostics on two slightly different
geometries. No physical acceptance threshold has been relaxed.

The benchmark-only `--sector-reference` control replaces each trailing
template seam point with the leading point rotated by one pitch before
installing either mesh. A move outside the weld tolerance is an error.
Connectivity, region counts and excitation are unchanged. This control
uses explicit tiles and requests winding force and peak steel B in
addition to the basic outputs. Some first-point linear blocks can now
share factors. The runner checks complete factor and Schur accounting
separately and requires full reuse at subsequent points. Production
meshing and welding are unchanged.

The comparison exercises sign, closure, mapping and integration.
The two solutions share the AGE physics and the two post-processors
share FPProc harmonic and wire routines. The [independent redraw
checks](../circuit-verification.md) remain necessary for physical
validation.

## Measured agreement

**All 216 native sector evaluations matched expanded FPProc** on
torque, both AGE force components and all three currents exactly.
There were 168 standard pairs and 48 aligned pairs. Coordinates and
nodal potentials were bitwise identical within every pair. The direct
query recorded zero mesh expansions. Expanded controls opened one
document per operating point. Across both resolutions the largest
linkage difference was 1.75e−15 Wb-turn and the largest voltage
difference was 2.27e−13 V. For the 48 additional winding and
peak checks the corresponding maxima were 7.90e−14 N per winding
force component and 8.14e−13 T.

The **independent ring solves** give a useful additional check. The
table shows maximum absolute differences over both seam signs and
both steel models. The standard rows include all solver paths. Aligned
rows compare explicit tile solves, with no field constraints on the
full ring. Position error measures the worst mapped node distance.
Force error is the larger component of the ring's residual net force.

| Mesh and cuts | Position, m | A, Wb/m | Torque, N·m | Force, N | Series linkage, Wb-turn |
|---|---:|---:|---:|---:|---:|
| Coarse standard | 3.17e−7 | 2.52e−8 | 2.83e−5 | 2.08e−4 | 1.54e−8 |
| Dense standard | 3.17e−7 | 2.52e−8 | 2.65e−5 | 2.08e−4 | 1.55e−8 |
| Coarse aligned | 3.45e−16 | 1.56e−12 | 3.77e−11 | 2.32e−10 | 7.46e−14 |
| Dense aligned | 3.55e−16 | 2.37e−12 | 6.96e−11 | 5.20e−10 | 7.28e−14 |

All 48 aligned comparisons passed. Peak B differed by at most
1.37e−12 T, series voltage by 1.14e−12 V and the magnitude of the
ring winding force was at most 5.67e−12 N. On the ordinary cuts some
torque and force differences exceed same-geometry tolerances. The
coordinate mismatch persists at the denser resolution. Aligning the
seams removes most of this discrepancy. Before interpreting small
residual loads, investigate consistent seam coordinates at meshing
time and validate on other tile geometries. The diagnostic change
also moves the solution itself, so these data alone cannot establish
which geometry is more accurate physically.

## Isolated sector timings

Each entry covers six points. P means periodic and AP antiperiodic. Each arrow runs from expanded FPProc to the native query. Times are seconds and peak resident memory is MiB. The last column divides the measured post-processing saving by the expanded total, holding solve time fixed. It estimates the share of time saved by the output change alone.

| Sector | Steel | Solver | Post, s | Total, s | Peak MiB | Post saving / old total |
|---|---|---|---:|---:|---:|---:|
| coarse P | linear | Packed PCG | 0.95 → 0.023 | 4.60 → 3.56 | 53.3 → 31.7 | 20.1% |
| coarse P | linear | GAMG | 1.04 → 0.021 | 6.77 → 5.93 | 68.7 → 52.9 | 15.1% |
| coarse P | linear | Explicit tiles | 1.06 → 0.030 | 6.03 → 5.25 | 73.2 → 56.1 | 17.1% |
| coarse P | linear | Implicit tiles | 0.99 → 0.020 | 2.94 → 1.62 | 63.6 → 41.1 | 32.9% |
| coarse AP | linear | Packed PCG | 1.00 → 0.030 | 4.13 → 3.29 | 52.5 → 31.6 | 23.5% |
| coarse AP | linear | GAMG | 1.31 → 0.027 | 8.68 → 6.94 | 67.3 → 51.0 | 14.8% |
| coarse AP | linear | Explicit tiles | 1.00 → 0.030 | 5.67 → 5.33 | 73.1 → 56.0 | 17.1% |
| coarse AP | linear | Implicit tiles | 1.02 → 0.023 | 3.11 → 1.89 | 65.4 → 41.2 | 32.0% |
| coarse P | nonlinear | Packed PCG | 1.04 → 0.019 | 22.80 → 22.58 | 53.8 → 33.5 | 4.5% |
| coarse P | nonlinear | GAMG | 1.33 → 0.020 | 20.83 → 18.66 | 76.2 → 53.0 | 6.3% |
| coarse P | nonlinear | Explicit tiles | 1.02 → 0.021 | 24.70 → 25.85 | 70.0 → 54.5 | 4.1% |
| coarse AP | nonlinear | Packed PCG | 1.21 → 0.032 | 22.85 → 19.72 | 56.0 → 33.3 | 5.2% |
| coarse AP | nonlinear | GAMG | 1.15 → 0.030 | 21.68 → 23.61 | 75.8 → 55.0 | 5.2% |
| coarse AP | nonlinear | Explicit tiles | 0.93 → 0.024 | 20.07 → 18.70 | 69.9 → 54.6 | 4.5% |
| dense P | linear | Packed PCG | 1.74 → 0.039 | 9.05 → 6.85 | 96.8 → 48.0 | 18.8% |
| dense P | linear | GAMG | 1.72 → 0.048 | 14.06 → 12.61 | 119.7 → 78.4 | 11.9% |
| dense P | linear | Explicit tiles | 2.08 → 0.043 | 9.65 → 8.43 | 130.2 → 83.5 | 21.2% |
| dense P | linear | Implicit tiles | 2.21 → 0.050 | 8.45 → 5.85 | 121.8 → 70.6 | 25.6% |
| dense AP | linear | Packed PCG | 1.76 → 0.052 | 7.54 → 6.24 | 94.2 → 48.2 | 22.7% |
| dense AP | linear | GAMG | 2.19 → 0.038 | 15.66 → 11.61 | 118.0 → 79.3 | 13.7% |
| dense AP | linear | Explicit tiles | 2.05 → 0.053 | 9.61 → 7.29 | 130.0 → 83.8 | 20.7% |
| dense AP | linear | Implicit tiles | 1.91 → 0.039 | 6.81 → 4.54 | 121.7 → 70.4 | 27.5% |
| dense P | nonlinear | Packed PCG | 2.19 → 0.050 | 55.50 → 46.07 | 100.2 → 51.5 | 3.9% |
| dense P | nonlinear | GAMG | 1.73 → 0.046 | 33.75 → 37.55 | 134.1 → 86.4 | 5.0% |
| dense P | nonlinear | Explicit tiles | 2.20 → 0.048 | 46.23 → 45.00 | 124.2 → 86.7 | 4.7% |
| dense AP | nonlinear | Packed PCG | 2.00 → 0.044 | 42.39 → 45.13 | 100.1 → 51.5 | 4.6% |
| dense AP | nonlinear | GAMG | 2.39 → 0.047 | 40.65 → 36.04 | 135.7 → 86.0 | 5.8% |
| dense AP | nonlinear | Explicit tiles | 2.17 → 0.042 | 45.68 → 42.39 | 124.2 → 86.4 | 4.7% |

Each standard pair uses two isolated processes on an otherwise idle
workspace, one pass per method on a shared host. P runs expanded first
and AP runs native first. These are different machines, so we do not
average the two signs as replicates. The aligned controls were run
alongside regression jobs for correctness only. Their clocks are
retained for auditing and excluded here.

The total includes setup, edits, solve, recovery and measurement.
As in the [full-ring concentric study](native-outputs.md), it stops
before per-point FPProc destruction, diagnostic storage accounting and
binary export. RSS includes the complete process. A speedup in the
post-processing column applies only to the output step. Solver
iterations and field exports matched across each pair, but solve
times varied. Total time fell in 24 pairs. It rose for coarse periodic
explicit Newton, coarse antiperiodic GAMG, dense periodic GAMG and
dense antiperiodic packed PCG, all nonlinear. For example the dense
periodic GAMG post clock fell by 1.69 s while total time rose by
3.80 s. A single pass cannot resolve a small net change reliably.

## Reproduction

Use the [full-ring build](native-outputs.md#reproduction) and its
single-threaded BLAS setup. The measured implementation and runner
are at `66b9cbb94132649c0f37e3bc94d563a555c94e11`. The build used
Release GCC 14.2, Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`,
complex PETSc 3.22.5, SuiteSparse 7.10.1, CHOLMOD 5.3.1, METIS 5.1.0
and OpenBLAS 0.3.29 on a shared Xeon Platinum 8573C host.

From the repository root with NumPy, SciPy and GNU time installed,
use a new result directory for each build. The runner can resume a
partial run using its input hashes and command records. Each process
has a 70 minute timeout and the reader checks a 5 GiB peak RSS bound.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TIME_BIN=/usr/bin/time
python3 docs/benchmarks/sector_outputs.py /tmp/sector-study
python3 docs/benchmarks/sector_outputs.py /tmp/sector-study --report-only
```

The point records contain generated input SHA-256 hashes, drives,
solver counters and all scalar values. Errors prefixed with `ring_`
use a separately solved ring. The other errors compare native and
expanded outputs on the sector. A blank comparison means it does
not apply to that row.
