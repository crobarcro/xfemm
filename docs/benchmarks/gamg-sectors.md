# When does the PETSc GAMG guard help a sector?

**Update.** The [five-repeat study](gamg-repeats.md) revisited the
slowdowns below. Compatible GAMG solves now use the guard by default
with an [opt-out](../native-multigrid.md#spectral-guard). In this report,
“default” refers to the original PETSc estimates.

The guard recovered useful time on the original
30° linear mesh and at very small clearance. It also activated on almost
every nonlinear solve, often with little effect on iteration count. The
[earlier dense moving ring](gamg-guard.md) remains a much stronger case
for it. Neither mesh size nor a high bound alone predicts a slowdown.

## A small meshing change matters

At 2 mm clearance the periodic 60° sector had 40,330 nodes with a 29.966°
minimum angle and 40,694 with the original 30° setting. On linear steel
the largest returned bound changed from 2.169 to 2.346. The first mesh
never triggered. The second triggered throughout. Compare each solver
with its own same-mesh control.

| Linear 60° sector | Default iterations | Guard iterations | Default s | Guard s |
|---|---:|---:|---:|---:|
| 29.966°, template | 266 | 266 | 15.58 | 16.21 |
| 29.966°, global | 285 | 285 | 15.82 | 15.61 |
| 30°, template | 477 | 323 | 16.85 | 14.68 |
| 30°, global | 399 | 260 | 15.12 | 13.96 |

Across the two orderings on the 30° mesh, 33% fewer iterations saved
26% of linear solution time and 10% end to end. On the 29.966°
**nonlinear** sectors including both seam signs, 199 of 203 linear
solves used explicit intervals. Iterations increased slightly from
7,572 to 7,607. A conservative upper bound can be large even when
PETSc's automatic interval works well.

## Matched results

Each row sums whole six-point series across the two orderings and the
indicated seam signs. Rows marked “both signs” include periodic and
antiperiodic cuts. All others are periodic. Each cell gives **Krylov
iterations / end-to-end seconds / maximum process MiB**. The last column
counts guarded linear solves over all linear solves on the guard path.
The [per-ordering table](gamg-sectors-summary.csv) separates every
series and includes scan, linear, assembly, post-processing and solve
times. Avoid ranking small time differences from single runs.

### Linear steel

| Sector and clearance | Nodes | Triangles | Default | Both 30 | Guard | Active |
|---|---:|---:|---:|---:|---:|---:|
| Coarse 60°, both signs, 2 mm | 19,047 | 37,302 | 1,203 / 26.87 / 70 | 1,233 / 27.75 / 70 | 1,203 / 26.10 / 71 | 0/24 |
| Dense 60°, both signs, 2 mm | 40,330 | 79,760 | 1,206 / 64.50 / 119 | 1,248 / 67.31 / 121 | 1,206 / 63.11 / 122 | 0/24 |
| Original 30° mesh, 60°, 2 mm | 40,694 | 80,496 | 876 / 31.98 / 121 | 612 / 29.97 / 120 | 583 / 28.63 / 122 | 12/12 |
| Coarse 120°, 2 mm | 37,947 | 74,604 | 803 / 29.62 / 113 | 789 / 30.31 / 111 | 803 / 29.59 / 111 | 0/12 |
| Coarse 180°, 2 mm | 56,847 | 111,906 | 934 / 51.28 / 152 | 902 / 51.84 / 153 | 934 / 51.22 / 154 | 0/12 |
| Coarse 60°, 1.35 mm | 18,951 | 37,104 | 1,548 / 17.91 / 70 | 1,018 / 16.16 / 67 | 1,051 / 15.88 / 69 | 12/12 |
| Coarse 60°, 1.45 mm | 18,962 | 37,128 | 645 / 13.66 / 69 | 649 / 13.85 / 69 | 631 / 13.17 / 70 | 10/12 |
| Coarse 60°, 1.475 mm | 18,922 | 37,050 | 593 / 12.85 / 69 | 659 / 13.49 / 69 | 595 / 12.67 / 68 | 2/12 |
| Coarse 60°, 1.485 mm | 18,944 | 37,092 | 588 / 12.80 / 70 | 598 / 13.32 / 70 | 588 / 13.00 / 70 | 0/12 |
| Coarse 60°, 4.5 mm | 19,613 | 38,400 | 760 / 14.30 / 71 | 612 / 14.31 / 72 | 621 / 13.75 / 72 | 12/12 |

### Nonlinear steel

| Sector and clearance | Nodes | Triangles | Default | Both 30 | Guard | Active |
|---|---:|---:|---:|---:|---:|---:|
| Coarse 60°, both signs, 2 mm | 19,047 | 37,302 | 7,817 / 76.24 / 77 | 7,683 / 84.22 / 84 | 7,773 / 72.46 / 72 | 197/201 |
| Dense 60°, both signs, 2 mm | 40,330 | 79,760 | 7,572 / 165.56 / 135 | 8,286 / 188.72 / 149 | 7,607 / 161.16 / 123 | 199/203 |
| Original 30° mesh, 60°, 2 mm | 40,694 | 80,496 | 3,346 / 74.41 / 135 | 3,446 / 83.25 / 148 | 3,279 / 71.60 / 124 | 108/108 |
| Coarse 120°, 2 mm | 37,947 | 74,604 | 5,267 / 99.76 / 126 | 5,069 / 109.51 / 138 | 5,264 / 96.31 / 117 | 98/100 |
| Coarse 180°, 2 mm | 56,847 | 111,906 | 5,942 / 152.42 / 167 | 5,569 / 160.53 / 192 | 5,856 / 143.10 / 158 | 96/98 |
| Coarse 60°, 1.35 mm | 18,951 | 37,104 | 7,124 / 54.87 / 77 | 5,966 / 55.04 / 84 | 6,335 / 49.27 / 72 | 110/110 |
| Coarse 60°, 1.45 mm | 18,962 | 37,128 | 4,066 / 37.40 / 77 | 4,005 / 42.58 / 85 | 4,011 / 36.26 / 72 | 102/104 |
| Coarse 60°, 1.475 mm | 18,922 | 37,050 | 4,025 / 36.95 / 77 | 4,125 / 42.34 / 84 | 4,026 / 38.24 / 72 | 101/103 |
| Coarse 60°, 1.485 mm | 18,944 | 37,092 | 4,002 / 38.23 / 77 | 3,826 / 41.70 / 84 | 3,985 / 37.09 / 71 | 111/113 |
| Coarse 60°, 4.5 mm | 19,613 | 38,400 | 3,734 / 36.80 / 78 | 3,392 / 39.84 / 85 | 3,430 / 35.04 / 74 | 89/89 |

At 1.35 mm the guard saved 10.5% of total time across the four series.
Both longer estimators together used fewer iterations than the guard
(6,984 versus 7,386) and took longer (71.20 versus 65.15 s). At 1.475 mm
the guard cost 1.13 s across four series with essentially unchanged
iterations. This is too small a sample to resolve a penalty of that size.

The 48 matched comparisons sum to 1,048.39 s by default, 1,126.04 s
with both longer estimators and 1,007.68 s guarded. The observed 3.9%
reduction against default describes this deliberately selected workload.
For nonlinear series the guard used 1,229 linear solves versus 1,237
by default. Twelve of the 24 nonlinear pairs changed Newton assembly
counts, by −5 to +3 per series. The iteration totals therefore include
changes in nonlinear convergence as well as KSP work. The 6,509 matrix
scans took 6.16 s, 0.61% of guarded time and at most 1.25% of any series.
This clock excludes other effects such as skipping spectral estimation.

## Did the interval actually change?

The 1.475 mm linear sector crossed the threshold once. With template
ordering PETSc reported the following finest-level upper endpoints in
a separate diagnostic run.

| Angle | Bound U | PETSc upper endpoint | Choice |
|---|---:|---:|---|
| 5° | 2.07280 | 1.88618 | Automatic |
| 5.25° | 2.21174 | 2.21174 | Explicit |
| 11.25° | 2.19451 | 1.88618 | Automatic again |

Global ordering returned to 1.88169 after the same intervention.
The nonlinear 2 mm case began at U = 2.000 and switched at the
second solve with U = 2.359. Across four extra runs, all 115 PETSc
views passed the interval checks and the exported coordinates and
fields reproduced the timed runs exactly. Eighteen points across the
main study activated after step zero. No live point fell below the
threshold again within that Newton attempt. The small analytical test
still covers that retention path.

## Field and output checks

All 144 series (864 points) passed the existing same-mesh gates against
both default orderings. The maximum guarded discrepancies were
3.96e−12 in nodal potential, 1.01e−9 N·m in torque and 4.02e−13 Wb-turn
in phase linkage. Phase currents, voltages and net force components
agreed exactly. Net forces vanish by symmetry in these sectors. They
give limited evidence about unbalanced magnetic pull. A fully inactive
point with a default-identical seed had to reproduce the field and
iteration count exactly.

All 288 guarded sector points also passed strict comparisons against
20 full-ring series solved separately without sector constraints.
The 60°, 120° and 180° coarse periodic sectors share the same nominal
ring controls. These are full assemblies from the same tiles, so they
test seam, AGE and solver consistency. They cannot detect a geometry
error common to both meshes. The rings used the existing tile solvers
(`tiles-seed` on linear steel, `tiles-gram` on nonlinear steel).
The linear control uses the pinned Tangle checks for first-point reuse
of identical factors and Schur blocks.

Rotate the sector through every copy and check complete node coverage
with duplication only at cuts. For antiperiodic sectors, alternate
magnet polarity and winding signs in the reference ring and alternate
the sign of the mapped field. Multiply series linkage and voltage by
the copy count, keeping phase current fixed. Compare the AGE loads
directly. Maximum discrepancies across all geometries were 3.74e−16 m
in coordinates, 1.56e−11 in nodal potential, 3.93e−10 N·m in torque,
1.15e−9 N in either force component, 1.48e−12 Wb-turn in linkage and
1.37e−12 V in voltage. Phase currents matched exactly.

## Initial recommendation for #167 before the repeats

The single runs motivated further testing. Replay the active but
unhelpful Newton matrices alongside
the 30° and narrow-clearance cases. Compare the automatic interval with
an independent spectral estimate on the same matrices, including near
misses below 2.2. Test a second PETSc release and an unrelated machine
family. Preserve explicit user smoother settings. These measurements
give no reason to make either longer estimators or this threshold
unconditional.

## What was compared

The [driver](gamg_sectors.py) uses the 12-pole, 36-slot
[tiled machine](../../mfemm/testing/radial_machine/data/radial_machine_tiled.json)
(SHA-256 `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`).
All cases are concentric. There are 12 combinations of geometry, boundary conditions and meshing settings.
Each uses the fixture's nonlinear 1117 Steel and a separate linear control
with the B–H table removed. These are solver tests on one machine family.
The earlier [moving ring](gamg-guard.md) used a different steel curve,
geometry and seed policy. Its timings are historical context only.

* Use the [precision sector meshes](precision_baseline.py) with minimum
  angle 15.006° and a 1.260825 mm tile size on coarse, or 29.966° with
  the fixture sizing on dense. Also test the original 30° setting
  (`authored`). Keep the two fine triangulations separate.
* Cut at 60° with periodic boundaries or a synthetic antiperiodic
  configuration that changes both seam and AGE signs. Also cut at 120°
  and 180° with periodic boundaries on coarse. The latter contain two
  and three complete 60° spans respectively.
* For the clearance study, leave the rotor fixed and multiply stator
  coordinates, labels and the outer AGE radius by
  `(56.5 mm + clearance) / 58.5 mm`. This scales the stator and changes
  the triangulation too. The clearance is measured between tooth tip
  and rotor, not across the sliding band alone. The 1.35 mm case
  leaves only about 24 µm in that band. Exploratory bound scans guided
  the choice of clearances around the 2.2 threshold. Exclude those scans
  from timings and avoid interpreting the activation rate as a population
  estimate.

Each comparison uses identical generated input and mesher settings.
The driver checks node and regional triangle counts and a one-to-one
coordinate match within 1 pm across both orderings. Use native compressed
assembly, H1 stiffness caching, H2 volume batching, ordinary PETSc with
GAMG interpolation reuse and expanded FPProc. Each series starts cold at
5° with (1.25, −0.625, −0.625) A. Warm-start at 5.25° and 11.25° with
the same drive. At 11.25° follow with (5, −2.5, −2.5) A, then
(−1.25, 0.5, 0.25) A and finally zero current. Problem precision and KSP
relative tolerance are 1e−12 with a 4,000-iteration cap.

Run the default PETSc estimators (`base`), both estimator limits raised
to 30 (`both`), then the [guard](gamg-guard.md) on the default settings
in template order. Reverse this sequence for global Cuthill–McKee.
Only the diagnostic executable accepts `--guard-gamg`. The guard
computes a weighted row-sum bound U on the finest Jacobi-scaled matrix,
stopping at U ≤ 2.2 or after five passes. If U still exceeds 2.2 it
sets the finest Chebyshev interval to [U/11, U] and refreshes it on
each remaining Newton solve. Every new point resets the decision,
including on warm starts.

Use one serial process per six-point series, CPU 2, one MPI rank and
one BLAS/OpenMP thread on a shared Xeon Platinum 8573C VM with a
four-CPU quota and 16 GiB RAM. End-to-end seconds charge setup once
plus all six edits, solves and output evaluations. The bound scan is
inside the solve. GNU time measures peak resident memory over the whole
process including export. One sweep per variant limits timing precision.
The two orderings are distinct controls, not repetitions. No speedup is
inferred against the historical untiled drawing.

## Reproduce

Start from `97772d8` including the master changes through `eb58362`
and the #170 lamination fix. Follow the [precision build](performance-guide.md#reproduce-the-precision-baseline)
and [diagnostic setup](gamg-iterations.md#reproduce). Use Linux, GNU
linker wrapping, GCC 14.2 Release, static xfemm, complex PETSc 3.22.5,
CHOLMOD and METIS for the ring controls, and pinned Tangle
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc`. Run from the repository
root. Use a fresh directory for each independent measurement. Reusing
the same path resumes completed series after checking inputs, arguments
and options. The three check commands reanalyse saved logs and field
exports without launching a solver.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake --build build-precision --target native_gamg_study instanced_gamg_study instanced_solver_benchmark
cfemm/bin/native_gamg_study --test-guard
python3 -B docs/benchmarks/test_native_qualification.py
study=docs/benchmarks/gamg_sectors.py
for action in run audit rings check check-audit check-rings; do
    taskset -c 2 python3 -B "$study" "$action" guard-sectors || exit 1
done
```

[Series](gamg-sectors-summary.csv) · [Operating points](gamg-sectors.csv) ·
[Guard decisions](gamg-sector-steps.csv) · [Transitions](gamg-sector-steps-summary.csv) ·
[PETSc intervals](gamg-sector-audit.csv) · [Audit totals](gamg-sector-audit-summary.csv) ·
[Ring checks](gamg-sector-ring.csv) · [Ring maxima](gamg-sector-ring-summary.csv)

Blank guard counters denote controls. Step and point numbers start at
zero. `first_active=-1` means automatic throughout a point. `late` counts
points where the first explicit interval comes after step zero.
`retained` counts subsequent solves still using explicit bounds at U ≤ 2.2.
`maximum` is the largest bound returned by the early-stopping rule.
