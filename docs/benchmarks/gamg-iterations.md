# Why the dense moving ring took so many GAMG iterations

[Issue #167](https://github.com/crobarcro/xfemm/issues/167) concerns the
[nine-position stator-fixed sweep](performance-guide.md#eccentric-ring-nine-positions).
The strongest evidence points to **underestimating the spectral range
of the finest-grid Chebyshev smoother**. A small population of nodes near
the sliding gap matters disproportionately on the current dense mesh.
This is a convergence effect, separate from PETSc matrix assembly time.

## A controlled test on the assembled system

Freeze the first constrained Newton system at 0°. The only change in the
last row below is the upper multiplier of the **finest** Chebyshev range,
from 1.1 to 1.45. The matrix, load, initial field, coarse spaces and
Krylov stopping criterion stay fixed within each column. The two
columns use symmetric permutations of the same system.

| First dense solve | Template CG iterations | Global CG iterations |
|---|---:|---:|
| PETSc 3.22.5 control | 287 | 366 |
| Increase finest upper multiplier | 91 | 100 |

The control uses two Chebyshev steps. With diagonal scaling, PETSc's
template estimate of the largest eigenvalue was 1.674. The smoother
targeted [0.167, 1.841]. For a degree-two Chebyshev polynomial normalised
to one at zero, the magnitude returns to one at the **sum** of these
bounds, then grows. A Rayleigh quotient of **2.200** exceeds even that
2.008 limit. The smoother alone can amplify this component. A complete
V-cycle also has coarse correction, so this does not imply divergence
of the whole solve. Raising the multiplier took the upper target to
2.427. The hierarchy itself need not be changed to recover most of the
missing convergence.

The independent diagnostic applies 100 normalised power steps from a
fixed random vector to D^(-1/2) A D^(-1/2), with D the diagonal of A.
The Rayleigh quotient bounds the maximum from below. On the dense mesh 59.75% of this vector's squared norm lies on
the 1,440 air-gap element (AGE) support nodes, including the 42 shared
with welds. Welds account for less than 1e-8 of the total. Just 144 rows
with diagonal above 8 carry 64.89%. These populations overlap. Coarse
gives 1.902 against a 1.736 estimate and a 1.910 upper target, with less
than 1e-6 of the squared norm on the AGE. This locates the difficult
mode. It does not demonstrate a defect in AGE assembly.

## Separating geometry, ordering and reuse

For the historical control, relink the same xfemm solver with Tangle
b5d51ad8639526a83576b42aee5ce1ef82d96e9b. The Tangle source difference from
9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc concerns record precision and
its test. Both take the same checked fixture. Mesh identity changes
when the mesher writes coordinates at full precision. Keep the current
pin and the [independent precision checks](tangle-roundtrip.md).

| Mesh at 0° | Nodes | Min angle | Largest diagonal | Largest positive off-diagonal | First CG | Eight solves |
|---|---:|---:|---:|---:|---:|---:|
| Historical coarse | 101,784 | 14.89° | 7.27 | 0.166 | 81 | 420 |
| Current coarse | 102,462 | 15.08° | 7.51 | 0.146 | 85 | 466 |
| Historical dense | 240,906 | 27.23° | 4.71 | 0.070 | 98 | 499 |
| Current dense | 243,108 | 4.64° | 13.81 | 2.484 | 287 | 1,700 |

The old and current dense first-step diagonal minima are both about
0.0049. The maximum-to-minimum ratio grows from about 963 to 2,827.
This measures assembled coefficient contrast, incorporating material and
triangle shape. The simultaneous geometry changes preclude attributing
the regression to a single angle. Grid and operator complexities are
almost unchanged (1.113 and about 1.28 on both meshes). All fine AGE
and weld rows have interpolation support in the control.

A second experiment keeps each of the eight original matrices, loads
and guesses fixed, including the small final correction. Each replay
uses one KSP and refreshes its operator values. It does not feed the
new solution into the following step. The unchanged template replay
must reproduce each captured vector exactly. Global replay maps both
matrix indices and all vectors into the global Cuthill–McKee order.
The physical run below allows each trajectory to evolve independently.

| Fixed 0° replay, eight solves | Control | Rebuild interpolation | GAMG estimate only | Both estimates |
|---|---:|---:|---:|---:|
| Coarse template | 466 | 466 | 486 | 492 |
| Coarse global | 421 | — | 433 | 437 |
| Dense template | 1,700 | 2,187 | 1,256 | 515 |
| Dense global | 1,628 | — | 1,298 | 542 |

Rebuilding interpolation every step leaves the first solve unchanged
and increases the dense template total. That rules out stale interpolation
as the primary cause here. Across the 134 logged linear solves all
convergence reasons were KSP_CONVERGED_RTOL. The largest true relative
residual was 6.18e-11. The largest relative 2-norm difference of any
replayed solution from its corresponding archived vector was 1.37e-11.
The old meshes are separate live controls and excluded from the latter
comparison.

For example, the dense template hierarchy stayed at
243,108 → 23,451 → 3,698 → 311 → 13. On the second system the original
and GAMG-only settings both estimated a maximum of 1.790 and needed
258 and 319 iterations respectively. Increasing both estimation limits
gave 2.200 and 85 iterations. Changing the initial estimate also changes
how PETSc smooths the tentative interpolation, even where the level
dimensions stay the same.

PETSc uses the smoothed aggregation estimate on the first solve. When
interpolation is reused, the level smoothers subsequently run their own
GMRES estimates. Both have to be considered. The experimental settings
for the full motion tests increase the inner estimation limits to 30.

```sh
export PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000 -pc_gamg_esteig_ksp_max_it 30 -mg_levels_ksp_chebyshev_esteig_steps 30"
```

The outer iteration limit and tolerance are unchanged. The finest-only
experiment uses `-mg_levels_4_ksp_chebyshev_esteig 0,0.1,0,1.45`. That
level number is specific to this five-level hierarchy. Setting the
multiplier on all smoothers gave 97 iterations on the first dense
template solve. Removing zero-strength edges alone gave 289. Disabling
aggressive coarsening gave 153, with operator complexity 1.83. A 0.02
strength threshold gave 98 but increased operator complexity to 1.90.
These are one-system probes, unsuitable for ranking by wall time.

## End-to-end validation

The nine cold positions cover 0–30° in 3.75° steps. Each uses 50 μm
stator-fixed offset and 50 μm ovality, checked 29-point nonlinear steel,
5/−2.5/−2.5 A, H1/H2 and expanded FPProc. Interpolation reuse is scoped
to a single nonlinear attempt. Sessions reuse ordering across positions.
The rejected move and unchanged warm repeat are checks outside the
nine-position totals. The peak RSS covers the complete process.

| Ring and ordering | Estimates | CG iterations | Linear s | End-to-end s | Peak MiB |
|---|---|---:|---:|---:|---:|
| Coarse template | Default | 3,945 | 119.98 | 146.99 | 311.91 |
| Coarse template | Both 30 | 4,158 | 150.07 | 178.15 | 333.04 |
| Coarse global | Default | 3,878 | 129.57 | 158.68 | 313.42 |
| Coarse global | Both 30 | 4,032 | 150.22 | 178.24 | 343.41 |
| Dense template | Default | 15,896 | 1,231.91 | 1,301.00 | 682.20 |
| Dense template | Both 30 | 4,386 | 442.84 | 519.05 | 748.23 |
| Dense global | Default | 14,499 | 1,318.44 | 1,401.67 | 683.20 |
| Dense global | Both 30 | 4,437 | 534.87 | 620.84 | 763.56 |

**Keep the defaults.** The two 30-step limits made the dense sweep
2.51× faster in template order and 2.26× faster in global order, at a
cost of 66–80 MiB of additional peak memory. On coarse they took 21%
and 12% longer respectively. More accurate bounds can cost extra setup
and broaden the smoothing range even where the original range already
works. Try the two options together for similar dense problems. The
[cheaper upper-bound guard](gamg-guard.md) has since been tested with
fresh controls on both meshes and orderings. Other geometries and
PETSc versions still need qualification.
Node count alone is a poor trigger.

All runs used 81 assemblies coarse and 79 dense, with zero retries.
The four controls reproduced the original iteration totals exactly.
Against both orders' same-mesh controls, the maximum nodal absolute
difference was 1.12e-13, the maximum force component difference
3.12e-11 N, torque difference 9.18e-13 N·m and linkage difference
1.28e-14 Wb-turn. Current and voltage matched exactly. Coordinates
matched bitwise across solvers. The unchanged repeat preserved the
field and coordinates after a rejected edit. The fixed-motion validator
also checked clearance, area, steel range and seed policy.

For each size the execution order was template control, template with
both estimates, global with both estimates, global control. Each row
ran once, serially on CPU 2 on a shared Xeon Platinum 8573C VM with
four CPUs of quota and 16 GiB RAM. Use the paired numbers here for the
comparison. The earlier precision baseline allowed concurrent processes
and took substantially longer for the same iteration counts. Host load
can still affect these single observations. Both orderings show the
same direction at each resolution.

The uninstrumented machine executable used GCC 14.2 Release and the
solver at 3a40d64, based on master fbb0fd6 after #168. The diagnostic
source and driver are at 2a54530. Input SHA-256 is
`e4370c53e86cdd147040233fc5ec9d4c59884b970cde91872b772b1979e8067b`.
The two resolutions use the same input and distinct meshing options.
The diagnostic archives cover the first pose only. Freezing a system
separates preconditioner effects from floating-point differences that
propagate into the next Newton matrix during live solves.

## Residual reporting

The investigation also uncovered stale cached RHS norms on successive
uploads into externally backed PETSc vectors. In a two-row regression,
scaling the load by eight changed the reported relative residual from
1/3 to 8/3 after the same single CG iteration. Restoring the vectors
through PETSc after upload invalidates cached norms. The test now
reports 1/3 for scales 1, 8 and 1/8. The machine diagnostic computes
the true Euclidean residual directly from A, x and b, independently
of PETSc's convergence test on the preconditioned residual. The two
ratios need not coincide. Recapturing after the upload fix produced
byte-identical matrix and vector archives for all 16 systems and identical
ordering maps. This separate reporting error cannot explain
the high iteration count on a freshly created system.

## Reproduce

Follow the [Release setup](performance-guide.md#reproduce-the-precision-baseline)
on Linux with GNU-compatible linker wrapping, static xfemm libraries
and shared complex PETSc 3.22.5 with logging and 32-bit indices. The
diagnostic target is excluded from ordinary builds. Only its executable
wraps the outer KSPSolve calls. Use one rank and a single thread as in
the precision baseline. Run from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake --build build-precision --target native_gamg_study native_machine_g5_5_test
study=docs/benchmarks/gamg_study.py
python3 -B "$study" capture gamg-check
python3 -B "$study" replay gamg-check
python3 -B "$study" analyse gamg-check
python3 -B "$study" motion gamg-check
python3 -B "$study" check gamg-check
```

For the optional historical rows use a separate source and build tree
with `-DTANGLE_PROVIDER=local -DTANGLE_SOURCE_DIR=/path/to/old/tangle`
at the revision above. Run `capture` again with the same output root and
`--historical /path/to/old/cfemm/bin/native_gamg_study`, then pass that
option to `analyse` too. The current mesh archives are untouched. For a
second series run `motion` in a fresh directory with `--reverse`.

[Step data](gamg-replay.csv) · [Mesh and interpolation data](gamg-replay-summary.csv) ·
[Motion data](gamg-motion.csv) · [Motion totals](gamg-motion-summary.csv) ·
[Driver](gamg_study.py)

The CSV cases `base`, `resolved`, `both` and `rebuild` are the control,
GAMG estimate only, both estimates and interpolation rebuild respectively.
The one-step probes are `fineonly`, `safer` (all levels), `zeros`, `mild`
(no aggressive coarsening) and `weak` (0.02 threshold).

Step columns n and nz give dimensions and stored nonzeros by PETSc level
(coarse level zero). Support suffixes 0, 1, 2, 3 denote ordinary nodes,
AGE only, weld only and both. Entries count nonzero first interpolation
weights. Columns count distinct coarse nodes touched by each group, with
overlap. Setup and application clocks are PETSc PCSetUp and PCApply
event deltas inside KSPSolve. They can overlap nested work. Diagnostic
processes overlapped on the host and include PETSc logging. Use the
separate uninstrumented motion runs for elapsed comparisons. The replay
SHA-256 identifies the first binary system with its three vectors, in
the original template order.
