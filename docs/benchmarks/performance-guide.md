# Machine performance at comparable mesh sizes

## Results with round-trip Tangle coordinates

For a **six-point nonlinear full ring**, the new one-worker run with
sparse Gram elimination, AMD interface Cholesky and scalar outputs took
**73.43 s coarse and 191.93 s dense**. Which baseline you choose matters.

| Same six operating points | Coarse ring | Dense ring |
|---|---:|---:|
| Current untiled packed PCG, cold | 1,011.88 s | 3,540.87 s |
| Same tiled triangles, warm packed PCG | 294.54 s | 1,516.93 s |
| Same tiled triangles, warm PETSc GAMG | 296.96 s | 972.81 s |
| Gram + scalar vs current untiled | 13.78× | 18.45× |
| Gram + scalar vs warm packed | 4.01× | 7.90× |
| Gram + scalar vs warm GAMG | 4.04× | 5.07× |

**Read these as observed ratios for the whole workflow.** The untiled
comparison changes meshing, ordering, assembly, seed policy, equations
solved and post-processing together. Even the two warm controls include
expanded FPProc. For a solver comparison with the same outputs, compare
the warm rows with **Gram** in the table below. That took 67.09 and
232.76 s. The detailed profile shows where the work went.

The node counts agree within **0.05%** in each pair. The triangulations
differ between the two drawings. For changes within the tiled solver,
the tests require the same coordinates and regional counts. Each
configuration ran once on a shared host. Solver time varied even for
identical work, so small gains and exact rankings need repeats. The
legacy host timings are [kept separately](#cross-mesh-checks-and-historical-controls).

[Six-point data](precision-series.csv) · [Totals](precision-series-summary.csv) ·
[Motion data](precision-motion.csv) · [Motion totals](precision-motion-summary.csv) ·
[Runner](precision_baseline.py) · [Reproduction](#reproduce-the-precision-baseline) ·
[Earlier studies](#archived-performance-studies)

## Mesh pairs after the precision change

| Mesh | Path | Nodes | Triangles | Air | Steel | Coils | Magnets | Stored MiB | Expanded MiB |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse 60° | Untiled | 19,052 | 37,333 | 7,936 | 15,134 | 13,972 | 291 | 2.91 | 2.91 |
| Coarse 60° | Packed | 19,047 | 37,302 | 14,005 | 13,348 | 9,612 | 337 | 0.84 | 2.88 |
| Dense 60° | Untiled | 40,313 | 79,776 | 11,202 | 36,106 | 31,913 | 555 | 6.15 | 6.15 |
| Dense 60° | Packed | 40,330 | 79,760 | 20,270 | 33,702 | 24,810 | 978 | 1.80 | 6.12 |
| Coarse 360° | Untiled | 101,773 | 201,717 | 28,644 | 87,496 | 83,840 | 1,737 | 15.50 | 15.50 |
| Coarse 360° | Packed | 101,736 | 200,484 | 66,504 | 75,348 | 56,988 | 1,644 | 1.07 | 15.45 |
| Dense 360° | Untiled | 240,870 | 479,728 | 69,338 | 215,290 | 191,438 | 3,662 | 36.71 | 36.71 |
| Dense 360° | Packed | 240,948 | 478,548 | 121,896 | 199,872 | 150,876 | 5,904 | 2.15 | 36.68 |

**Packed** here identifies the tiled geometry common to every native
method. MiB in this table are mesh storage estimates. The timing tables
give measured peak process RSS. Tiling reduces dense ring mesh storage
from 36.68 to 2.15 MiB, but algebra and work arrays still scale with the
full field. There are six rotor and 36 stator instances on the ring,
one rotor and six stator instances on the periodic 60° sector.

The conventional drawings keep the historical 15° coarse control and
28° dense control with label diameter limits of 2.3875 mm (sector) and
2.09375 mm (ring). We searched on **counts only** after the
[Tangle precision fix](tangle-roundtrip.md). Coarse tile settings are
15.006° and 1.260825 mm for the sector, 15.03° and 1.440225 mm for
the ring. Dense tiles use 29.966° and 29.99° respectively with no size
override. These settings apply to the comparison and leave the
fixtures and production defaults unchanged.

### Reading the new tables

* Times are seconds. Total charges setup including meshing once, plus
  every point including edits, solve and output queries. Diagnostic
  binary exports are outside this clock. Setup, solve and outputs alone
  omit some point overhead. The CSV includes the mesh, ordering,
  assembly and linear clocks, work counts and first sustained crossover
  against both controls where applicable. Each ratio is control total
  divided by row total. Above one means faster.
* Use the [six drives](#reading-the-six-point-tables) in order. At
  5°, 5.25° and 11.25° the currents are (1.25, −0.625, −0.625) A.
  At 11.25° follow with (5, −2.5, −2.5), (−1.25, 0.5, 0.25) and
  zero. Linear relative permeability is 1777. The nonlinear 1117 Steel
  curve exercises saturation and can extrapolate. Use the separate
  in-range motion study for material interpretation.
* Untiled starts each point cold. Native rows use template ordering,
  stiffness caching and batched volume assembly. The first solve is
  cold with five warm starts thereafter. Packed uses legacy packed PCG.
  GAMG uses PETSc with reusable interpolation within each solve. Model
  precision is 10⁻¹². PETSc uses `-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000`.
* Linear Schur uses implicit tiles on the sector and explicit tiles on
  the ring. Newton uses exact tile elimination. AMD changes the interface
  solve to sparse Cholesky and retains the 32-column local panels.
  Gram keeps that interface and uses METIS-ordered simplicial LDL
  with sparse forward products locally. Both refactor current tangents.
  [Session options](../native-session-options.md) explain how to opt in.
* All rows measure torque, net force and three phase circuits.
  **+ scalar** queries these directly on the native field. Other rows
  open FPProc. Repeated sectors report full-machine torque and zero
  symmetry-implied net force. Neither the sector timings nor the sector
  net forces represent an eccentric full ring.

### Linear steel, six points

| Mesh | Path | Setup | Solve | Outputs | Total | Peak MiB | vs untiled | Previous | vs previous |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse 60° | Untiled | 0.50 | 5.49 | 1.14 | 7.16 | 49.7 | 1.00× | — | — |
| Coarse 60° | Packed | 0.11 | 5.82 | 1.43 | 7.42 | 53.2 | 0.97× | Untiled | 0.97× |
| Coarse 60° | GAMG | 0.13 | 10.81 | 1.62 | 12.56 | 68.7 | 0.57× | Packed | 0.59× |
| Coarse 60° | Implicit | 0.11 | 3.58 | 1.65 | 5.42 | 65.4 | 1.32× | Packed | 1.37× |
| Coarse 60° | Schur + scalar | 0.13 | 3.00 | 0.04 | 3.21 | 41.0 | 2.23× | Implicit | 1.69× |
| Dense 60° | Untiled | 1.29 | 14.56 | 2.32 | 18.23 | 85.1 | 1.00× | — | — |
| Dense 60° | Packed | 0.25 | 18.02 | 4.71 | 23.17 | 93.6 | 0.79× | Untiled | 0.79× |
| Dense 60° | GAMG | 0.31 | 20.17 | 2.83 | 23.32 | 113.0 | 0.78× | Packed | 0.99× |
| Dense 60° | Implicit | 0.31 | 12.47 | 4.50 | 17.45 | 122.0 | 1.04× | Packed | 1.33× |
| Dense 60° | Schur + scalar | 0.21 | 9.58 | 0.07 | 9.98 | 70.4 | 1.83× | Implicit | 1.75× |
| Coarse 360° | Untiled | 3.20 | 74.24 | 7.16 | 85.08 | 209.7 | 1.00× | — | — |
| Coarse 360° | Packed | 0.16 | 46.96 | 9.91 | 57.34 | 206.6 | 1.48× | Untiled | 1.48× |
| Coarse 360° | GAMG | 0.10 | 37.55 | 9.26 | 46.93 | 252.7 | 1.81× | Packed | 1.22× |
| Coarse 360° | Explicit | 0.10 | 30.79 | 10.42 | 41.66 | 294.9 | 2.04× | Packed | 1.38× |
| Coarse 360° | Schur + scalar | 0.10 | 31.71 | 0.45 | 32.56 | 184.3 | 2.61× | Explicit | 1.28× |
| Dense 360° | Untiled | 7.75 | 348.73 | 34.37 | 393.07 | 432.7 | 1.00× | — | — |
| Dense 360° | Packed | 0.22 | 193.86 | 32.25 | 227.22 | 464.6 | 1.73× | Untiled | 1.73× |
| Dense 360° | GAMG | 0.30 | 308.12 | 36.39 | 344.82 | 590.8 | 1.14× | Packed | 0.66× |
| Dense 360° | Explicit | 0.23 | 73.94 | 33.00 | 108.16 | 620.1 | 3.63× | Packed | 2.10× |
| Dense 360° | Schur + scalar | 0.28 | 73.81 | 0.81 | 75.72 | 361.3 | 5.19× | Explicit | 1.43× |

For linear problems the initial factorisation can dominate a short
series. On the dense ring the explicit solve clock fell to 73.94 s
from 193.86 s with warm packed PCG. FPProc then cost 33.00 s. The
scalar query took 0.81 s on the same recovered fields.

### Nonlinear steel, six points

| Mesh | Path | Setup | Solve | Outputs | Total | Peak MiB | vs untiled | Previous | vs previous |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse 60° | Untiled | 0.64 | 78.78 | 1.34 | 80.84 | 58.7 | 1.00× | — | — |
| Coarse 60° | Packed | 0.12 | 40.16 | 1.74 | 42.07 | 55.9 | 1.92× | Untiled | 1.92× |
| Coarse 60° | GAMG | 0.12 | 42.83 | 1.93 | 44.88 | 76.7 | 1.80× | Packed | 0.94× |
| Coarse 60° | Newton | 0.12 | 37.66 | 1.71 | 39.57 | 69.0 | 2.04× | Packed | 1.06× |
| Coarse 60° | GAMG + scalar | 0.09 | 30.40 | 0.05 | 30.55 | 54.7 | 2.65× | GAMG | 1.47× |
| Coarse 60° | AMD | 0.09 | 30.10 | 1.83 | 32.09 | 74.8 | 2.52× | Newton | 1.23× |
| Coarse 60° | AMD + scalar | 0.13 | 29.14 | 0.03 | 29.36 | 67.9 | 2.75× | AMD | 1.09× |
| Dense 60° | Untiled | 1.59 | 173.66 | 3.76 | 179.17 | 117.1 | 1.00× | — | — |
| Dense 60° | Packed | 0.19 | 103.04 | 4.29 | 107.70 | 95.0 | 1.66× | Untiled | 1.66× |
| Dense 60° | GAMG | 0.23 | 84.07 | 3.83 | 88.14 | 134.5 | 2.03× | Packed | 1.22× |
| Dense 60° | Newton | 0.23 | 108.26 | 4.68 | 113.35 | 124.0 | 1.58× | Packed | 0.95× |
| Dense 60° | GAMG + scalar | 0.19 | 94.60 | 0.13 | 94.96 | 86.6 | 1.89× | GAMG | 0.93× |
| Dense 60° | AMD | 0.23 | 106.90 | 5.17 | 112.47 | 132.5 | 1.59× | Newton | 1.01× |
| Dense 60° | AMD + scalar | 0.18 | 69.99 | 0.08 | 70.35 | 102.3 | 2.55× | AMD | 1.60× |
| Coarse 360° | Untiled | 5.79 | 989.21 | 16.07 | 1011.88 | 252.9 | 1.00× | — | — |
| Coarse 360° | Packed | 0.14 | 280.30 | 13.74 | 294.54 | 207.5 | 3.44× | Untiled | 3.44× |
| Coarse 360° | GAMG | 0.11 | 284.38 | 12.46 | 296.96 | 298.3 | 3.41× | Packed | 0.99× |
| Coarse 360° | AMD | 0.18 | 98.23 | 14.12 | 113.13 | 278.6 | 8.94× | Packed | 2.60× |
| Coarse 360° | Gram | 0.10 | 53.61 | 13.10 | 67.09 | 274.3 | 15.08× | AMD | 1.69× |
| Coarse 360° | Gram + scalar | 0.11 | 72.37 | 0.56 | 73.43 | 191.4 | 13.78× | Gram | 0.91× |
| Dense 360° | Untiled | 21.94 | 3468.45 | 48.43 | 3540.87 | 653.4 | 1.00× | — | — |
| Dense 360° | Packed | 0.31 | 1463.16 | 52.40 | 1516.93 | 479.3 | 2.33× | Untiled | 2.33× |
| Dense 360° | GAMG | 0.36 | 930.52 | 41.91 | 972.81 | 681.8 | 3.64× | Packed | 1.56× |
| Dense 360° | AMD | 0.27 | 378.41 | 36.03 | 415.63 | 619.7 | 8.52× | Packed | 3.65× |
| Dense 360° | Gram | 0.28 | 182.34 | 48.97 | 232.76 | 592.3 | 15.21× | AMD | 1.79× |
| Dense 360° | Gram + scalar | 0.54 | 188.59 | 1.58 | 191.93 | 358.5 | 18.45× | Gram | 1.21× |

For small sectors keep GAMG and AMD as alternatives. On the dense
sector AMD with FPProc took 112.47 s against GAMG's 88.14 s. AMD with
scalar queries took 70.35 s. Its solve clock alone changed from 106.90
to 69.99 s despite identical fields, so attributing that entire gain to
post-processing would be misleading. On the coarse ring Gram's scalar
query cut the output clock from 13.10 to 0.56 s and peak RSS from
274.3 to 191.4 MiB. Its solve clock grew by 18.76 s and its total grew
by 6.34 s. This illustrates the size of the timing uncertainty.

### Eccentric ring, nine positions

| Mesh | Path | Setup | Edit | Solve | Outputs | Total | Peak MiB | vs best GAMG | Mean incl setup |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse | Template GAMG | 0.15 | 9.89 | 375.85 | 21.91 | 407.81 | 314.5 | 1.00× | 45.31 |
| Coarse | Global GAMG | 0.12 | 9.38 | 377.21 | 20.84 | 407.55 | 313.0 | 1.00× | 45.28 |
| Coarse | AMD | 0.11 | 8.77 | 105.15 | 15.30 | 129.32 | 301.7 | 3.15× | 14.37 |
| Coarse | Gram | 0.09 | 11.37 | 113.21 | 21.27 | 145.94 | 295.4 | 2.79× | 16.22 |
| Coarse | Gram + scalar | 0.14 | 10.39 | 83.58 | 1.19 | 95.30 | 206.2 | 4.28× | 10.59 |
| Dense | Template GAMG | 0.25 | 37.94 | 3427.50 | 65.74 | 3531.43 | 685.7 | 0.61× | 392.38 |
| Dense | Global GAMG | 0.19 | 23.36 | 2071.23 | 42.52 | 2137.30 | 652.7 | 1.00× | 237.48 |
| Dense | AMD | 0.25 | 35.44 | 546.07 | 58.35 | 640.10 | 595.2 | 3.34× | 71.12 |
| Dense | Gram | 0.21 | 32.88 | 205.71 | 51.34 | 290.14 | 597.6 | 7.37× | 32.24 |
| Dense | Gram + scalar | 0.22 | 30.98 | 151.80 | 2.27 | 185.28 | 350.8 | 11.54× | 20.59 |

The denominator uses the faster GAMG ordering at each size. On the
dense ring template GAMG needed 15,896 linear iterations across 79
assemblies, versus 4,033 across 79 in the [archived study](newton-amd-summary.csv).
Global ordering still needed 14,499 iterations on these same new
triangles. The [#167 replay and paired sweeps](gamg-iterations.md) traced most
of the excess to an underestimated spectral range in the finest
Chebyshev smoother. Increasing both PETSc estimation limits to 30
reduced the dense counts to 4,386 template and 4,437 global. Against
fresh serial controls this cut end-to-end time from 1,301 to 519 s
and from 1,402 to 621 s respectively. Coarse runs slowed by 12–21%
and both sizes used more memory. The defaults remain unchanged.

The [adaptive upper-bound experiment](gamg-guard.md) subsequently
repeated all controls on the same meshes. In that series the guard cut
dense template time from 1,562 to 550 s and dense global from 1,496 to
600 s. Both guarded runs peaked near 610 MiB. Against the two 30-step
estimators in that same series the guard saved 17% in template order
and tied in global order, using 116–154 MiB less peak memory. On coarse
it left the default fields and iteration counts unchanged. These measurements used the diagnostic guard.

The [sector qualification](gamg-sectors.md) found much smaller gains.
Across both orderings, the original 30° linear 60° sector went from
876 to 583 iterations and 31.98 to 28.63 s. On the calibrated 29.966°
linear mesh the guard stayed inactive. On that mesh with nonlinear steel
and both seam signs, it intervened on 199 of 203 solves while iterations
rose from 7,572 to 7,607. At 1.35 mm clearance the four coarse series
together went from 72.78 to 65.15 s. Mesh size and activation alone do
not predict the benefit. Compare within each geometry using the same
steel, seed policy and outputs.

The [five-repeat study](gamg-repeats.md) revisited all 11 slower
configurations and three other worst cases. The original 11 together
took 0.9% less time with the guard over five rounds. The worst paired
median penalty was 4.08%. On PETSc 3.22+ the guard is now enabled for
[compatible CG/GAMG solves](../native-multigrid.md#spectral-guard).
For historical controls add `-xfemm_gamg_guard false` to PETSC_OPTIONS
before PETSc initializes. The solver and preconditioner defaults
themselves are unchanged.

In the original precision series, the global control ran later under
lighter load. Its 8.8% reduction in iterations cannot explain its
entire 39.5% wall-time improvement. Coarse counts were 3,945 template
and 3,878 global. The direct methods used 81 assemblies coarse and 80
dense. Dense Gram local work fell to 85.67 s from 423.11 s with
panels, while assembly stayed near 42 s. With the same Gram field
the native output query cost 2.27 s against 51.34 s in FPProc.
The two solve clocks also differed by almost 54 s.

Use the [fixed-offset recipe](fixed-motion.md) on a separate mesh
shared by all five paths at each resolution. The coarse ring has
102,462 nodes and 5,430 retained rows, the dense ring 243,108 and
6,048. There is no untiled timing for this distorted geometry.
The stator-fixed offset is +50 µm in x with 50 µm two-lobed rotor
ovality at 22.5°. The drive is (5, −2.5, −2.5) A. Advance by 3.75°
from 0° through 30°. Physical motion invalidates the warm field at
each step. The clearance rejection and unchanged warm repeat verify
state handling outside the nine timed points. The 29-point annealed
carbon steel curve and bonded NdFeB 10 MGOe magnet keep the trial and
converged steel fields within the checked B-H range. The runner checks
both material libraries and monotonicity of the natural cubic spline.

### Inside the direct Newton solves

| Mesh | Path | Assembly | Extract | Local | Convert | Analyse | Factor | Load | Schur | Insert | Stage | Interface | Recover |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Coarse 60° | AMD | 12.22 | 0.56 | 11.12 | — | — | 4.03 | 0.13 | 5.78 | 0.62 | 0.07 | 3.16 | 0.12 |
| Dense 60° | AMD | 40.72 | 1.82 | 53.85 | — | — | 23.96 | 0.63 | 27.11 | 0.95 | 0.15 | 4.98 | 0.61 |
| Coarse 360° | AMD | 12.45 | 4.37 | 55.85 | — | — | 18.85 | 0.87 | 31.20 | 2.74 | 0.40 | 9.05 | 0.75 |
| Coarse 360° | Gram | 9.85 | 3.70 | 18.95 | 0.57 | 0.94 | 5.01 | 0.53 | 9.61 | 1.63 | 0.28 | 7.93 | 0.60 |
| Dense 360° | AMD | 29.88 | 12.21 | 292.07 | — | — | 144.69 | 3.39 | 133.52 | 3.88 | 0.89 | 14.85 | 3.34 |
| Dense 360° | Gram | 36.83 | 14.17 | 78.09 | 1.89 | 6.08 | 26.07 | 2.40 | 35.71 | 3.98 | 1.01 | 17.56 | 3.02 |
| Coarse moving | AMD | 13.51 | 4.76 | 58.35 | — | — | 21.19 | 0.90 | 30.61 | 2.73 | 0.43 | 11.63 | 0.87 |
| Coarse moving | Gram | 21.62 | 7.85 | 39.69 | 1.22 | 1.36 | 9.39 | 1.12 | 21.31 | 3.72 | 0.68 | 17.69 | 1.15 |
| Dense moving | AMD | 42.32 | 16.79 | 423.11 | — | — | 212.96 | 5.46 | 188.85 | 5.98 | 1.33 | 21.11 | 4.46 |
| Dense moving | Gram | 41.75 | 16.69 | 85.67 | 2.07 | 3.69 | 29.60 | 2.75 | 40.71 | 4.59 | 1.20 | 19.61 | 3.46 |

Read **Local** as the parent clock. It includes conversion, symbolic
analysis or pattern reuse, factorisation, the load solve, local Schur
work, insertion into the retained equations, staging for recovery and
unitemised overhead. The panel factor clock combines symbolic and
numerical work. Its Schur clock sums panel solves and updates. On Gram,
Factor is numeric including pivot checks, Schur includes sparse forward
solves and products, and the CSV's `factor_s` sums Analyse and Factor.
Extraction and local boundary indexing precede Local. Interface is the
reduced solve. Matrix assembly, retained system construction and final
recovery have separate clocks. These are selected components of solve
time. Avoid summing parents and children.

On the dense concentric ring with FPProc, local elimination fell from
292.07 to 78.09 s. Factorisation and the Schur products explain most
of this. At 35.71 s the sparse products alone now cost about as much
as full assembly (36.83 s). Extracting local blocks cost 14.17 s,
compared with 17.56 s solving the interface.

The [follow-up on sparse Gram products and extraction](gram-study.md)
used fresh serial controls and the same fields. Mean total seconds
across two method orders are shown below. The moving comparison for
reach alone used its own controls. Compare within each pair only.

| Nonlinear ring | Control | Reach alone | Change | Control | Reach + runs + row plan | Change |
|---|---:|---:|---:|---:|---:|---:|
| Coarse, six points | 35.69 | 32.70 | −8.4% | 35.69 | 31.84 | −10.8% |
| Dense, six points | 61.22 | 58.62 | −4.2% | 61.22 | 63.82 | +4.2% |
| Coarse, nine positions | 55.74 | 51.73 | −7.2% | 51.64 | 55.63 | +7.7% |
| Dense, nine positions | 110.00 | 105.45 | −4.1% | 136.51 | 133.38 | −2.3% |

Reach visits only pivot rows reachable from a coupling column in the
current LDL factor. It won seven of eight comparisons, with one loss on
the coarse moving ring. On the dense six-point sweep it visited 1.86%
of the full scan while preserving all 2.32 billion scalar products.
Grouping consecutive products and reusing row destinations together
with reach reduced extraction and Gram time but did not consistently
reduce total time. The row plan alone held 4.93 MiB per dense concentric
simulation. The next study expanded this comparison to six method orders.

### Fused sparse traversal

**Keep the existing Gram default.** In the [six-order comparison](gram-fused.md),
the fused traversal visited only the rows needed by each coupling column
and applied its products immediately. It won 8 of 24 paired sweep comparisons
against the full scan. The two-pass version, which separates propagation
and products, had lower average total times than fusion on all four workloads.

Mean end-to-end seconds for fresh runs on the same triangles follow.
The final column measures the change from scan to fused traversal.
A negative number means less time.

| Nonlinear ring | Original scan | Two-pass traversal | Fused traversal | Fused vs scan |
|---|---:|---:|---:|---:|
| Coarse, six points | 27.36 | 26.72 | 26.89 | −1.75% |
| Dense, six points | 64.06 | 65.95 | 68.52 | +6.98% |
| Coarse, nine positions | 46.34 | 47.09 | 49.65 | +7.14% |
| Dense, nine positions | 104.57 | 98.82 | 106.75 | +2.09% |

The dense eccentric sweep was the strongest case for two passes. It beat
the scan in all six orders, averaging 5.50% less time. Other workloads
were mixed. To separate kernel costs from variation elsewhere in the
solve, we also replayed 4,368 identical local systems from the concentric
sweeps. Fused Gram time fell by 8.1% coarse and 11.9% dense against the
scan, yet exceeded the two-pass time by 6.9% and 8.0%. The next study isolates the effect of
those diagnostic clocks.

### Two-pass traversal without internal profiling

The [two-pass comparison](gram-two-pass.md) reran each method in all
six orders. The new option removes the inner timers and work counters.
The two sparse methods otherwise use the same implementation. Times
below are mean end-to-end seconds for fresh processes on the same
triangles. Negative changes mean less time.

| Nonlinear ring | Scan | Profiled two-pass | Unprofiled two-pass | Unprofiled vs scan | Unprofiled vs profiled |
|---|---:|---:|---:|---:|---:|
| Coarse, six points | 27.76 | 26.85 | 28.41 | +2.33% | +5.82% |
| Dense, six points | 57.82 | 53.99 | 53.64 | −7.23% | −0.65% |
| Coarse, nine positions | 49.33 | 49.93 | 47.58 | −3.55% | −4.70% |
| Dense, nine positions | 99.80 | 97.79 | 95.21 | −4.61% | −2.64% |

The unprofiled method beat the scan in 11 of 12 dense sweeps. Removing
profiling alone won just 11 of 24 comparisons across both resolutions.
Replaying identical local matrices reduced Gram time against the scan
by 16.8% coarse and 15.4% dense. Compared with the profiled version,
the same replay took 4.1% less time coarse and 1.8% more dense.
The evidence favours sparse traversal for these dense rings. Keep the
existing default until other geometries have been tested. Both variants
are opt-in benchmark options and inner parallelism remains optional.

### Checks against identical triangles

| Case | Field | Torque | Fx | Fy | Linkage | Voltage |
|---|---:|---:|---:|---:|---:|---:|
| Coarse 60° linear | 7.16e-13 | 1.30e-10 | 0.00e+00 | 0.00e+00 | 2.77e-13 | 2.84e-13 |
| Dense 60° linear | 1.13e-12 | 1.42e-10 | 0.00e+00 | 0.00e+00 | 6.73e-14 | 3.41e-13 |
| Coarse 360° linear | 3.52e-13 | 9.98e-11 | 4.71e-09 | 3.14e-09 | 8.76e-13 | 9.09e-13 |
| Dense 360° linear | 7.29e-13 | 3.53e-11 | 1.96e-09 | 2.59e-09 | 9.58e-13 | 9.09e-13 |
| Coarse 60° nonlinear | 1.79e-12 | 4.71e-12 | 0.00e+00 | 0.00e+00 | 6.49e-15 | 2.84e-13 |
| Dense 60° nonlinear | 1.38e-12 | 6.66e-12 | 0.00e+00 | 0.00e+00 | 8.45e-15 | 3.41e-13 |
| Coarse 360° nonlinear | 5.07e-13 | 1.92e-12 | 9.05e-11 | 9.16e-11 | 1.42e-14 | 9.09e-13 |
| Dense 360° nonlinear | 6.94e-13 | 3.81e-12 | 9.30e-11 | 1.11e-10 | 3.31e-14 | 9.09e-13 |
| Coarse moving | 7.48e-14 | 3.14e-13 | 2.28e-11 | 2.97e-11 | 1.09e-14 | 4.55e-13 |
| Dense moving | 1.01e-13 | 9.25e-13 | 2.54e-11 | 2.93e-11 | 1.68e-14 | 2.27e-12 |

These are maximum absolute differences across points and compared
methods. The control is the warm packed field on concentric meshes
and template GAMG for motion. Units are Wb/m for planar A, N m for torque, N
for force, Wb turns for linkage and V for voltage. The existing
[acceptance checks](native_qualification.py) apply after matching the
node sets bijectively. For each scalar/FPProc pair we also require
bitwise-identical coordinates and fields, unchanged iterations and
air-gap loads, exact currents, linkage within 10⁻¹⁰, voltage within
10⁻⁹ and zero native expansions.

### Cross-mesh checks and historical controls

| Mesh and steel | Old seconds | Old MiB | Δ Torque | Δ Fx | Δ Fy | Δ Linkage | Δ Voltage |
|---|---:|---:|---:|---:|---:|---:|---:|
| Coarse 60° linear | 8.81 | 47.8 | 0.168 | 0 | 0 | 0.000121 | 5.68e-13 |
| Dense 60° linear | 21.19 | 82.5 | 0.0228 | 0 | 0 | 1.68e-05 | 4.55e-13 |
| Coarse 360° linear | 137.18 | 206.9 | 0.215 | 0.293 | 0.431 | 0.00136 | 9.09e-13 |
| Dense 360° linear | 429.70 | 432.0 | 0.0169 | 0.756 | 0.141 | 4.72e-05 | 1.82e-12 |
| Coarse 60° nonlinear | 88.81 | 55.6 | 0.165 | 0 | 0 | 6.28e-05 | 5.68e-13 |
| Dense 60° nonlinear | 193.20 | 117.4 | 0.0238 | 0 | 0 | 9.73e-06 | 4.55e-13 |
| Coarse 360° nonlinear | 1338.77 | 251.6 | 0.209 | 0.288 | 0.482 | 0.00118 | 9.09e-13 |
| Dense 360° nonlinear | 4217.50 | 529.1 | 0.0211 | 0.752 | 0.147 | 4.25e-05 | 1.82e-12 |

Δ columns give maximum absolute differences between the tiled packed
and the current untiled sweep, with the same units as above. There is
no nodewise comparison across independent meshes. The tiled air region
gets more elements and the coils fewer. Even at matched node count,
the two drawings have different discretisation errors. Dense torque
differences shrink considerably. Force differences near a cancelling
resultant need a separate [redraw and refinement check](tangle-roundtrip.md).

**Old** is the mean time and larger RSS of the two archived
[bugfixed pre-instancing runs](history/README.md), including the AGE,
circuit and linked PCG corrections. All eight current untiled drawing
hashes and binary exports of coordinates and six fields matched both
archived orders exactly. This validates the numerical link to the old
control. The wall clocks come from different runs under different
loads. Dividing them would confound host variation with solver changes.

### Reproduce the precision baseline

Use the new runner from this checkout. It verifies drawing and exported
field hashes against the archive, actual mesh counts, operating points,
solver status, warm seed use, material counts, numerical equivalence and
the nesting of the local clocks. Preserve the results directory and
relative path for validation. The six-point lanes resume from matching
command and input markers. The motion lane reruns all ten processes.
Use a fresh directory after changing binaries. The report reads raw files
without regenerating inputs.

The solver was built from master `7cc21b3` plus profiling commit
`45d4d2c`. The untiled lane started on master during the profiler build.
Its conventional path is unchanged. The pinned Tangle revision is
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc`, with round-trip coordinates
and template cache format 2. No persistent template cache was supplied.
The runner uses the [checked-in drawings](../../mfemm/testing/radial_machine/FIXTURE_PROVENANCE.md)
and records SHA-256 for the exact generated inputs. Dependencies include
Python with NumPy and SciPy, GNU time and timeout, a complex PETSc build
and SuiteSparse with Supernodal CHOLMOD and METIS.

```bash
cmake -G Ninja -S cfemm -B build-precision -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DTANGLE_PROVIDER=fetch -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON \
  -DXFEMM_ENABLE_NEWTON_CHOLMOD=ON -DXFEMM_ENABLE_TRACE_REPLAY=ON
cmake --build build-precision --target instanced_solver_benchmark native_machine_g5_5_test
python3 -B docs/benchmarks/test_native_qualification.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
runner=docs/benchmarks/precision_baseline.py
root=precision-results
for lane in main ordinary condensed motion; do
  python3 -B "$runner" "$lane" "$root" || exit 1
done
python3 -B "$runner" report "$root" --output "$root/tables"
```

The commands above serialize the lanes for timing on a quiet host. The
reported run overlapped up to four single-worker lanes on a shared Xeon
Platinum 8573C VM with four CPUs of quota and 16 GiB. It used GCC 14.2,
Release (`-O3 -DNDEBUG`), PETSc 3.22.5 complex, one MPI rank, CHOLMOD
5.3.1 and one BLAS/OpenMP thread. Each sweep has its own process and
GNU time peak RSS, including verification and exports. The 70-minute
limit applies per process. Low-priority binding builds and tests ran
during parts of the dense controls. No affinity was set. Run each lane
once in separate shells for concurrent throughput. The extra AMD
sector pairs were run after the other condensed cases. The two global-ordering
motion controls ran together after the original four lanes. This is one
observation per configuration. For close calls, repeat in both orders
on an idle machine.

## Archived performance studies

All tables below retain their original sources, mesh settings and timing
controls. References to “current” or “today” below are relative to each
study. For the post-merge comparisons use the tables above.

**With scalar machine outputs, the six-point nonlinear full ring took
23.95 s coarse and 52.13 s dense** using one worker. These are 55.9×
and 80.9× faster than [corrected pre-instancing xfemm](#six-point-scalar-outputs)
at comparable resolution. They include all preceding solver changes.
The [native output query](native-outputs.md) removed about
17–19% of full-ring time on the output clock and reduced peak process
memory by 30–39%. It leaves the default solver and expanded FPProc
available.

**On the 60° sector**, the best six-point nonlinear times came from warm
GAMG, with gains of 5.44× coarse and 5.66× dense over historical xfemm.
[Sector mesh counts and timings](#sector-over-six-points) include the
linear cases where implicit condensation won.

**On today's full ring, native tiling cut median solve time by 26% on
the coarse mesh and 16% on the dense mesh.** Peak process memory fell
54% and 51%. These are loaded cold solves with packed PCG. Each pair
has nearly the same number of unknowns.

| Full ring, 1.25 A | Coarse untiled → native | Dense untiled → native |
|---|---:|---:|
| Nodes | 101,773 → 101,784 | 240,870 → 240,906 |
| Median meshing time | 1.964 → 0.026 s | 5.280 → 0.053 s |
| Median solve time | 26.41 → 19.60 s | 82.92 → 70.02 s |
| Highest peak RSS | 154.9 → 71.5 MiB | 298.3 → 145.9 MiB |

**Where did the savings come from?** Meshing two templates removes most
of the triangulation work. Even expanding those tiles to ordinary solver
arrays reduced median solve time by 25% coarse and 21% dense versus
the untiled drawings. On the same triangles, keeping the mesh native
mainly saved memory. The native solve was 1.5% faster than expanded
coarse and 7.5% slower dense. Timings overlap on this shared host.
Native beat untiled in six of six coarse and five of six dense runs.

**In the earlier single-pass study**, cached explicit tiles paid back by point two
on both linear rings. Warm exact tiles beat the best ordinary nonlinear
ring method by 19% coarse and 16% dense. Warm GAMG won both nonlinear
sectors. The eccentric ring results below show why resolution and the
choice of control matter.

**On the dense eccentric ring**, the [packed nine-position comparison](packed-boundary.md)
includes both PETSc air-gap preallocation and sparse fixed-boundary
elimination. Serial exact Newton finished 14–22% sooner than the fastest
ordinary solver. The two-worker experiment saved another 15–16% against
serial exact. On the [coarse ring](coarse-packed-boundary.md) the helper
took 5.7% longer / 2.8% less. Keep it opt-in, particularly where an
outer optimisation already runs simulations in parallel.

**With optional AMD Cholesky**, the [live nine-position study](newton-amd.md)
reduced the mean end-to-end time of serial exact Newton from 128.04 to
68.78 s coarse and from 330.06 to 215.77 s dense. These are savings of
46.3% and 34.6% on matched meshes. The [earlier replay](trace-replay.md)
timed only the reduced equations. The default solver is unchanged.

[5 A storage replay](#did-the-earlier-speedup-reproduce) ·
[Cold results](#loaded-cold-solves-zero-current-and-saturation) ·
[Solver changes](#solver-and-assembly-changes) ·
[Accuracy](#what-equal-node-counts-leave-out) ·
[Repeated solves](#reading-the-six-point-tables) ·
[Motion](#eccentric-ring-over-nine-positions) ·
[Techniques](#what-changed) · [Reproduction](#reproduce)

The [earlier measurements](https://github.com/crobarcro/xfemm/blob/338b73356c84952d7dc9e2a39f771ccd75b30053/docs/benchmarks/performance-guide.md)
remain available for historical studies and combinations with no
matched backfill. The old comparison of a 101,773-node conventional ring
with 240,906 tiled nodes mixed mesh refinement with solver changes.
The new pairs differ by less than 0.05% in node count. Equal counts
alone do not guarantee equal accuracy, particularly for torque.

## From pre-instancing xfemm to the current solver

**In the original comparison, dense nonlinear runs went from 70.3
minutes to 4.8 minutes.** On identical untiled triangles, current xfemm took
20.7 minutes. Warm native GAMG took 6.6
minutes on the comparable tiled mesh. Warm exact tiles brought that to
4.8 minutes. This last step saved 28% and used 135 MiB less peak memory
than warm GAMG. The complete gain includes meshing, changes to the
linear solver, the distribution of elements, ordering, reuse and the
choice of nonlinear algorithm.

The historical control is the parent of the first instancing merge,
`1325153`, with selected air-gap, winding and PCG corrections. It uses
linked PCG. Current untiled uses packed PCG on **exactly the same mesh**.
Both use the same client, pinned Tangle, compiler and settings. Warm and
condensed use the same welded mesh as each other. Each comparison runs
[the same six points](#reading-the-six-point-tables) at 10⁻¹² precision,
including saturation and a reversed asymmetric load for nonlinear steel.

Each cell gives **mean total seconds / highest peak MiB** across two
isolated runs, one in each order. Total includes meshing, setup, all
solves and post-processing. Gains divide mean historical time by each
new mean time. The last column measures the extra cost or saving of the
condensed configuration against the warm ordinary one, on identical
tiled triangles. These are comparisons of complete configurations.
On linear rings the cached tiles start each field cold. On nonlinear
machines the change also switches from GAMG to a retained Newton system.

### Full ring over six points

| Steel · mesh | Historical | Current untiled | Warm native | Condensed | Untiled gain | Warm gain | Condensed gain | Condensed time vs warm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| linear · coarse | 137.18 / 207 | 58.64 / 207 | 31.71 / 198 | 24.23 / 298 | 2.34× | 4.33× | 5.66× | -23.6% |
| linear · dense | 429.70 / 432 | 170.02 / 432 | 100.47 / 461 | 56.77 / 625 | 2.53× | 4.28× | 7.57× | -43.5% |
| nonlinear · coarse | 1338.77 / 252 | 424.81 / 251 | 149.00 / 317 | 107.60 / 264 | 3.15× | 8.99× | 12.44× | -27.8% |
| nonlinear · dense | 4217.50 / 529 | 1244.75 / 653 | 397.90 / 745 | 287.90 / 610 | 3.39× | 10.60× | 14.65× | -27.6% |

In the two execution orders, nonlinear ring speedups against historical
xfemm were 11.57–13.39× coarse and 13.08–16.28× dense. The historical dense run
took 3,838 and 4,597 seconds in the two orders. Warm exact tiles took
293 and 282 seconds. The shared host varied considerably. Two runs
give the direction and scale, with limited precision.

Linear rings used warm packed PCG or cached explicit tiles. The extra
storage for cached factors and Schur blocks raised the dense peak from
461 to 625 MiB. On the nonlinear rings warm exact tiles used less memory
than warm GAMG, though the dense peak still exceeded the historical
untiled peak by 81 MiB. The memory reduction reported for a single
cold native solve does not extend to every repeated workflow.

### Six-point AMD follow-up

With the optional direct interface, the dense workflow went from
70 min 17 s to 2 min 6 s. These are **complete concentric runs**
including meshing, preparation, six solutions and post-processing.
The nine-position eccentric measurements use different steel, motion
and seed rules and do not enter these ratios.

| Ring | Corrected historical s | Earlier packed exact s | AMD forward / reverse s | AMD mean s | Gain vs historical | Gain vs earlier exact | Peak MiB historical → AMD |
|---|---:|---:|---:|---:|---:|---:|---:|
| Coarse | 1,338.77 | 107.60 | 34.45 / 34.39 | 34.42 | 38.89× | 3.13× | 252 → 293 |
| Dense | 4,217.50 | 287.90 | 129.14 / 122.44 | 125.79 | 33.53× | 2.29× | 529 → 618 |

We ran the two AMD resolutions in both orders with one worker and
single-threaded OpenBLAS. The other columns use the [archived controls](history/history-summary.csv)
above. Ratios divide means. These runs were separated in time on a
shared host. The improvement over earlier exact includes intervening
changes such as prescribed-boundary handling. It cannot be attributed
solely to the interface solver.

The untiled and tiled meshes have 101,773 and 101,784 nodes coarse,
240,870 and 240,906 dense. Against expanded and earlier packed controls
on the same triangles, the largest absolute potential difference was
1.26e−10 and torque differed by at most 2.63e−10 N·m. The independent
untiled drawings differed by up to 0.1984 N·m coarse and 0.02892 N·m
dense. Similar node counts leave a measurable discretisation error.

[All 24 points](history/amd.csv) · [Run summaries](history/amd-summary.csv) ·
[Reproduction](history/README.md#six-point-amd-follow-up)

### Six-point local elimination

The [private factor experiment](local-replay.md) changes the way each
tile forms its contribution to the interface equations. It keeps the
AMD interface solver, H1, H2, warm-start policy, post-processing and
one worker. These are means of two complete runs in opposite method
orders. The native column repeats the AMD control for this comparison.

| Ring | Corrected historical s | AMD with native tiles s | AMD with sparse Gram s | Gain vs historical | Gain vs native tiles | Peak MiB historical / native / Gram |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 1,338.77 | 41.51 | 31.31 | 42.76× | 1.33× | 252 / 278 / 283 |
| Dense | 4,217.50 | 168.66 | 63.07 | 66.87× | 2.67× | 529 / 591 / 587 |

The [historical times](history/history-summary.csv) come from the
earlier matched untiled runs. These cumulative gains include the
whole project and host variability. The dense control moved from
125.79 to 168.66 s between studies despite reproducing the same
field exports. Do not multiply speed ratios from separate studies.
Even including two extra dense Newton steps, the new method led at
every cumulative point. The [point records](local-live.csv) include
the independent untiled physical differences as well as the errors
on identical meshes. Different triangulations still limit agreement
with the untiled drawing.

### Six-point scalar outputs

The same AMD interface and sparse Gram solver ran with either
expanded FPProc or a native query for torque, both force components,
currents, linkage and voltages. Each method used identical fields and
triangles. Reported times include all six solutions and their outputs.
The historical column uses the matched untiled controls above.

| Ring | Historical s | New FPProc control s | Native outputs s | Gain vs historical | Gain vs FPProc | Peak MiB historical / FPProc / native |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 1,338.77 | 30.27 | 23.95 | 55.90× | 1.26× | 252 / 283 / 194 |
| Dense | 4,217.50 | 70.94 | 52.13 | 80.90× | 1.36× | 529 / 587 / 361 |

On dense meshes, output time fell from 14.02 to 0.33 s. The solve
clock also varied between processes, so only 13.69 s of the observed
18.81 s saving is directly attributable to output time. The historical
ratios compare measurements taken at different times. See the
[paired passes and errors](native-outputs.md) for the narrower claim
supported by the new experiment. Requests requiring full FPProc
geometry still incur its cost.

### Sector over six points

The periodic 60° model contains one rotor tile and six stator tiles.
These are direct sector timings. The same six drives are applied to the
untiled sector and to the tiled one, so the unbalanced phase excitation
also repeats every 60°. A local fault that breaks periodicity needs the
full ring.

The [sector output study](sector-outputs.md) compares native queries
with expanded FPProc on both resolutions and both seam signs. The
historical comparison further below retains its original post-processing path.
The new query reports whole-machine torque and modelled winding
quantities separately. The following periodic results isolate the
output change on two useful solver paths. Each arrow runs from
expanded FPProc to native outputs in a fresh six-point study.

| Steel and solver | Sector | Post-processing s | Total s | Peak MiB | Post saving / original total |
|---|---|---:|---:|---:|---:|
| Linear implicit tiles | Coarse | 0.99 → 0.020 | 2.94 → 1.62 | 63.6 → 41.1 | 32.9% |
| Linear implicit tiles | Dense | 2.21 → 0.050 | 8.45 → 5.85 | 121.8 → 70.6 | 25.6% |
| Nonlinear GAMG | Coarse | 1.33 → 0.020 | 20.83 → 18.66 | 76.2 → 53.0 | 6.3% |
| Nonlinear GAMG | Dense | 1.73 → 0.046 | 33.75 → 37.55 | 134.1 → 86.4 | 5.0% |

The last column holds solver time fixed. The observed totals include
solve variation and come from a single pair per case. Across all
28 pairs the post-processing clock and peak memory fell every time.
The total rose in four nonlinear cases, including dense GAMG here.
The [aligned ring checks](sector-outputs.md#measured-agreement) also
show why sub-micrometre differences at a weld matter for small forces.
The [input precision study](seam-precision.md) traced the discrepancy
to Tangle's conversion of in-memory records to text. Conversion took
about 0.41 ms per pair of templates, once per mesh. Correcting precision
is more important here than optimising the conversion time.
The [subsequent Tangle upgrade](tangle-roundtrip.md) changes the mesh.
These timings and the historical count checks below describe the
six-digit build. Recalibrate the controls before timing the new meshes.

| Mesh | Untiled nodes | Tiled nodes | Difference | Untiled triangles | Tiled triangles |
|---|---:|---:|---:|---:|---:|
| Coarse | 19,052 | 19,061 | +9 (+0.047%) | 37,333 | 37,320 |
| Dense | 40,313 | 40,329 | +16 (+0.040%) | 79,776 | 79,750 |

The 32 [sector series](history/history-summary.csv) from the historical
comparison were rechecked using the saved fields and AGE data. Each
entry below is mean seconds for all six points / maximum peak MiB.

| Steel · mesh | Historical | Current untiled | Warm native | Condensed | Untiled gain | Warm gain | Condensed gain | Condensed time vs warm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| linear · coarse | 8.81 / 48 | 5.30 / 47 | 3.36 / 50 | 2.61 / 63 | 1.66× | 2.62× | 3.38× | -22.4% |
| linear · dense | 21.19 / 82 | 12.23 / 83 | 8.98 / 91 | 7.25 / 120 | 1.73× | 2.36× | 2.92× | -19.2% |
| nonlinear · coarse | 88.81 / 56 | 41.39 / 57 | 16.33 / 74 | 21.05 / 68 | 2.15× | 5.44× | 4.22× | +28.9% |
| nonlinear · dense | 193.20 / 117 | 90.43 / 118 | 34.14 / 131 | 42.66 / 122 | 2.14× | 5.66× | 4.53× | +25.0% |

**Linear steel.** Warm implicit tiles saved 22% coarse and 19% dense
against warm packed PCG, costing an extra 13 and 29 MiB of peak memory.
To find when the setup paid for itself, compare each cumulative time
including setup with the warm ordinary total at the same point. The
first sustained lead came at points 2 and 3 in the two coarse runs,
and 4 and 3 in the dense runs. Those counts depend on the sequence.

**Nonlinear steel.** Warm GAMG was fastest at both sizes. The dense
sector went from 193.2 to 90.4 s on unchanged untiled triangles, then to
34.1 s using warm native GAMG. Exact Newton tiles took 42.7 s. They
saved 6 MiB coarse and 9 MiB dense against GAMG but took 25–29% longer.
They never established a sustained lead in either order. The two
historical-to-GAMG ratios were 5.38–5.50× coarse and 5.23–6.08× dense.

**Accuracy.** All 48 pairs of historical and current untiled sector
fields matched byte for byte. In the 96 native solves the largest torque
difference against the expanded tiled mesh was below 7 × 10⁻¹⁰ N m.
Between independently meshed nonlinear sectors it was 0.159 N m coarse
and 0.039 N m dense. The [regional counts](#what-equal-node-counts-leave-out)
show why the matched node totals alone cannot establish accuracy.
Resultant AGE force is only compared on the full ring.

### Sector storage at 5 A

**Packed PCG won all 12 pairs** on the sector. The ratio of mean solve
times ranged from 1.79× to 1.94× coarse and 1.59× to 2.16× dense.
This measures a single native solve on the packed-PCG revision,
at 5° with currents (+5, −2.5, −2.5) A. Each pair has identical
triangles. Both modes use a 10⁻¹² linear tolerance, a 4,000-iteration
cap and 10⁻⁸ nonlinear precision. Setup and FPProc are outside this
clock. The harness also holds an expanded reference mesh, so peak RSS
should only be compared within this experiment.

CM is Cuthill–McKee and RCM reverses its permutation. For each ordering,
the ratio column divides mean linked time by mean packed time. The two
paired ratios show the effect of running linked first and packed first.
Peak MiB is the highest observed process RSS for each mode.

| Mesh · order | Iterations | Linked mean s | Packed mean s | Ratio | Linked first / packed first | Linked / packed peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| coarse · CM | 4230 | 7.28 | 3.76 | 1.94× | 1.80× / 2.08× | 35.5 / 36.9 |
| coarse · RCM | 4232 | 6.25 | 3.49 | 1.79× | 1.82× / 1.77× | 35.5 / 36.9 |
| coarse · template | 4193 | 6.26 | 3.29 | 1.90× | 1.82× / 1.99× | 35.6 / 36.9 |
| dense · CM | 5117 | 19.10 | 9.24 | 2.07× | 2.01× / 2.13× | 70.1 / 73.1 |
| dense · RCM | 5113 | 18.13 | 8.39 | 2.16× | 2.02× / 2.29× | 70.1 / 73.3 |
| dense · template | 5016 | 15.15 | 9.55 | 1.59× | 1.87× / 1.38× | 68.2 / 71.5 |

All 12 dense solves reproduced the [archived](packed-pcg.csv) per-step
iteration counts and field hashes. The earlier dense speedups were
1.90× CM, 2.08× RCM and 1.95× template. On the shared Xeon the dense
template ratio varied from 1.38× to 1.87×, so two pairs give little
basis for ranking the orderings by time. The coarse replay is new.
Within each ordering the four fields were byte-identical at each
resolution. After matching coordinates across orderings, the largest
relative L2 difference from CM was below 6.1 × 10⁻¹¹.

[Coarse runs](history/storage-sector-coarse.csv) ·
[Dense runs](history/storage-sector-dense.csv) ·
[Reproduction](history/README.md#sector-storage-replay-at-5-a)

### How the correctness fixes affect the comparison

* The original in-memory post-processor exposed **34 circuits in the
  sector and 144 in the ring** for three physical windings. The historical
  control restores winding membership and solved drive data. The raw
  build was excluded from the timing comparison because it could not
  provide equivalent winding outputs.
* The air-gap element (AGE) fix wraps the stored ring at its actual
  period and handles positions near the seam. Across the 24 raw linear
  diagnostics the ordinary meshes had unchanged stencil indices and
  weights. Fractional shifts differed by at most 5.69 × 10⁻¹⁴ of a step.
  Torque changed by at most 7.70 × 10⁻¹¹ N m across all backports.
  This result applies to the tested ordinary drawings and angles. Compact
  tiled sectors also need their own closure and sign handling.
* All 96 pairs of corrected historical and current untiled fields agreed
  byte for byte, including coordinates. Triangle connectivity and AGE
  exports also matched. Torque, ring forces, phase linkages and voltages
  agreed exactly. Against the expanded control on the same tiled mesh,
  native runs differed by at most 1.28 × 10⁻¹⁰ in nodal potential and
  6.97 × 10⁻¹⁰ N m in torque.
* **Comparable node counts still leave a discretisation error.** Between
  the two independent nonlinear ring drawings the maximum torque
  difference was 0.198 N m coarse and 0.029 N m dense. The force
  discrepancy did not consistently decrease. Use the [regional breakdown
  and physical errors](#what-equal-node-counts-leave-out) when deciding
  whether either resolution is sufficient. None of these ratios measures
  an eccentric machine.

[Source revisions, backports and commands](history/README.md) ·
[64 series](history/history-summary.csv) · [384 points](history/history.csv) ·
[24 raw diagnostics](history/diagnostics.csv)

### Did the earlier speedup reproduce?

**Packing helped in all four pairs. Its measured benefit here was
1.86–2.42×.** The [original result](packed-pcg.md) was one linked
and one packed native solve per ordering at 5 A and 5° on an AMD EPYC
9V74. We [replayed the same revision and numerical work](history/README.md#isolating-pcg-storage)
on the shared Xeon with both execution orders. The clock covers one
native session solve on the 240,906-node full ring. It excludes meshing
and post-processing. The linear tolerance was 10⁻¹², with the original
10⁻⁸ nonlinear precision.

| Ordering | Original ratio | Linked mean s | Packed mean s | Ratio of means | Linked first | Packed first |
|---|---:|---:|---:|---:|---:|---:|
| Global CM | 6.98× | 335.61 | 149.33 | 2.25× | 2.42× | 2.10× |
| Template | 8.78× | 215.46 | 112.95 | 1.91× | 1.96× | 1.86× |

All [eight runs](history/storage.csv) reproduced the published iteration
counts at each of nine steps. Within each ordering the four final fields
were byte-identical. The CM hash also matched the archived field hash.
Packing added about 21 MiB. The linked solves were faster here than on
the original host and the packed solves were slower. This experiment
cannot separate the effects of hardware, scheduling and shared load.

Use the original ratios as host-specific observations. The 12–15×
nonlinear ring gains above answer a different question. They compare
whole six-point workflows starting from the corrected untiled solver,
including warm starts and condensation. Multiplying those gains by the
packing speedup would count some of the same work twice.

## How the comparison works

**Two independent drawings, three solver paths.** The following
tables use current code for all paths. The coarse target is the
original full or sector FEMM drawing. The dense target is the published
two-template machine. For each target the other drawing was sized using
node counts alone. No test uses six copies of a sector solve as a timing
for a ring. The full field has six rotor and 36 stator tiles. The sector
has one rotor and six stator tiles with periodic ends.

* **Untiled** triangulates the entire conventional drawing and uses the
  ordinary materialised solver. The main control uses packed PCG. The
  linked-row control measures the earlier storage algorithm on current
  code. This is a backfill with the same build for each path.
* **Expanded** meshes two templates, places them, welds shared nodes and
  creates ordinary solver arrays. Comparing this with untiled includes
  any difference in triangle distribution, equation ordering and
  conditioning, even with nearly equal system dimensions.
* **Native** starts from the same welded triangles as expanded and stores
  repeated geometry once. Each welded node still gets its own unknown.
  Comparing these rows isolates the change of solver path. It includes
  each path's setup, ordering and convergence policy within the stated clock.

### Why the earlier counts differed

The FEMM drawings requested a 15° minimum angle and the templates 30°.
In a mesh-only check, setting just the tiled minimum to 15° gave 129,522
ring nodes, down from 240,906. Setting the full drawing to 30° gave
284,149, up from 101,773. Tangle also caps unconstrained areas using
the squared bounding-box diagonal divided by 10,000. A small template
therefore gets a tighter default. A FEMM label carries a diameter,
whereas the JSON property is an area. Welding removes duplicate seam
nodes. There is no requirement for a tiled field to be twice as large.

| Target | Untiled controls | Tiled controls | Node gap | Triangle gap |
|---|---|---|---:|---:|
| Coarse ring | Original 15° | 15°, size 1.428125 mm | 0.011% | 0.546% |
| Dense ring | 28°, diameter cap 2.09375 mm | Original 30° | 0.015% | 0.256% |
| Coarse sector | Original 15° | 15°, size 1.265625 mm | 0.047% | 0.035% |
| Dense sector | 28°, diameter cap 2.3875 mm | Original 30° | 0.040% | 0.033% |

Gaps are absolute differences divided by the untiled count. In generated
dense drawings, replace automatic diameters and cap larger ones. In
coarse templates, set the maximum area to the square of the stated size
for all regions using the mesher's explicit override. Keep the geometry,
welds, material definitions, turns and sliding boundaries. The two
extents were calibrated separately. The checked-in fixtures and production
defaults are unchanged.

## Loaded cold solves, zero current and saturation

These [I1](i1.md) runs ([156 records](matched-cold.csv)) start fresh at 5° with the original 1117 Steel,
NdFeB 40 MGOe and 10⁻⁸ model precision. The three currents are
(I, −I/2, −I/2) A with I = 1.25 A for the main comparison. For the loaded
packed comparison, each of the six possible orders of untiled, expanded
and native was measured once. The first order was part of the broader
I1 matrix and included intervening workloads. The other five ran just
these paths. The first two passes preceded the six-point study, with
the four remaining orders added afterwards. Mesh, setup and solve are
medians in seconds. Percentages compare medians.
Setup is session synchronisation, including ordering. Solve covers one
session solve without FPProc. The RSS column gives the highest process
peak through the solve. Negative percentages mean less solve time.
Expanded compares with untiled, native with expanded.

The second table for each extent shows run 1 solve seconds for all
three drives. Work counters and component times are for the 1.25 A
column. Stored and expanded sizes refer to the mesh alone. A native
solver can use the compressed mesh directly but still stores a full
field and global system.

### Full ring at 5°

| Mesh and path | Nodes | Mesh s | Setup s | Solve range s | Median s | vs untiled | vs previous | RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 101,773 | 1.964 | 0.322 | 22.51–43.87 | 26.41 | — | — | 154.9 |
| coarse · Expanded | 101,784 | 0.030 | 0.654 | 15.74–25.53 | 19.90 | -24.7% | -24.7% | 157.8 |
| coarse · Native | 101,784 | 0.026 | 0.083 | 18.24–27.36 | 19.60 | -25.8% | -1.5% | 71.5 |
| dense · Untiled | 240,870 | 5.280 | 0.755 | 76.14–97.08 | 82.92 | — | — | 298.3 |
| dense · Expanded | 240,906 | 0.054 | 2.058 | 62.55–74.03 | 65.13 | -21.4% | -21.4% | 356.9 |
| dense · Native | 240,906 | 0.053 | 0.209 | 60.12–78.80 | 70.02 | -15.6% | +7.5% | 145.9 |

| First run | 0 A s | 1.25 A s | 5 A s | Assemblies | Iterations | Assembly s | Linear s | Stored MiB | Expanded MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 29.91 | 22.51 | 33.21 | 9 | 4,768 | 1.72 | 20.77 | 15.50 | 15.50 |
| coarse · Expanded | 21.64 | 15.74 | 24.64 | 9 | 4,629 | 1.21 | 14.51 | 15.46 | 15.46 |
| coarse · Native | 20.48 | 19.92 | 27.65 | 9 | 4,629 | 0.84 | 18.97 | 1.08 | 15.46 |
| dense · Untiled | 54.55 | 76.14 | 111.87 | 9 | 6,886 | 4.42 | 71.66 | 36.71 | 36.71 |
| dense · Expanded | 39.00 | 68.49 | 89.24 | 9 | 6,228 | 3.29 | 65.16 | 36.67 | 36.67 |
| dense · Native | 47.01 | 78.04 | 76.97 | 9 | 6,228 | 2.34 | 75.49 | 2.15 | 36.67 |

### Sector at 5°

| Mesh and path | Nodes | Mesh s | Setup s | Solve range s | Median s | vs untiled | vs previous | RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 19,052 | 0.292 | 0.050 | 3.57–4.59 | 4.17 | — | — | 39.0 |
| coarse · Expanded | 19,061 | 0.034 | 0.092 | 2.51–3.37 | 3.09 | -25.8% | -25.8% | 42.0 |
| coarse · Native | 19,061 | 0.026 | 0.031 | 2.27–2.79 | 2.36 | -43.4% | -23.7% | 26.7 |
| dense · Untiled | 40,313 | 0.717 | 0.098 | 7.65–11.59 | 9.91 | — | — | 60.7 |
| dense · Expanded | 40,329 | 0.060 | 0.211 | 5.00–8.08 | 6.63 | -33.1% | -33.1% | 74.4 |
| dense · Native | 40,329 | 0.057 | 0.067 | 6.12–10.16 | 6.79 | -31.6% | +2.3% | 39.5 |

| First run | 0 A s | 1.25 A s | 5 A s | Assemblies | Iterations | Assembly s | Linear s | Stored MiB | Expanded MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| coarse · Untiled | 3.53 | 3.89 | 5.52 | 9 | 2,544 | 1.49 | 2.40 | 2.91 | 2.91 |
| coarse · Expanded | 2.30 | 3.07 | 2.83 | 9 | 2,215 | 1.13 | 1.94 | 2.88 | 2.88 |
| coarse · Native | 2.23 | 2.79 | 3.39 | 9 | 2,215 | 0.94 | 1.83 | 0.84 | 2.88 |
| dense · Untiled | 7.96 | 7.65 | 7.37 | 9 | 3,632 | 2.53 | 5.11 | 6.15 | 6.15 |
| dense · Expanded | 5.88 | 5.00 | 5.82 | 9 | 2,442 | 1.98 | 3.02 | 6.12 | 6.12 |
| dense · Native | 4.74 | 6.55 | 6.34 | 9 | 2,442 | 2.53 | 3.99 | 1.80 | 6.12 |

## Solver and assembly changes

For each 1.25 A cold solve the first comparison uses **untiled packed PCG**. The last column names the previous variant. Each cell shows solve seconds, peak MiB, change from untiled, then change from that previous variant. All four values use run 1. A negative percentage saves time.

### Full ring solver choices

| Method | Coarse · s, MiB, Δ untiled, Δ previous | Dense · s, MiB, Δ untiled, Δ previous | Previous |
|---|---:|---:|---:|
| Untiled linked | 54.28 · 146.6 · +141.1% · — | 172.75 · 284.6 · +126.9% · — | — |
| Untiled packed | 22.51 · 154.5 · — · -58.5% | 76.14 · 298.3 · — · -55.9% | Untiled linked |
| Native linked | 55.81 · 62.1 · +147.9% · +2.8% | 189.37 · 124.3 · +148.7% · +9.6% | Untiled linked |
| Native packed | 19.92 · 71.4 · -11.5% · -64.3% | 78.04 · 145.9 · +2.5% · -58.8% | Native linked |
| Template packed | 11.38 · 71.1 · -49.5% · -42.9% | 65.25 · 144.7 · -14.3% · -16.4% | Native packed |
| Untiled GAMG | 32.51 · 248.5 · +44.4% · +44.4% | 125.76 · 545.9 · +65.2% · +65.2% | Untiled packed |
| Expanded GAMG | 27.80 · 238.2 · +23.5% · -14.5% | 84.07 · 529.4 · +10.4% · -33.2% | Untiled GAMG |
| Native GAMG | 24.77 · 158.7 · +10.0% · -10.9% | 82.44 · 357.9 · +8.3% · -1.9% | Expanded GAMG |
| Reuse GAMG | 29.08 · 158.6 · +29.2% · +17.4% | 81.47 · 358.0 · +7.0% · -1.2% | Native GAMG |
| Template GAMG | 28.68 · 158.4 · +27.4% · -1.4% | 66.42 · 317.7 · -12.8% · -18.5% | Reuse GAMG |
| H1 | 32.14 · 160.5 · +42.8% · +12.1% | 64.25 · 322.7 · -15.6% · -3.3% | Template GAMG |
| H2 | 31.53 · 168.7 · +40.1% · +9.9% | 71.66 · 341.7 · -5.9% · +7.9% | Template GAMG |
| H1 + H2 | 22.32 · 170.6 · -0.9% · -29.2% | 65.25 · 346.7 · -14.3% · -8.9% | H2 |

### Sector solver choices

| Method | Coarse · s, MiB, Δ untiled, Δ previous | Dense · s, MiB, Δ untiled, Δ previous | Previous |
|---|---:|---:|---:|
| Untiled linked | 5.73 · 38.2 · +47.3% · — | 15.70 · 59.6 · +105.3% · — | — |
| Untiled packed | 3.89 · 39.0 · — · -32.1% | 7.65 · 60.7 · — · -51.3% | Untiled linked |
| Native linked | 6.30 · 25.1 · +61.8% · +9.8% | 10.67 · 36.5 · +39.5% · -32.0% | Untiled linked |
| Native packed | 2.79 · 26.7 · -28.3% · -55.7% | 6.55 · 39.4 · -14.4% · -38.7% | Native linked |
| Template packed | 2.45 · 26.6 · -37.0% · -12.2% | 6.11 · 39.3 · -20.1% · -6.6% | Native packed |
| Untiled GAMG | 3.79 · 58.5 · -2.5% · -2.5% | 10.77 · 89.2 · +40.8% · +40.8% | Untiled packed |
| Expanded GAMG | 3.14 · 59.5 · -19.3% · -17.2% | 6.47 · 102.8 · -15.4% · -39.9% | Untiled GAMG |
| Native GAMG | 3.11 · 45.1 · -20.1% · -1.0% | 6.64 · 71.3 · -13.2% · +2.6% | Expanded GAMG |
| Reuse GAMG | 2.53 · 45.4 · -35.0% · -18.7% | 6.59 · 70.9 · -13.8% · -0.7% | Native GAMG |
| Template GAMG | 2.59 · 44.9 · -33.5% · +2.3% | 6.39 · 71.1 · -16.5% · -3.1% | Reuse GAMG |
| H1 | 2.49 · 46.0 · -36.0% · -3.8% | 6.71 · 73.6 · -12.3% · +5.0% | Template GAMG |
| H2 | 2.67 · 47.2 · -31.3% · +3.3% | 7.00 · 75.2 · -8.5% · +9.7% | Template GAMG |
| H1 + H2 | 2.85 · 48.2 · -26.7% · +6.8% | 5.85 · 77.3 · -23.5% · -16.5% | H2 |

## What equal node counts leave out

The material counts below are triangle counts. The same number of
unknowns can put very different resolution into the coils, magnets and
air. More air triangles can also reduce the proportion of nonlinear work.
The independent drawing measures the complete workflow at a comparable
size. For the solver comparison use the expanded and native runs sharing
the tiled triangulation.

| Drawing | Nodes | Triangles | Air | Magnets | Steel | Coils |
|---|---:|---:|---:|---:|---:|---:|
| 360° · coarse · untiled | 101,773 | 201,717 | 28,644 | 1,737 | 87,496 | 83,840 |
| 360° · coarse · tiled | 101,784 | 200,616 | 66,504 | 1,686 | 75,366 | 57,060 |
| 360° · dense · untiled | 240,870 | 479,728 | 69,338 | 3,662 | 215,290 | 191,438 |
| 360° · dense · tiled | 240,906 | 478,500 | 121,890 | 5,916 | 201,006 | 149,688 |
| 60° · coarse · untiled | 19,052 | 37,333 | 7,936 | 291 | 15,134 | 13,972 |
| 60° · coarse · tiled | 19,061 | 37,320 | 14,059 | 336 | 13,331 | 9,594 |
| 60° · dense · untiled | 40,313 | 79,776 | 11,202 | 555 | 36,106 | 31,913 |
| 60° · dense · tiled | 40,329 | 79,750 | 20,315 | 986 | 33,501 | 24,948 |

| Max absolute differences | Torque N m | Flux linkage Wb turns | Voltage V | Fx / Fy N |
|---|---:|---:|---:|---:|
| 60° · coarse · linear | 0.1651 | 0.0001366 | 1.705e-13 | — |
| 60° · dense · linear | 0.03794 | 5.327e-05 | 4.832e-13 | — |
| 360° · coarse · linear | 0.2051 | 0.001109 | 4.547e-12 | 0.2926 / 0.4313 |
| 360° · dense · linear | 0.02394 | 0.0003328 | 3.183e-12 | 0.7563 / 0.1408 |
| 60° · coarse · nonlinear | 0.1591 | 7.368e-05 | 1.705e-13 | — |
| 60° · dense · nonlinear | 0.03883 | 3.915e-05 | 4.832e-13 | — |
| 360° · coarse · nonlinear | 0.1984 | 0.0009004 | 4.547e-12 | 0.2882 / 0.4823 |
| 360° · dense · nonlinear | 0.02891 | 0.0002427 | 3.183e-12 | 0.7517 / 0.1473 |

These are maximum absolute differences between expanded and independent
results across the six drives at each resolution. Sector force is omitted
because the AGE resultant requires a full ring. The same-mesh comparison
instead matches every coordinate bijectively within 10⁻¹² m and checks
the entire potential field, phase currents, linkages, voltages, torque
and ring force against expanded output. No interpolation onto the redraw
enters that check. The independent linear torque difference decreased
with refinement, but the ring force differences did not decrease in
both components. Do not infer convergence from node counts or solver
agreement on one mesh.

All 106 series (636 solves) passed the applicable checks. Across the
native comparisons with expanded output the largest differences were
1.28e−10 in nodal potential, 6.99e−10 N m in torque, 1.75e−8 N in
a force component and 1.47e−12 Wb turns in phase linkage, rounded up.
These checks use 10⁻¹² precision and include FPProc. The separate cold
study uses the original precision, repeat checksums and work counts.

## Reading the six-point tables

Use these for repeated solutions and condensation. Each row starts a
fresh process, meshes once, then solves and post-processes **all six**
operating points. Degrees are inner AGE angles with the outer side at zero.
The independent drawing has the same three phase currents. This sequence
changes phase balance across the whole machine. Local slot reversals have
separate [qualification results](native-qualification.md).

| Point | Degrees | Phase currents in A |
|---|---:|---|
| 1 | 5 | +1.25, −0.625, −0.625 |
| 2 | 5.25 | +1.25, −0.625, −0.625 |
| 3 | 11.25 | +1.25, −0.625, −0.625 |
| 4 | 11.25 | +5, −2.5, −2.5 |
| 5 | 11.25 | −1.25, +0.5, +0.25 |
| 6 | 11.25 | 0, 0, 0 |

The linear study fixes relative permeability at 1777. Nonlinear uses
the fixture's 1117 Steel curve. This tests the historic numerical problem.
Use the separate in-range steel study below for eccentric motion.

**Each cell gives summed solve seconds, total seconds, peak MiB, change
in total versus untiled (U), and change in total versus the named previous
method (P).** Total includes input, mesh, setup, edits, solves and FPProc
loads and circuits. Field export and external comparison are excluded.
Negative changes save time. Each case is one isolated series, so small
differences need replication. All use precision 10⁻¹². Native nonlinear
runs require a final residual check even for a cold solve. The ordinary
expanded path uses its existing convergence test. The stronger checks
and extra outputs put these on a different clock from the 5° cold table.

* `global` is native packed PCG with global ordering. `template` changes
  the order. `packed` adds H1 and H2. The subsequent rows keep both.
  `gamg` uses PETSc with reusable interpolation and template ordering.
* A `seed` uses the preceding solution after a cold first point. Other
  rows start each field cold. The session itself lives for all six solves.
  `fresh` also rebuilds linear local operators at every point.
* `tiles` and `triples` are explicit retained systems with one domain per
  tile or groups of three adjacent stator tiles. `implicit` applies the
  Schur correction during PCG. `hybrid` keeps nonlinear regions global.
  `lagged-tiles` and `short-tiles` use an older factor as a preconditioner
  with trial limits of 128 and 32 iterations. These last three use seeds.
  `tiles-gamg` changes the seeded trace solver.

## Linear steel over six operating points

### Full ring with linear steel

| Variant | Coarse · solve s, total s, MiB, Δ U, Δ P | Dense · solve s, total s, MiB, Δ U, Δ P | Previous |
|---|---:|---:|---:|
| untiled | 46.24 · 52.96 · 207.6 · — · — | 138.44 · 157.78 · 430.3 · — · — | — |
| expanded | 37.65 · 43.56 · 212.1 · -17.8% · -17.8% | 130.37 · 145.15 · 484.1 · -8.0% · -8.0% | untiled |
| global | 27.27 · 31.79 · 201.4 · -40.0% · -27.0% | 122.17 · 140.02 · 433.2 · -11.3% · -3.5% | expanded |
| template | 27.54 · 32.94 · 230.2 · -37.8% · +3.6% | 122.82 · 144.01 · 543.0 · -8.7% · +2.9% | global |
| packed | 28.63 · 34.84 · 202.1 · -34.2% · +5.7% | 92.96 · 107.87 · 444.8 · -31.6% · -25.1% | template |
| seed | 27.41 · 33.59 · 197.9 · -36.6% · -3.6% | 93.87 · 108.95 · 461.4 · -30.9% · +1.0% | packed |
| gamg | 51.93 · 57.72 · 308.3 · +9.0% · +65.7% | 152.71 · 167.33 · 744.7 · +6.0% · +55.1% | packed |
| gamg-seed | 61.19 · 68.92 · 308.3 · +30.1% · +19.4% | 162.18 · 177.64 · 680.4 · +12.6% · +6.2% | gamg |
| tiles-fresh | 27.98 · 34.13 · 273.0 · -35.6% · -2.0% | 89.24 · 103.07 · 619.7 · -34.7% · -4.4% | packed |
| tiles | 15.54 · 20.28 · 298.4 · -61.7% · -40.6% | 43.36 · 58.53 · 624.7 · -62.9% · -43.2% | tiles-fresh |
| tiles-seed | 21.63 · 27.83 · 298.8 · -47.5% · +37.2% | 42.46 · 58.56 · 626.3 · -62.9% · +0.1% | tiles |
| triples-fresh | 32.72 · 38.06 · 261.8 · -28.1% · +9.2% | 143.21 · 158.16 · 597.4 · +0.2% · +46.6% | packed |
| triples | 16.34 · 22.47 · 276.8 · -57.6% · -41.0% | 43.32 · 58.29 · 633.4 · -63.1% · -63.1% | triples-fresh |
| triples-seed | 16.48 · 22.55 · 277.5 · -57.4% · +0.4% | 40.84 · 55.31 · 635.4 · -64.9% · -5.1% | triples |

### Sector with linear steel

| Variant | Coarse · solve s, total s, MiB, Δ U, Δ P | Dense · solve s, total s, MiB, Δ U, Δ P | Previous |
|---|---:|---:|---:|
| untiled | 4.53 · 5.59 · 47.6 · — · — | 8.86 · 10.80 · 83.1 · — · — | — |
| expanded | 4.25 · 5.43 · 53.7 · -2.8% · -2.8% | 6.52 · 7.96 · 96.9 · -26.3% · -26.3% | untiled |
| global | 2.52 · 3.22 · 57.8 · -42.3% · -40.6% | 7.29 · 9.34 · 105.5 · -13.6% · +17.3% | expanded |
| template | 3.47 · 4.65 · 58.5 · -16.8% · +44.3% | 7.62 · 9.71 · 106.9 · -10.1% · +4.0% | global |
| packed | 3.30 · 4.19 · 51.1 · -25.0% · -9.9% | 5.96 · 7.59 · 92.4 · -29.7% · -21.8% | template |
| seed | 3.59 · 4.94 · 50.5 · -11.7% · +17.7% | 5.34 · 6.76 · 90.5 · -37.4% · -10.9% | packed |
| gamg | 6.38 · 7.25 · 65.9 · +29.7% · +72.9% | 14.62 · 16.56 · 114.7 · +53.3% · +118.2% | packed |
| gamg-seed | 6.18 · 6.97 · 66.2 · +24.7% · -3.9% | 12.42 · 13.88 · 114.1 · +28.5% · -16.2% | gamg |
| tiles-fresh | 5.10 · 5.93 · 65.9 · +6.1% · +41.4% | 11.80 · 13.25 · 116.0 · +22.6% · +74.5% | packed |
| tiles | 4.19 · 5.05 · 71.0 · -9.6% · -14.8% | 5.34 · 6.82 · 127.7 · -36.8% · -48.5% | tiles-fresh |
| tiles-seed | 4.12 · 5.10 · 70.7 · -8.8% · +0.9% | 6.66 · 8.64 · 128.0 · -20.0% · +26.6% | tiles |
| implicit-fresh | 2.92 · 3.71 · 59.9 · -33.6% · -11.5% | 13.34 · 15.19 · 107.4 · +40.6% · +100.0% | packed |
| implicit | 1.50 · 2.20 · 63.2 · -60.7% · -40.8% | 5.59 · 8.10 · 117.4 · -25.0% · -46.7% | implicit-fresh |
| implicit-seed | 1.44 · 2.14 · 63.0 · -61.7% · -2.6% | 4.07 · 5.58 · 119.9 · -48.4% · -31.2% | implicit |

### When did setup pay back?

For each prefix, take the lowest cumulative total among all eight
ordinary rows from untiled through gamg-seed. Find the first point after
which the candidate stays strictly faster through point six, including
that point. A dash means no sustained lead on this schedule. The
[summary](matched-series-summary.csv) also reports the first sustained
lead over untiled and over each variant's immediate predecessor.
[Point data](matched-series.csv) includes phase clocks and work counts.

| Linear candidate | Coarse ring | Dense ring | Coarse sector | Dense sector |
|---|---:|---:|---:|---:|
| Cached explicit tiles | 2 | 2 | — | — |
| Cached explicit tiles, seeded | 1 | 1 | — | — |
| Cached triples | 2 | 2 | n/a | n/a |
| Cached triples, seeded | 3 | 2 | n/a | n/a |
| Cached implicit | n/a | n/a | 2 | — |
| Cached implicit, seeded | n/a | n/a | 2 | 4 |

The first solve has no seed. Different first-point rankings between
seed policies reflect run variability. Use these counts as evidence
for testing a repeated workload. The crossover can move.
On the coarse ring, caching explicit tiles cut the total from 34.13 s
to 20.28 s. Against the fastest ordinary method at 31.79 s this saved
36% at the cost of 97 MiB more peak memory. On the dense ring the
corresponding saving was 46% with 180 MiB more. The retained solve is
most attractive when the operator can be reused and memory permits.
The [longer L9 sweeps](native-qualification.md) separate changes of
angle and load and include local slot excitation.

## Nonlinear steel over six operating points

### Full ring with nonlinear steel

| Variant | Coarse · solve s, total s, MiB, Δ U, Δ P | Dense · solve s, total s, MiB, Δ U, Δ P | Previous |
|---|---:|---:|---:|
| untiled | 390.35 · 397.58 · 251.3 · — · — | 1103.48 · 1124.05 · 650.9 · — · — | — |
| expanded | 253.14 · 259.55 · 268.8 · -34.7% · -34.7% | 835.18 · 851.06 · 652.9 · -24.3% · -24.3% | untiled |
| global | 283.94 · 289.96 · 232.2 · -27.1% · +11.7% | 916.15 · 932.24 · 446.5 · -17.1% · +9.5% | expanded |
| template | 261.64 · 268.29 · 230.6 · -32.5% · -7.5% | 755.36 · 777.11 · 541.9 · -30.9% · -16.6% | global |
| packed | 240.15 · 246.47 · 212.1 · -38.0% · -8.1% | 793.75 · 811.24 · 481.9 · -27.8% · +4.4% | template |
| seed | 152.90 · 159.27 · 212.8 · -59.9% · -35.4% | 466.58 · 479.69 · 483.9 · -57.3% · -40.9% | packed |
| gamg | 163.17 · 168.45 · 316.6 · -57.6% · -31.7% | 509.66 · 526.18 · 705.0 · -53.2% · -35.1% | packed |
| gamg-seed | 121.53 · 127.05 · 316.9 · -68.0% · -24.6% | 357.04 · 374.40 · 744.7 · -66.7% · -28.8% | gamg |
| tiles | 146.75 · 152.50 · 263.9 · -61.6% · -38.1% | 362.12 · 378.57 · 609.7 · -66.3% · -53.3% | packed |
| tiles-seed | 96.98 · 102.39 · 263.9 · -74.2% · -32.9% | 301.62 · 315.57 · 609.6 · -71.9% · -16.6% | tiles |

### Sector with nonlinear steel

| Variant | Coarse · solve s, total s, MiB, Δ U, Δ P | Dense · solve s, total s, MiB, Δ U, Δ P | Previous |
|---|---:|---:|---:|
| untiled | 39.71 · 40.79 · 56.3 · — · — | 114.83 · 117.77 · 115.1 · — · — | — |
| expanded | 25.91 · 26.80 · 64.2 · -34.3% · -34.3% | 72.66 · 75.24 · 124.3 · -36.1% · -36.1% | untiled |
| global | 33.56 · 34.47 · 51.4 · -15.5% · +28.6% | 80.41 · 82.79 · 106.8 · -29.7% · +10.0% | expanded |
| template | 26.51 · 27.31 · 51.6 · -33.0% · -20.8% | 67.06 · 68.96 · 107.0 · -41.4% · -16.7% | global |
| packed | 27.83 · 28.71 · 51.6 · -29.6% · +5.1% | 85.38 · 88.03 · 98.5 · -25.3% · +27.6% | template |
| seed | 18.25 · 19.28 · 52.9 · -52.7% · -32.8% | 44.56 · 46.47 · 98.8 · -60.5% · -47.2% | packed |
| gamg | 20.70 · 21.58 · 73.0 · -47.1% · -24.8% | 55.09 · 57.16 · 132.8 · -51.5% · -35.1% | packed |
| gamg-seed | 15.69 · 16.46 · 73.9 · -59.6% · -23.7% | 34.42 · 36.41 · 131.1 · -69.1% · -36.3% | gamg |
| tiles | 30.04 · 30.87 · 67.6 · -24.3% · +7.5% | 52.25 · 53.89 · 122.1 · -54.2% · -38.8% | packed |
| tiles-seed | 26.87 · 27.97 · 67.6 · -31.4% · -9.4% | 43.89 · 45.77 · 122.2 · -61.1% · -15.1% | tiles |
| triples | 28.95 · 29.87 · 64.9 · -26.8% · +6.8% | 50.21 · 52.33 · 112.7 · -55.6% · +14.3% | tiles-seed |
| hybrid | 118.91 · 119.71 · 90.5 · +193.5% · +328.0% | 165.38 · 167.07 · 131.3 · +41.9% · +265.0% | tiles-seed |
| lagged-tiles | 115.37 · 116.47 · 86.5 · +185.6% · +316.4% | 126.09 · 127.89 · 161.7 · +8.6% · +179.4% | tiles-seed |
| short-tiles | 172.19 · 173.40 · 86.7 · +325.2% · +519.9% | 177.68 · 179.49 · 173.4 · +52.4% · +292.1% | tiles-seed |
| tiles-gamg | 96.74 · 97.62 · 80.1 · +139.4% · +249.0% | 125.41 · 127.12 · 125.9 · +7.9% · +177.7% | tiles-seed |

### How much did the nonlinear solver change?

Warm exact tiles won both rings on this schedule. The coarse and dense
totals were 74% and 72% below the untiled cold control. That comparison
combines the drawing, representation, initial guess and algorithm. Against
warm ordinary GAMG on the **same tiled mesh**, the savings were 19.4%
and 15.7%. Peak memory was 53 and 135 MiB lower than warm GAMG but
51 and 126 MiB higher than warm packed PCG. Warm exact led the best
ordinary prefix from point one coarse and point two dense. Cold exact
never sustained a lead over the best ordinary method including warm starts.

Warm GAMG won both sectors at 16.46 and 36.41 s. The hybrid retained
system was large despite 14 reusable linear blocks. Those blocks are
rebuilt at the start of each Newton attempt and reused within it.
The lagged approaches spent time refreshing the preconditioner.
The shorter trial budget made them slower in both sectors.

These are operating-point comparisons on the original material law.
The fixture can exceed its last steel knot. Do not use those peak fields
as validated material predictions.

## Eccentric ring over nine positions

### Live reduced-interface comparison

Each column below uses its own two-pass mean from the same
[single-worker comparison](newton-amd.md). It includes the prescribed
boundary and PETSc assembly improvements. The last column compares
identical exact Newton partitions with a different interface solver.
Both direct runs led from the first position on each mesh.

| Mesh | Ordinary packed s | Global GAMG s | Template GAMG s | Exact packed s | Exact AMD s | Saving vs exact packed |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 218.07 | 138.08 | 150.21 | 128.04 | 68.78 | 46.3% |
| Dense | 788.93 | 398.68 | 378.28 | 330.06 | 215.77 | 34.6% |

### Live local elimination comparison

With the same AMD interface and new matched controls, [sparse Gram
updates](local-replay.md) also paid back at the first eccentric
position. Time includes editing and validating the moving coordinates.
The two orders use the same nine positions. There is no corresponding
pre-project eccentric simulation.

| Mesh | Mean native tiles s | Mean sparse Gram s | Saving | Peak MiB native → Gram |
|---|---:|---:|---:|---:|
| Coarse | 69.56 | 52.89 | 24.0% | 287.8 → 292.6 |
| Dense | 239.90 | 108.08 | 54.9% | 591.2 → 584.9 |

### Native output comparison

The [output-only change](native-outputs.md) retained peak steel B
as well as torque, forces and the circuit quantities. The control
and candidate used the same sparse Gram solver. All moved positions
started cold. The separate rejection check and unchanged warm repeat
are excluded from total time.

| Ring | Output time s, expanded → native | Complete time s, expanded → native | Peak MiB, expanded → native |
|---|---:|---:|---:|
| Coarse | 9.257 → 0.564 | 52.17 → 38.17 | 292.8 → 203.5 |
| Dense | 19.767 → 1.190 | 106.21 → 87.66 | 584.9 → 358.9 |

### Earlier stator-fixed comparison

Use the matched controls within each study. The older measurements
below predate the current assembly improvements and use a different
BLAS configuration.

The [coarse runs](coarse-motion-summary.csv) backfill the [dense
stator-fixed study](fixed-motion.md). Both use annealed carbon steel
forgings, a bonded NdFeB magnet, 5 A balanced drive, 50 µm world-fixed
offset and 50 µm ovality, from 0° through 30° in 3.75° steps. These are
different materials from the concentric studies. All variants use the
same moving coordinates within a resolution, H1 and H2. GAMG reuses
interpolation. The untiled drawing has no measured equivalent for this
motion. The control is ordinary native packed PCG on all welded rows.

Each pair is run 1 / reverse order. Total includes preparation, edits,
validation, solution and FPProc. Diagnostics for a rejected move and
unchanged repeat follow the nine positions. Only the unchanged repeat
uses the previous field. RSS covers the entire process.

| Mesh and path | Solve s | Total s | RSS MiB | Total vs packed |
|---|---:|---:|---:|---:|
| Coarse · packed | 270.55 / 252.22 | 283.48 / 264.93 | 203.8 / 203.8 | — |
| Coarse · global GAMG | 180.74 / 208.70 | 194.22 / 223.16 | 320.4 / 320.4 | −31% / −16% |
| Coarse · template GAMG | 158.54 / 227.15 | 170.33 / 244.53 | 318.1 / 318.3 | −40% / −8% |
| Coarse · exact tiles | 164.57 / 153.66 | 179.39 / 166.57 | 266.6 / 266.7 | −37% / −37% |
| Dense · packed | 692.02 / 715.89 | 723.15 / 747.42 | 459.1 / 459.2 | — |
| Dense · global GAMG | 390.87 / 392.89 | 420.19 / 422.22 | 754.1 / 754.1 | −42% / −44% |
| Dense · template GAMG | 410.23 / 384.13 | 442.05 / 413.75 | 707.2 / 707.3 | −39% / −45% |
| Dense · exact tiles | 312.10 / 327.61 | 342.13 / 358.51 | 612.1 / 611.6 | −53% / −52% |

**These measurements predate PETSc air-gap preallocation.** On the coarse ring, exact tiles
took 5.3% longer than the best GAMG order in run 1 and 25.4% less in
run 2. Against the fastest ordinary cumulative time at each prefix,
there was no sustained lead in run 1 and a lead from the first point in
run 2. On the dense ring the savings were 18.6% and 13.4%, with a lead
from the first point both times. Keep the two densities separate. The
trace only shrank from 6,120 to 5,340 rows when going from 240,906 to
101,784 field nodes. The dense controls were recorded earlier, so the
time ratios above compare variants within the same resolution and run.

[All coarse points](coarse-motion.csv) passed the same field, load,
circuit, motion, rejected-edit and curve checks as the dense points.
The largest same-mesh potential difference was below 5.57e−14 and the
largest trial flux density below 1.985 T. Between resolutions, comparing
the nine exact fields through their observables gave maximum differences
of 0.0858 N m in torque, 0.0535 N in a force component and 0.000931 Wb
turns in linkage. The largest absolute dense torque was only 0.3814 N m.
Check convergence of the required output before selecting the coarse mesh.

```bash
bash docs/benchmarks/motion_cost.sh /tmp/coarse coarse
python3 -B docs/benchmarks/fixed_motion.py report /tmp/coarse --coarse --output /tmp/coarse
# For the original dense controls use stator and omit --coarse.
```

### PETSc air-gap preallocation

The [paired dense-ring rerun for #155](petsc-assembly.md) used the
same triangles and motion with both orderings. Reserving the sliding
stencil removed 12,960 sparse matrix reallocations per sweep. Explicit
matrix finalisation took less than 0.23 s over all nine poses.

| Ordering | Total s before → after, run 1 | Total s before → after, reverse | Peak MiB before → after, maximum |
|---|---:|---:|---:|
| Template | 400.55 → 304.20 | 435.32 → 337.00 | 706.8 → 676.7 |
| Global | 423.69 → 304.40 | 495.51 → 277.56 | 754.4 → 676.0 |

Before the packed boundary change, serial exact took 18.8% / 18.5% longer than the fastest ordinary
path on the dense moving ring. The two-worker prototype took 0.4%
longer / 4.1% less. Neither showed a consistent end-to-end win over
the updated ordinary solver. The coarse, sector and historical tables
above retain their original measurements.

### Prescribed segment values

The [next dense-ring measurement](packed-boundary.md) isolated the
cost of imposing fixed values **before** PCG packs the matrix. At the
closing seam, template ordering gives a bandwidth of 212,476. The real
solver probed this range for each boundary endpoint. A sparse traversal
now gathers the incoming entries for all fixed segment values in one
pass and applies the same ordered RHS shifts.

| Native path | Total s before → after, run 1 | Total s before → after, reverse | Peak MiB after, maximum |
|---|---:|---:|---:|
| Ordinary packed | 693.43 → 635.41 | 688.21 → 610.84 | 444.3 |
| Serial exact | 328.85 → 252.91 | 330.91 → 233.14 | 611.4 |
| Two-worker exact | 266.70 → 214.60 | 265.97 → 196.81 | 607.3 |
| Template GAMG control | 295.04 | 297.18 | 658.3 |
| Global GAMG control | 292.87 | 312.48 | 675.4 |

All six scalar/sparse pairs saved over 99% of segment elimination time.
Serial exact beat the fastest ordinary cumulative time from position
two in the first run and position one in reverse. The two-worker
prototype met the original target in both orders here.

The [matched coarse rerun](coarse-packed-boundary.md) used the same
two boundary implementations on 101,784 nodes. These totals cover the
same nine positions as the dense runs above.

| Coarse native path | Total s before → after, run 1 | Total s before → after, reverse | Peak MiB after, maximum |
|---|---:|---:|---:|
| Ordinary packed | 263.31 → 275.71 | 261.76 → 235.54 | 204.4 |
| Serial exact | 152.46 → 122.11 | 147.26 → 118.33 | 264.8 |
| Two-worker exact | 167.16 → 129.13 | 153.47 → 114.97 | 265.4 |
| Template GAMG control | 160.80 | 134.43 | 302.6 |
| Global GAMG control | 151.50 | 132.30 | 300.7 |

Sparse serial exact saved 19.4% / 10.6% against the best ordinary
solver. The helper missed the 10% target against serial in both
orders. Ordinary packed assembly improved twice, but linear time
varied enough to cancel that gain in run 1.

For a genetic algorithm, start with one worker per simulation. The
[four-CPU pool test](coarse-packed-boundary.md#four-independent-jobs-on-four-cpus)
completed 91–93 sweeps/hour with four serial jobs and 94–95 with four
jobs using helpers. Restricting the pool to two jobs with helpers
reduced throughput to 61–65 sweeps/hour. Compare whole batches on
the intended host before choosing how to distribute CPUs.

### Two-worker experiment

[PR #156](https://github.com/crobarcro/xfemm/pull/156) tests a caller
and one helper building private Newton contributions before inserting
them in owner order. The table uses its own freshly timed serial control.
Both runs used identical fields and Newton trajectories within each
resolution. The experiment required a 10% end-to-end saving in both
orders. Only one of the original four measurements reached it.
The [later rerun](#prescribed-segment-values) compares the two paths
after both assembly improvements.

| Ring | Serial total s | Paired total s | Paired vs serial | Serial → paired peak MiB, maximum |
|---|---:|---:|---:|---:|
| Coarse | 169.20 / 186.10 | 161.02 / 165.78 | −4.84% / −10.92% | 267.7 → 271.4 |
| Dense | 313.31 / 383.28 | 286.09 / 389.66 | −8.69% / +1.67% | 611.7 → 607.5 |

[Two-worker measurements and commands](https://github.com/crobarcro/xfemm/blob/1c660f27a89e9d8883b237a46fabffab6e5b4738/docs/benchmarks/paired-motion.md)

## What changed

The development has branches. The middle column names the simpler implementation
that each technique extends. A simulation can combine several rows.

| Technique | Starting point | What changed |
|---|---|---|
| Conventional xfemm | Original drawing | Mesh the entire .fem drawing and build explicit solver nodes and elements. A conventional sector is a separate periodic problem. Only a full drawing can represent arbitrary slot asymmetry. |
| [Tangle and matching seams](../instanced-mesh-implementation-plan.md) | Independently drawn geometry and Triangle compatibility path | Generate compatible boundary subdivisions, including paired cuts, before joining occurrences. The pinned Tangle backend supplies the boundary matching used by the tiled machine. The experiment does not isolate a mesher-only speedup over Triangle. |
| Materialised instances | Whole-drawing triangulation | Mesh one rotor and one slot template, transform occurrences, weld coincident seam nodes and expand to a conventional solver mesh. This removes repeated triangulation while retaining the original solver's data layout. |
| [Native instances](../instanced-mesh-benchmark.md) | Materialised instances | Traverse one logical mesh backed by templates and occurrence maps. Assemble one global field with independent unknowns after welding. Avoiding the expanded mesh saves storage even when the linear system is just as large. |
| Session and circular air-gap element (AGE) | Rebuilding per pose | Keep the mesh, numbering and ordering when currents or the relative angle change. Recompute the sliding coupling and loads. The AGE supports rotation without filling the band with a new set of triangles. |
| [H3 disk cache](../meshed-template-cache.md) | In-memory sessions | Save validated template meshes between processes. A reader still builds occurrence maps, boundaries and solver state. A changed mesher or input requires a new cache. |
| [Native results](../native-instanced-results.md) | Expanding before obtaining any result | Read solver-order fields through the logical mapping. Detailed FPProc measurements can still expand the field and geometry. Including this cost changes the economics of short sweeps. |
| [Packed PCG](packed-pcg.md) | Linked sparse rows and SSOR | Pack the assembled sparse rows for repeated real PCG passes. This trades conversion and extra memory for more sequential access, while preserving the iteration sequence within one ordering. |
| [Sparse segment elimination](packed-boundary.md) | Scalar band scans for fixed endpoints | Index the earlier rows for fixed columns in one traversal of the assembled upper triangle. Replay endpoints in order, preserving repeated values, diagonal entries and RHS shifts. The temporary index is released before PCG. |
| [AMD Cholesky](newton-amd.md) | Packed PCG on the exact Newton interface | Pack the constrained interface in sparse column form, order it by approximate minimum degree and reuse the symbolic factor within one attempt. Numerically refactor each tangent before recovering and checking the full field. |
| [Local sparse Gram](local-replay.md) | Native LDL and both triangular solves for each boundary column | Order each tile with METIS, refactor with simplicial LDL and form the Schur contribution from sparse forward solves. Keep a full triangular solve for the load and for recovery. Reuse only the symbolic analysis between Newton steps. |
| [Native scalar outputs](native-outputs.md) | Open an expanded FPProc document at every point | Read the positioned air-gap stencil and sum winding moments directly on the logical mesh. This keeps the same harmonic, wire and fill calculations and avoids allocating post-processing nodes, elements and smoothing caches for these outputs. |
| [Template ordering](../template-ordering.md) | Global Cuthill–McKee (CM) or reversed CM | Traverse each template with reverse CM once. Replay the order, numbering each weld on first visit. This saves setup work but the closing seam can span much of the matrix. |
| [PETSc CG and GAMG](../native-multigrid.md) | Packed PCG or PETSc incomplete LU (ILU) | Use a multilevel preconditioner on the assembled graph. Reusable GAMG can keep interpolation across Newton updates within an attempt. An entire hierarchy is not carried across moving geometries. |
| [Native PETSc air-gap preallocation](petsc-assembly.md) | Uniform 16-entry sparse row allowance | Reserve additional space on air-gap rows in solver order for overlapping five-node windows on both rings. The allocation changes before assembly. The graph, arithmetic and iteration history stay the same. |
| H1 geometric cache | Recompute every triangle contribution | Share eligible isotropic stiffness geometry after checking actual welded coordinates. Material coefficients, local sources and unsupported elements still need their own evaluation. |
| H2 volume batching | Independent element visits | Group compatible material, circuit and magnetisation cases and retain constant linear contributions during a nonlinear attempt. H12 combines batching with H1. The two caches save different work. |
| [H4–H5 and I2–I7](../instanced-mesh-identities.md) | One coarse mesh identity | Track topology, layout, coordinates, frames, interfaces, coefficients and loads separately. Immutable coordinates, atomic group edits, explicit ownership and separate insertion let the same element kernel serve ordinary and partitioned solves. Frame handling protects rotated materials. |
| [J displacement](../instanced-mesh-distortion.md) | Rigid template instances | Apply translation, rotation and smooth displacement to reference coordinates. Validate the mesh and refresh geometric quantities while retaining connectivity. An independent redraw checks whether moving the existing mesh preserves the physics. |
| [K eccentric motion](eccentric-machine.md) | Static distortion or concentric AGE alone | Move the rotor with a tapered air collar while preserving the circular interface. Stator-fixed and rotor-fixed offsets have different coordinate changes in the drawing. Use the correct frame for magnetisation and signed loads. |
| [L1–L3 partitions](l1.md) | One assembled linear system | Assign elements to owners and retain all shared, constrained and coupling rows needed across positions. Tiles use one owner per instance. Triples combine three adjacent stator slots, reducing interfaces at the cost of larger interiors. |
| [L4–L5 explicit Schur](native-schur.md) | Partitioned matrix with all unknowns | Factor each private interior, form a dense boundary correction in panels and assemble a smaller trace problem. A trace-only solution still lacks the interior field. |
| [L6 recovery](native-recovery.md) | Trace solve | Back-substitute every interior, either retaining its factor or refactoring when needed. This makes the full field, circuits and force available and permits full-equation residual checks. |
| [L7 exact reuse](native-reuse.md) | Fresh L6 elimination | Keep matching numerical factors and Schur blocks across load or AGE changes. Recompute the reduced loads. Sharing requires equivalent numerical blocks even if the topology is identical. |
| [L8 implicit Schur](native-implicit.md) | Explicit cached operators | Apply the correction by local solves during each trace PCG iteration. This avoids storing the dense correction, at the cost of many more triangular solves. |
| [L9 seed and qualification](native-qualification.md) | Cold linear sessions | Optionally initialise the full or retained solve from the preceding field. Compare against fresh factors and ordinary warm and cold controls, charging setup, recovery and post-processing. |
| [M1–M2 exact Newton](native-newton.md) | Linear condensation | Condense the current nonlinear tangent and RHS, reconstruct the field or correction, then update permeability. Localised tooth reversal tests whether numerical reuse remains valid in one saturated region. |
| [M3 symbolic reuse](native-symbolic.md) | Reanalyse every tangent | Retain the elimination order and fill pattern for each unchanged interior graph. Recompute the numerical factors when permeability changes. Changing partitions requires a compatible pattern or a rebuild. |
| [M4 hybrid](native-hybrid.md) | Condense every interior | Eliminate only linear winding and magnet regions, keeping changing steel in the global problem. This increases the number of rows solved together but permits numerical hits during Newton iteration. |
| [M5 warm Newton](native-warm.md) | Cold nonlinear solution | Reuse an eligible full field with residual verification. An unchanged repeat can finish after one assembly. A failed warm attempt can require a complete cold retry. |
| [M6–M7 lagged PCG](native-lagged.md) | Exact elimination on each step | Use old local factors as a preconditioner for the current full equations. Refresh and restart after a budget of 128 iterations or 32 in the short variant. Count discarded work. |
| [N1–N3 moving air](linear-motion.md) | Uniform tile ownership | Let moving air panels own private rows or leave the collar global. The first choice reduces trace size. The second isolates changed air from reusable interiors. Compare both explicit and implicit recovery with ordinary solves. |
| [N4–N6 combined sessions](motion-cost.md) | Separate motion and nonlinear experiments | Combine validated absolute poses, circuit updates, nonlinear elimination and eligibility checks. Public session selectors expose qualified combinations. N6 isolates full-ring costs with a rotor-fixed offset and ovality. |
| [Stator-fixed sweep](fixed-motion.md) | N6 warm rotor-relative motion | Turn through one pole pitch with a fixed world offset. Revalidate coordinates at every move, retain symbolic information, clear the warm field and compare with both reusable GAMG orderings plus H1/H2. The magnet and steel also change. |
| [O2 paired elimination](#two-worker-experiment) | Serial exact Newton | Build two private tile corrections concurrently, then merge them in the same deterministic order. Only local work can overlap. The latest dense rerun passed the speed target after sparse segment elimination. |

## How to choose

### Mesh storage and working memory

On the dense ring, storing templates and mappings took 2.15 MiB against
36.67 MiB for the expanded mesh, a 94% reduction. The process used
145.9 MiB even with native storage. Unknowns, matrix entries and solver
workspace still scale with the welded problem. Full post-processing
also needs working arrays. A long-lived session avoids remeshing and
reordering across current and sliding-angle changes. The H3 file cache
saves initial meshing across processes. This study times uncached starts.

A sector imposes periodicity on the field. Multiplying a sector timing
by six cannot predict the ring cost. Use a ring for local excitation,
asymmetric pull or eccentric motion that violates sector periodicity.

### Packing, ordering and assembly

Packing changed the untiled ring's solve from 54.28 to 22.51 s coarse
and 172.75 to 76.14 s dense with identical iteration counts and field
checksums within each pair. The cost was about 8 and 14 MiB. On tiny
problems conversion can dominate. See the [storage study](packed-pcg.md).

Template ordering reduced native packed time on both rings in the
single-run comparison. It changes the preconditioned iteration sequence
as well as the time to construct a permutation. Its closing seam can
span much of the matrix. Measure the solve and the order separately.

The plain GAMG rows request PETSc GAMG explicitly. Reuse enables native
interpolation reuse within a nonlinear attempt. Template GAMG then
changes the order. H1 and H2 each start from Template GAMG. Neither
alone consistently improved the total. Check the volume assembly time
in the CSV separately from constraint insertion, preconditioning and
linear iterations. The [#155 profile](petsc-assembly.md) separates
these phases on the dense moving ring. [PETSc convergence](petsc-322-ring.md) depends
on the version, precision and iteration ceiling.

### Condensation and motion

Write the interior equations as Kii uᵢ + Kib uᵦ = fᵢ. Factor Kii once
when it is unchanged, solve against the coupling columns, and subtract
Kbi Kii⁻¹ Kib from Kbb. Apply the same elimination to the load. Solve
for the shared boundary field, then recover uᵢ by back-substitution.
The inverse denotes triangular solves. There is no dense inverse. A shared corner
or AGE stencil cannot be assigned privately just to get a smaller count.

The [offline prototype](linear-tiles.md) showed why workload matters.
A full ring LU reused for a load change took 0.0268 s to solve versus
0.0489 s for triples. Updating the angle and solving took 1.629 versus
0.297 s. This justified testing real sessions. The [block assembly
checks](native-blocks.md) and L1 ownership analysis measured correctness
and capacity before a complete solve existed. L5's smaller trace and
L6's recovery costs show why trace time alone is insufficient.

### Reuse structure more freely than numbers

The same steel template in [M2](native-tooth.md) reached 2.024 T in
one tooth with neighbours below 0.61 T. Its local tangent cannot be
shared by shape alone. Across M3, 20 symbolic builds and 473 hits still
required 493 numerical factors. M4 eliminated 10,723 of 40,329 rows
and reused 91.53% of its numerical factors in the cold checks. The large
remaining system outweighed the saving. Lagged factors are allowed to
approximate the preconditioner because the current equations still
control acceptance. Rejected iterations and refreshes can dominate.

On M7, an ordinary method won each matched sector series. Warm global
GAMG and packed traded the phase lead. Cold GAMG won the local reversal.
A seed helps when the previous field is sufficiently close. Residual
checks and rejected attempts count towards the total.

### Geometry determines which state survives

J7 and N3 used a 319,368-node ring with deformable air and separate
redraws. Their diagnostic timings include preparation or snapshot
capture and share verification work. A redraw is essential for signed
force and torque checks even when all same-mesh solutions agree.
[K6](eccentric-machine.md) used an independent air-filled disk to
check the circular sliding model. Its load and refinement results
are accuracy evidence without a paired solver benchmark.

[N1](partition-shift.md) found that a 0.1 mm translation preserved 36
stators but changed even the rigid rotor blocks at floating-point
precision. On N3, leaving the collar global increased retained rows
from 11,034 to 25,254 but cut builds after a shift from 42 to six.

## Reproduce

Run from the repository root. The cold and six-point C++ benchmark sources
are at `654947d78262944260be669809feccd836814238` with the Python driver and reporting
code in this checkout. The machine was a shared Intel Xeon Platinum
8573C VM with four CPUs of quota, 16 GiB, GCC 14.2, CMake 4.5.1, Ninja,
Release, PETSc 3.22.5 complex and Open MPI 5.0.7. The Tangle library
was built from the pinned `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`.
Both runtime backends share the executable. The driver uses one
timed process at once, one rank and one BLAS/OpenMP thread. The host
is shared and CPU affinity was unrestricted.

Use Python 3 with NumPy and SciPy, GNU time and timeout. Use a new
results directory per build. Keep it in place to resume an interrupted
run. [Input generation](matched.py) uses the checked-in [radial
fixtures](../../mfemm/testing/radial_machine/FIXTURE_PROVENANCE.md).
Each cold row records the SHA-256 of the actual input, method,
work, RSS and phase clocks. The driver sets 5° for every cold solve
and 5.25° for the warm follow-up. Size overrides are command arguments.
PETSc uses relative tolerance 10⁻¹² and a 4,000 iteration ceiling.
The model precision for the original cold workload is 10⁻⁸.

```bash
cmake -G Ninja -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle \
  -DXFEMM_TANGLE_REVISION=b5d51ad8639526a83576b42aee5ce1ef82d96e9b \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build --target instanced_solver_benchmark native_machine_g5_5_test
python3 -B docs/benchmarks/test_native_qualification.py
mkdir -p /tmp/matched
python3 -B docs/benchmarks/matched.py cold /tmp/matched
python3 -B docs/benchmarks/matched.py series /tmp/matched
python3 -B docs/benchmarks/matched.py report /tmp/matched --output /tmp/matched
```

The complete tables include 156 cold-study records, including four
warm follow-ups, 106 independent six-point series and two runs of
each motion configuration. A first study ran all cold cases once.
The subsequent five passes repeated only the loaded packed comparison.
The series total uses the sum of the setup and point clocks. The
separate process clock also covers export and diagnostics. The
[report checks](matched_report.py) reject unexpected work, sizes and
differences in fields on the same mesh. Run all stages with the same
working directory and results path.

The [I1 source and controls](i1.md) document the original measurements.
The matched cold tables use the same C++ sources throughout. The
[full-ring circuit](../circuit-verification.md) and [independent G5.8
reference](../instanced-mesh-benchmark.md#qualified-independent-full-ring-test)
remain separate validation studies. A matched node count does not
replace their physics checks.
