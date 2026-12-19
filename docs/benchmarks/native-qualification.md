# L9 | Linear condensation qualification

[Series summary](native-qualification-summary.csv) · [All points](native-qualification.csv) · [Runner](native_qualification.sh) · [Validation](native_qualification.py) · [Seed and recovery design](../instanced-mesh-condensation.md#l9-linear-qualification)

**For repeated linear solves on the ring, keep the explicit operators.**
All cached tile and triple variants sustained a lead against the fastest
ordinary control by the fourth excitation or the third rotor position in
both runs. On the sector, warm implicit tiles sustained a lead by the
fourth excitation in all four runs. The sector position results varied.
The extra storage matters. Peak RSS for cached explicit recovery reached
714,104 KiB against 476,048 KiB for packed PCG.

Use these as opt-in research paths. Keep the current production defaults.
The recommendations cover these fixed-volume, constant-permeability
workloads with FPProc outputs. A change in tangent, geometry, solver
precision or requested outputs can change the result.

## Full ring

Times in seconds include mesh setup and all seven excitations or all
17 positions. Each variant ran twice with reversed order within its
sequence. The crossover is the first one-based point that stays ahead
of **every** ordinary control through the end. Iterations are total
Krylov steps for one sweep. They agreed between repetitions. The
[summary CSV](native-qualification-summary.csv) also gives the crossover
against each control separately.

| Drive | Variant | Total s (1 / 2) | Crossover (1 / 2) | Iterations |
|---|---|---:|---|---:|
| Loads | packed-cold | 125.01 / 91.01 | – | 11573 |
| Loads | packed-warm | 160.98 / 129.39 | – | 10739 |
| Loads | gamg-cold | 198.64 / 151.23 | – | 691 |
| Loads | gamg-warm | 213.67 / 202.85 | – | 642 |
| Loads | tiles-cold | 67.72 / 57.06 | 1 / 1 | 1365 |
| Loads | tiles-warm | 76.33 / 53.95 | 2 / 2 | 1251 |
| Loads | tiles-fresh | 131.66 / 141.82 | none / none | 1365 |
| Loads | triples-cold | 57.31 / 67.44 | 2 / 4 | 1204 |
| Loads | triples-warm | 74.63 / 50.15 | 2 / 2 | 1095 |
| Loads | triples-fresh | 176.82 / 169.87 | none / none | 1204 |
| Positions | packed-cold | 307.53 / 254.08 | – | 28158 |
| Positions | packed-warm | 340.22 / 245.36 | – | 27626 |
| Positions | gamg-cold | 501.98 / 339.82 | – | 1701 |
| Positions | gamg-warm | 531.04 / 468.10 | – | 1671 |
| Positions | tiles-cold | 141.76 / 122.76 | 3 / 2 | 3356 |
| Positions | tiles-warm | 137.98 / 102.16 | 3 / 1 | 3327 |
| Positions | tiles-fresh | 296.42 / 245.54 | 4 / none | 3356 |
| Positions | triples-cold | 111.47 / 124.19 | 3 / 2 | 2962 |
| Positions | triples-warm | 106.66 / 124.09 | 2 / 3 | 2932 |
| Positions | triples-fresh | 514.42 / 482.10 | none / none | 2962 |

* For positions, warm triples took 106.66 and 124.09 s. Warm tiles took
  137.98 and 102.16 s. The best ordinary totals were 307.53 and 245.36 s.
  The two explicit partitions changed rank. Keep both for subsequent work.
* For excitation, warm tiles and triples both crossed over at point two
  in both runs. The point-one win for cold tiles was only 0.30 s in
  the second run. Do not assume a single solve will repay setup.
* A warm seed cut iteration counts more on the load sweep than on the
  position sweep. Wall times sometimes rose even when iterations fell.
  Exact factor reuse was the more consistent source of savings. Fresh
  elimination never sustained a lead in both repetitions of a workload.

## Sector results

Times in seconds include setup and all points of each run. Read each
slash-separated column in run order. The crossover columns compare
with the fastest of all four ordinary controls, including warm starts.
Iterations are totals for one sweep and were unchanged on repetition.

| Drive | Variant | Total s (1 / 2 / 3 / 4) | Crossover (1 / 2 / 3 / 4) | Iterations |
|---|---|---:|---|---:|
| Loads | packed-cold | 10.78 / 6.22 / 6.40 / 6.78 | – | 3581 |
| Loads | packed-warm | 9.66 / 6.33 / 6.17 / 8.49 | – | 3418 |
| Loads | gamg-cold | 17.80 / 13.49 / 14.33 / 18.47 | – | 330 |
| Loads | gamg-warm | 28.10 / 17.57 / 11.70 / 16.16 | – | 312 |
| Loads | implicit-cold | 5.52 / 5.92 / 7.01 / 5.71 | 3 / 6 / none / 3 | 812 |
| Loads | implicit-warm | 5.14 / 5.11 / 5.14 / 5.33 | 3 / 4 / 4 / 3 | 731 |
| Loads | implicit-fresh | 11.48 / 13.63 / 10.39 / 10.49 | none / none / none / none | 812 |
| Positions | packed-cold | 25.60 / 17.91 / 19.93 / 18.72 | – | 10381 |
| Positions | packed-warm | 18.18 / 34.27 / 18.38 / 30.23 | – | 10007 |
| Positions | gamg-cold | 32.36 / 43.86 / 53.91 / 44.95 | – | 906 |
| Positions | gamg-warm | 63.81 / 45.15 / 33.39 / 59.03 | – | 903 |
| Positions | implicit-cold | 12.33 / 22.48 / 16.18 / 13.44 | 3 / none / 6 / 4 | 2273 |
| Positions | implicit-warm | 21.34 / 12.35 / 12.15 / 17.95 | none / 3 / 3 / 15 | 2259 |
| Positions | implicit-fresh | 45.17 / 41.94 / 39.38 / 32.20 | none / none / none / none | 2273 |

The six-load schedule supports a narrow recommendation for warm
implicit tiles. The total was 5.11–5.33 s across all four repetitions.
The fastest ordinary control in each run took 9.66, 6.22, 6.17 and
6.78 s. Rebuilding every point lost in every repetition. Factor reuse
with cold trace solves won three of four load runs.

The 17 positions gave a less reliable result. Each implicit seed policy
won three of four runs. Even with repeatable iteration counts, the warm
crossover varied from point 3 to 15 and failed to occur once. Neither
seed policy has a reliable position crossover here. Starting from the
previous trace also requires another implicit multiply to evaluate its
residual. Warm starts saved only 14 iterations across 16 seeded positions.
Counting those initial applications, the warm series did **two more**
operator applications than the cold series.

## Resource costs

Pool the two workloads and all repetitions within each geometry and
variant. First is the median setup plus first point. Later is the median
point time excluding point one. Post is its FPProc component (separate
median). Peak is the maximum process RSS in KiB across those isolated
series. The [series summary](native-qualification-summary.csv) also
reports per-run ranges, first-point time before setup, and separate
crossovers against each control.

| Ring | First s | Later s | Post s | Peak KiB |
|---|---:|---:|---:|---:|
| packed-cold | 16.13 | 14.62 | 1.76 | 476048 |
| packed-warm | 18.92 | 15.06 | 1.84 | 474672 |
| gamg-cold | 22.48 | 22.19 | 1.82 | 748544 |
| gamg-warm | 28.69 | 30.46 | 2.19 | 742048 |
| tiles-cold | 17.39 | 6.83 | 1.87 | 703352 |
| tiles-warm | 16.84 | 6.08 | 1.79 | 705396 |
| tiles-fresh | 15.12 | 16.72 | 1.93 | 668376 |
| triples-cold | 24.73 | 5.94 | 1.93 | 712212 |
| triples-warm | 21.55 | 5.35 | 1.96 | 714104 |
| triples-fresh | 25.86 | 27.11 | 2.23 | 647328 |

| Sector | First s | Later s | Post s | Peak KiB |
|---|---:|---:|---:|---:|
| packed-cold | 1.18 | 1.07 | 0.20 | 102980 |
| packed-warm | 1.17 | 1.12 | 0.21 | 99696 |
| gamg-cold | 2.68 | 2.38 | 0.26 | 124824 |
| gamg-warm | 3.03 | 2.67 | 0.28 | 124808 |
| implicit-cold | 2.16 | 0.72 | 0.21 | 128432 |
| implicit-warm | 1.93 | 0.67 | 0.21 | 125948 |
| implicit-fresh | 1.85 | 1.97 | 0.23 | 121008 |

Median setup across variants was 0.108 s on the ring and 0.086 s on
the sector, including 0.053 and 0.047 s meshing and 0.011 and 0.004 s
ordering respectively. The peak includes FPProc and the full verification
system. All cached explicit ring peaks were below the largest PETSc
peak, but the largest was 50% above the largest packed PCG peak. The
sector implicit approach also used more memory than ordinary packed PCG.

### Measured factor fill

Counts are sums across domains. Fill is the L4 factor entry count
including pivots divided by structural upper slots in the interior
matrices. Factor time is the median initial combined minimum-degree
ordering and factorisation time for the cached cold variant. The
implicit trace preconditioner is separate.

| Geometry | Plan | Trace rows | Interior upper slots | Factor entries | Fill | Factor s |
|---|---|---:|---:|---:|---:|---:|
| Ring | Tiles | 6,120 | 926,892 | 3,658,392 | 3.95 | 7.34 |
| Ring | Triples | 3,504 | 942,660 | 4,332,720 | 4.60 | 16.58 |
| Sector | Implicit tiles | 1,198 | 154,482 | 609,732 | 3.95 | 1.20 |

The triples reduce the ring trace by 43% and add about 18% more
factor entries. Their smaller trace helped later points, while their
higher initial factor cost limited the advantage on shorter sweeps.
There were 4,116 local factor builds, 6,456 factor hits and 5,280
explicit Schur hits across the study, including the fresh controls.
All 37,000 implicit applications required seven local solves each.

## Acceptance and limitations

All 96 isolated processes completed within the resource limits. The
longest took 531.64 s. All 1,124 solutions passed, including 428
seeded solves and zero cold retries. Each process built one ordering
and one logical view, with zero session materialisations. The following
are worst observed values rounded up.

| Quantity | Maximum |
|---|---:|
| Original constrained relative residual | 2.947e-12 |
| Trace relative residual | 2.254e-12 |
| Private residual relative to full RHS | 1.276e-13 |
| Absolute potential difference (Wb/m) | 4.617e-11 |
| Flux linkage difference (Wb) | 1.847e-12 |
| Current and voltage differences | 0 |
| AGE torque difference (N·m) | 4.782e-10 |
| Ring AGE force component difference (N) | 6.033e-9 |

Wall times varied with shared host load. Two ring sequences ran at
once. Sector runs 1 and 2 overlapped build and regression work. Runs 3
and 4 repeated the same comparison after the suites ended, while ring
jobs continued. Each measurement uses an isolated process, without
exclusive CPU access. Treat close rankings and small crossover counts
cautiously. These results provide no evidence for reusing a factor
after a nonlinear tangent change.

The ordinary Release suites passed 115 enabled tests each on Tangle
with legacy and PETSc, and 113 with Triangle and PETSc disabled. Five
previously disabled tests per build remained disabled. The signed-sector
tests cover seed eligibility, an exact zero-iteration restart, changed
current, initial-state invalidation and cold equivalence for all three
linear paths. The new sector CTest exercises actual implicit warm loads.
Offline tests check the schedule and rejection of altered coordinates,
fields, circuits, torque and force.

## Workloads and checks

Use the [L7 drive schedule](native-reuse.md#workloads-and-controls) with
the checked-in 12-pole, 36-slot machine, constant μr = 1777 for 1117 Steel,
template ordering and precision 1e-12. The 240,906-node ring has its own
slot-0 circuit. Six excitation points on the 40,329-node sector become
seven on the ring with the independent reversal at 5.25°. Both geometries
also sweep 17 inner AGE positions from 0° to 60° at fixed current.
The AGE weights change while all volume coordinates stay fixed.

* **Packed** and **GAMG** are ordinary full native solves using packed
  legacy PCG and PETSc CG with GAMG respectively. H1 and H2 are on for
  all paths. Each PETSc point uses a new system. No multigrid hierarchy
  persists across positions.
* **Tiles** uses one explicit block per rotor or stator instance.
  **Triples** groups three neighbouring stator slots and keeps the six
  rotor tiles separate. Both use packed PCG on the retained equations.
  **Implicit** uses sector tiles and the L8 PCG preconditioned by the
  uncondensed trace factor. All three keep the original full verification
  matrix and recover every private row.
* **Cold** starts every linear solve at zero. **Warm** starts the first
  point at zero, then uses the last verified field. Both modes reuse
  exact local factors where available. **Fresh** starts at zero and
  forces local rebuilding at every point. Every series starts a new
  process with an empty cache.

The [reader](native_qualification.py) checks the complete input
schedule, ordering, cache counts, seed use, residuals and a nontrivial
field change at each step. Each isolated process streams the two
coordinate arrays once and all potential vectors to a temporary binary
file. The comparison process checks identical coordinates in the same
solver order and compares every potential against all four ordinary
controls within the same run. It uses the G5 absolute plus relative
limit of 1e-7 + 1e-7 times the maximum reference magnitude. There is
no gauge adjustment. The trace and original equation limits are 1e-5
and the private residual limit is 1e-8.

FPProc supplies circuit name, current, flux linkage, voltage and AGE
torque, plus AGE force components on the full ring. Sector force columns
are unused zeros because the force integral requires the full annulus.
Check the original circuit tolerances (current 1e-12 A, linkage
1e-8 Wb + 1e-4 relative, voltage 1e-10 V + 1e-6 relative) and the
same-mesh torque and force gates (1e-7 N·m and 1e-6 N respectively,
both plus 1e-3 relative). The per-point errors are maxima across all
four reference comparisons. Independent redraw, full-pitch electrical
and saturation results remain [L6 evidence](native-recovery.md#extended-qualification).

## Timing definition

Start the clock before reading the model. Count parsing, meshing, session
construction, validation, ordering and partition setup once. Add each
parameter update, solve, full residual verification, recovery, trial
creation and FPProc work. The CSV repeats `setup_s` on each row. Add
it **once** to the running sum of `point_s` to obtain `cumulative_s`.
`process_s` also includes program startup, diagnostic file I/O and
shutdown. Cross-process validation runs outside both clocks. The GNU
time peak covers one solver and its entire output workflow.

Assembly, volume, local work and factorisation timers overlap.
`local_s` includes lookup, any factorisation and panel solves, projection
and scatter. `factor_s` combines ordering, fill and numerical elimination.
Explicit trace assembly includes backend insertion and constraints.
Implicit trace time includes preconditioner setup, operator applications
and the true trace check. The solve timer includes any retry. Do not sum
nested timers. The CTests apply no wall-clock performance threshold.

The crossover is the first **one-based** prefix at which the cumulative
candidate time stays strictly below the control for every remaining
point of that workload. A tie counts as a loss. The strongest comparison
uses the minimum cumulative time across packed and GAMG, cold and warm,
at **each prefix**. The fastest control can change. A missing crossover
means the series did not sustain a lead in the measured range.
No extrapolation is made.

## Reproduction

Use the [L6 environment](native-recovery.md#reproduce), GCC 14.2,
complex PETSc 3.22.5 and Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`.
The cfemm tree was `b09ce5b9c624fbcbda865653949549fb6a8132b6`.
The SHA-256 of `mfemm/testing/radial_machine/data/radial_machine_tiled.json`
was `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
The measurements used a shared Intel Xeon Platinum 8573C VM with a
four-CPU quota and 16 GiB RAM. Use one thread, one rank and a fresh
process for each workload, path and repetition. Each command is bounded
at 70 minutes and checked against 5 GiB RSS. Use GNU time and timeout,
and Python with NumPy and SciPy. Allow about 2 GiB for transient fields.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build -j2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -LE extended-machine \
    --no-tests=error --output-on-failure -j1
done
python3 -B docs/benchmarks/test_native_qualification.py

runner=docs/benchmarks/native_qualification.sh
# Run these two ring sequences concurrently or serially. The second
# repetition in each sequence reverses the order of the variants.
bash "$runner" results 1 1 packed-cold tiles-warm gamg-warm triples-cold tiles-fresh
bash "$runner" results 1 2 tiles-fresh triples-cold gamg-warm tiles-warm packed-cold

bash "$runner" results 1 1 gamg-cold triples-warm packed-warm tiles-cold triples-fresh
bash "$runner" results 1 2 triples-fresh tiles-cold packed-warm triples-warm gamg-cold

for run in 1 3; do
  bash "$runner" results 6 "$run" implicit-warm packed-cold gamg-cold implicit-cold packed-warm gamg-warm implicit-fresh
  bash "$runner" results 6 "$((run+1))" implicit-fresh gamg-warm packed-warm implicit-cold gamg-cold packed-cold implicit-warm
done
python3 -B docs/benchmarks/native_qualification.py results results --sector-runs 4
```

The runner fixes `XFEMM_LEGACY_PCG_STORAGE=packed` and
`PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000"`. It sets the backend
explicitly and never retries with another solver. The `.bin` files are
native-endian arrays of doubles for same-build validation. Retain the
logs, time files and field files until the reader succeeds. Two sector
repetitions are sufficient for the default reader invocation. For
Triangle use an independent Release build with
`-DXFEMM_MESHER_BACKEND=Triangle -DXFEMM_USE_PETSc=OFF` and run the
ordinary legacy suite.
