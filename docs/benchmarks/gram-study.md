# Sparse Gram products and repeated Newton extraction

The [six-order fused traversal comparison](gram-fused.md)
found no consistent benefit from fusion. This page records the initial
two-order study.

Sparse traversal alone shortened seven of eight
paired full-ring sweeps. Mean dense totals fell by 4.2% for the six
concentric points and 4.1% for the nine eccentric positions. The coarse
moving comparison changed sign when we reversed the order. The row
plan and contiguous products reduced their target costs but the
combination lost on the dense concentric and coarse moving sweeps.
These are benchmark switches only.

## Experiment

Use the **same serial exact Newton solver** as the
[Gram + scalar control](performance-guide.md#inside-the-direct-newton-solves).
It uses packed legacy assembly, template ordering, H1 and H2, 42 local
METIS-ordered simplicial LDL factors, an AMD-ordered Cholesky interface
solve and native scalar outputs. Every correction refactors the current
tangent. No local numerical factor, load or solution is reused by the
experiments. No worker, language option or solver default changes.

For local interior matrix `K = L D Lᵀ` in factor order and coupling
columns `B` in the same order, form `Y = L⁻¹ B`. Subtract
`Yᵀ D⁻¹ Y` from the trace block. The control scans all pivots for each
column, skips exact zeros and accumulates products as it goes. A sparse
right-hand side can yield a much denser column after propagation.

| Mode | Change relative to split, except where noted |
|---|---|
| control | Existing fused Gram loop. Its two subclocks, visit and product counters are unmeasured (zero in the CSV). Extraction subclocks run for every mode. |
| split | Separate propagation from accumulation, record an active list and time both parts per column. This includes diagnostic overhead. |
| reach | Find the first off-diagonal row below each pivot in the current filled factor. Walk these parent chains from the current coupling entries. Sort the union in pivot order, propagate only there and still skip exact cancellations. |
| runs | Store consecutive column values together, with offsets at holes. Update contiguous stretches of the packed destination without zero padding or changing pivot order. |
| reserve | Start each private upper row with capacity for four entries, including its diagonal. This is a hint. Longer rows grow normally. |
| indexed | Add an immutable row plan to reserve. Check the complete owner vector, reuse private and retained row lists and local indices, and build temporary domain pointers for direct dispatch. |
| combined | Use reach, runs and indexed together, including the capacity hint. |

A row plan says where a row belongs. It cannot tell whether a coefficient
is present or which boundary rows a private domain touches today. Read
all current constrained values and loads, including AGE contributions,
and rebuild coupling and boundary indices each time. Keep the plan in
the trial symbolic cache so that rejected work cannot publish a new plan.
Changed owners rebuild it. Installing another partition clears the study.
`layout_bytes` counts persistent vector capacities only. Process peak RSS
includes temporary tables, copies, factors, allocator overhead and exports.
This storage scales with field rows and is separate from mesh compression.

## Workloads and checks

* **Series** uses the [six-point nonlinear ring](performance-guide.md#reading-the-new-tables)
  with 101,736 or 240,948 nodes. Test one cold and five warm solves with
  angle, loading, saturation, asymmetric drive and zero-current changes.
  The 1117 Steel stress test can extrapolate.
* **Motion** takes the control, combination and reach alone to the separate
  [validated steel ring](performance-guide.md#eccentric-ring-nine-positions)
  with 102,462 or 243,108 nodes, 50 µm fixed eccentricity and 50 µm
  ovality. Physical coordinates change every 3.75° through 30°, so each
  of the nine solves is cold. A rejected edit and an unchanged warm
  repeat are outside the timed total.

Run each method once in table order and again in reverse order in fresh
processes, one at a time. The **method order** changes, never the order
of poses. Total is setup plus point wall times including edits, solves
and output queries. Diagnostic exports are outside total. Process time
and GNU time peak RSS include them. Compare to contemporary controls
within each mesh and workload. Two observations show variability and
cannot establish a precise speedup.

The 44 processes covered 312 timed points and 16 unchanged repeats.
Every coordinate and field export matched its contemporary control
bit for bit. A separate comparison of all 44 SHA-256 digests against the
four saved precision-baseline exports also matched. Torque, net force,
phase currents, linkages, voltages, residuals, correction counts and
assembly counts agreed exactly at logged precision within each paired
study. Each elimination refactored 42 blocks. The runner checks this
along with seeds, no mesh expansions, plan reuse, product counts and
phase accounting. This verifies equivalence to the direct control on
identical triangles. It does not repeat independent redraw qualification.

## Measured sweeps

[One row per process](gram-study-summary.csv) and [point records](gram-study.csv)
give memory, solver counters and subclocks. The process table includes
input and export hashes.
Motion A tests the combination. After observing that reach alone won
both passes at both concentric resolutions, Motion B tests it against
fresh controls. Do not compare absolute times between A and B.

Forward and reverse are individual totals in seconds. Δ is the percentage
change in mean total from that group's fused control. Negative means less
time. Phase columns are two-run means in seconds. Peak is the larger RSS
in MiB. Gram, extraction and conversion sit inside solve. Conversion
covers local sparse matrix preparation for CHOLMOD. Do not sum nested
clocks.

| Workload | Mesh | Mode | Forward | Reverse | Mean | Δ | Solve | Gram | Extract | Convert | Peak |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Series | coarse | control | 37.24 | 34.13 | 35.69 | — | 35.09 | 5.90 | 2.25 | 0.38 | 190.1 |
| Series | coarse | split | 36.35 | 35.08 | 35.71 | 0.1% | 35.09 | 6.74 | 2.19 | 0.40 | 192.5 |
| Series | coarse | reach | 33.96 | 31.44 | 32.70 | -8.4% | 31.98 | 4.90 | 2.22 | 0.38 | 192.3 |
| Series | coarse | runs | 34.43 | 31.74 | 33.08 | -7.3% | 32.51 | 5.53 | 2.15 | 0.36 | 191.8 |
| Series | coarse | reserve | 40.07 | 32.41 | 36.24 | 1.5% | 35.65 | 6.90 | 2.09 | 0.45 | 188.2 |
| Series | coarse | indexed | 35.26 | 35.07 | 35.16 | -1.5% | 34.55 | 6.76 | 1.72 | 0.47 | 190.8 |
| Series | coarse | combined | 31.56 | 32.11 | 31.84 | -10.8% | 31.29 | 4.44 | 1.59 | 0.41 | 193.8 |
| Series | dense | control | 62.82 | 59.61 | 61.22 | — | 60.21 | 10.96 | 4.07 | 0.57 | 359.3 |
| Series | dense | split | 73.96 | 65.64 | 69.80 | 14.0% | 68.72 | 14.22 | 4.70 | 0.67 | 359.7 |
| Series | dense | reach | 59.56 | 57.67 | 58.62 | -4.2% | 57.52 | 9.21 | 4.01 | 0.59 | 360.6 |
| Series | dense | runs | 67.17 | 71.20 | 69.18 | 13.0% | 67.97 | 12.88 | 4.57 | 0.67 | 354.5 |
| Series | dense | reserve | 75.68 | 67.55 | 71.61 | 17.0% | 70.35 | 15.42 | 4.08 | 0.82 | 355.9 |
| Series | dense | indexed | 67.83 | 69.54 | 68.68 | 12.2% | 67.48 | 14.68 | 3.64 | 0.76 | 361.8 |
| Series | dense | combined | 66.36 | 61.27 | 63.82 | 4.2% | 62.61 | 9.52 | 3.43 | 0.76 | 359.0 |
| Motion A | coarse | control | 52.58 | 50.70 | 51.64 | — | 44.92 | 8.05 | 2.75 | 0.48 | 202.5 |
| Motion A | coarse | combined | 56.16 | 55.10 | 55.63 | 7.7% | 48.28 | 7.05 | 2.45 | 0.62 | 206.8 |
| Motion A | dense | control | 119.35 | 153.68 | 136.51 | — | 113.03 | 20.48 | 7.63 | 1.22 | 354.2 |
| Motion A | dense | combined | 114.60 | 152.16 | 133.38 | -2.3% | 108.76 | 16.66 | 6.12 | 1.30 | 355.6 |
| Motion B | coarse | control | 64.39 | 47.08 | 55.74 | — | 48.54 | 8.54 | 3.14 | 0.56 | 202.8 |
| Motion B | coarse | reach | 54.88 | 48.58 | 51.73 | -7.2% | 44.98 | 7.32 | 3.00 | 0.53 | 204.6 |
| Motion B | dense | control | 110.32 | 109.68 | 110.00 | — | 90.04 | 16.52 | 5.96 | 0.92 | 354.5 |
| Motion B | dense | reach | 105.58 | 105.31 | 105.45 | -4.1% | 86.04 | 13.56 | 5.88 | 0.95 | 357.0 |

## What changed inside the six-point solves

Mean seconds. Forward includes coupling scatter, constructing the active
list and propagating values. Product includes scaling, updating previous
columns, the diagonal and storing the new entries. Gram also includes
per-domain setup and cleanup. Extraction is the sum of layout (including
row allocation and RHS setup), scattering the constrained matrix entries
and local boundary indexing.

| Mesh | Mode | Forward | Product | Layout | Scatter | Boundary |
|---|---|---:|---:|---:|---:|---:|
| coarse | control | — | — | 0.233 | 1.748 | 0.264 |
| coarse | split | 3.298 | 3.221 | 0.230 | 1.709 | 0.247 |
| coarse | reach | 1.550 | 2.967 | 0.214 | 1.752 | 0.253 |
| coarse | runs | 3.026 | 2.178 | 0.230 | 1.672 | 0.251 |
| coarse | reserve | 3.241 | 3.415 | 0.502 | 1.337 | 0.251 |
| coarse | indexed | 3.186 | 3.326 | 0.399 | 1.092 | 0.233 |
| coarse | combined | 1.571 | 2.387 | 0.376 | 0.992 | 0.222 |
| dense | control | — | — | 0.397 | 3.384 | 0.291 |
| dense | split | 8.018 | 5.799 | 0.512 | 3.846 | 0.338 |
| dense | reach | 3.291 | 5.184 | 0.398 | 3.331 | 0.285 |
| dense | runs | 8.131 | 4.052 | 0.451 | 3.790 | 0.329 |
| dense | reserve | 8.141 | 6.843 | 1.000 | 2.759 | 0.325 |
| dense | indexed | 7.831 | 6.432 | 0.904 | 2.356 | 0.380 |
| dense | combined | 3.665 | 4.774 | 0.829 | 2.255 | 0.349 |

### Sparse products

* For the coarse sweep, a full scan inspected 1,004,444,022 pivot rows.
  Reach visited 28,324,578 (2.82%). The dense sweep fell from
  2,769,982,074 visits to 51,599,250 (1.86%). Propagation still updates
  the later rows below each nonzero pivot in its factor column. A 98%
  reduction in scans translated to a 59% reduction in dense forward
  time against split, including building the parent chains and sorting.
* All split methods performed exactly 1,061,089,362 scalar product updates
  coarse and 2,316,910,518 dense, including diagonals. Runs reduced
  accumulation by 32% and 30% respectively against split. This saving
  alone did not cover the cost of splitting the dense fused loop.
* The fair test of a deployable change is against control. The dense split
  Gram clock grew from 10.96 to 14.22 s. Reach brought this to 9.21 s
  while the combined method took 9.52 s. Split changes traversal and
  storage as well as adding clocks. Its overhead cannot be subtracted
  as a constant.

### Repeated extraction

* Scattering took 78% and 83% of control extraction. Reserving four
  entries reduced later reallocations at the cost of more expensive row
  setup. Indexing additionally bypassed map lookups. Against reserve,
  indexed reduced dense scatter from 2.76 to 2.36 s. The plan cost
  2.19 and 4.93 MiB in vector payload, plus temporary storage. A fresh
  process built one plan and reused it 52 or 50 times. Moving geometry
  kept the same ownership, allowing 71 or 70 hits and costing 2.20 or
  4.96 MiB. Account for this per simultaneous optimisation job.
* Even eliminating **all** dense extraction would have saved just 4.07 s
  of 61.22 s on the average control here, before paying for any cache.
  The combination actually saved 0.64 s in extraction and spent another
  0.19 s on conversion. Conversion was already under 1% of control time
  on the dense series. No experiment cached the current numeric matrix
  or assumed an invariant nonzero stencil.
* The combination won the coarse concentric comparison and lost both
  dense concentric comparisons. On the coarse moving ring Gram and
  extraction together fell from 10.80 to 9.50 s, yet the total grew by
  3.99 s. Other phases, including numerical factorisation and interface
  solve, also varied. On the dense moving ring the control itself ranged
  from 119.35 to 153.68 s. Neither a small change in RSS nor a small
  timing difference here identifies its cause.

## Recommendation after the pilot

Keep the current defaults. We selected an **opt-in fused reach loop**
for the [follow-up](gram-fused.md). It retained sorted traversal and
accumulated each pivot immediately, eliminating the second pass and
per-column diagnostic clocks. A broad reach can make sorting more
expensive than scanning. On the dense moving
pair reach alone reduced Gram time from 16.52 to 13.56 s, saving 2.96 s
out of the observed 4.55 s total reduction. Credit only measured phases.

Defer a persistent extraction cache. If revisited, test a cheaper compact
row-to-domain lookup or a reusable flat row buffer before caching exact
sparse entry destinations. The latter needs a verified key for the
current constrained pattern including changing AGE stencils. Keep reading
fresh values and loads. Evaluate memory per simulation under concurrent
optimisation workloads before offering it to callers.

## Reproduction

Solver commit `918d1e2810b355b26c4a7ed31e0b1b1d0c4ac747` on
`d1f6bd0e296af158002eaa8d7d982cf40514315e`, runner `fc8e325` extended for the second motion pair in `4b063f1`.
Linux on a Xeon Platinum 8573C, GCC 14.2 Release, CHOLMOD 5.3.1
with METIS, complex PETSc 3.22.5 linked, pinned Tangle
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc` supplied locally.
The command below fetches that same pin. Use Python with NumPy and
SciPy, GNU time and timeout. Run from the repository root using a fresh
results directory. Keep the input paths unchanged for reporting.

```bash
cmake -G Ninja -S cfemm -B build-gram -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle -DTANGLE_PROVIDER=fetch \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON -DXFEMM_ENABLE_NEWTON_CHOLMOD=ON \
  -DXFEMM_ENABLE_TRACE_REPLAY=ON
cmake --build build-gram --target instanced_solver_benchmark native_machine_g5_5_test \
  native_local_replay native_retained_system_test native_static2d_test native_local_schur_test
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B docs/benchmarks/test_native_qualification.py
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build-gram --output-on-failure \
    -R '^(native_local_schur|native_local_replay_small|native_retained_system|native_static2d)$'
done
for action in series motion motion-reach report; do
  python3 -B docs/benchmarks/gram_study.py "$action" gram-results --output gram-results
done
```
