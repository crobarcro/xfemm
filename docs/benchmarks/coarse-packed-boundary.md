# Coarse ring timing and optional Newton workers

**Keep local parallelism opt-in.** Serial exact Newton beat both
ordinary PETSc orderings and ordinary packed PCG in both coarse sweeps.
Adding a helper took 5.7% longer in the first order and 2.8% less in
reverse. Neither meets the [10% end-to-end target](fixed-motion.md#decision-and-stop-conditions).
On the [dense ring](packed-boundary.md) the same opt-in helper saved
15.1% and 15.6%. Resolution matters even on otherwise identical setups.

[Isolated process totals](coarse-packed-boundary-summary.csv) ·
[Position times and errors](coarse-packed-boundary.csv) ·
[Pool batches](coarse-motion-pool-summary.csv) · [Pool jobs](coarse-motion-pool.csv)

## One simulation at a time

Each cell gives forward / reverse order. The same 101,784 nodes and
200,616 triangles cover all 360°. All variants include the PETSc
air-gap allocation change where applicable. Scalar and sparse differ
only in the elimination of fixed segment values in the real legacy
matrix. The sparse implementation is used by both exact paths.

| Native method | Segment elimination s | Assembly s | Solve s | Total s | Peak MiB |
|---|---:|---:|---:|---:|---:|
| Ordinary packed, scalar | 34.60 / 34.24 | 40.13 / 39.93 | 250.77 / 248.16 | 263.31 / 261.76 | 210.1 / 210.4 |
| Ordinary packed, sparse | 0.38 / 0.29 | 7.36 / 6.40 | 261.99 / 221.53 | 275.71 / 235.54 | 204.2 / 204.4 |
| Serial exact, scalar | 32.13 / 31.69 | 37.26 / 36.61 | 139.93 / 135.07 | 152.46 / 147.26 | 267.8 / 267.7 |
| Serial exact, sparse | 0.46 / 0.46 | 5.89 / 5.51 | 110.21 / 106.12 | 122.11 / 118.33 | 264.8 / 264.8 |
| Two-worker exact, scalar | 36.86 / 34.82 | 42.72 / 40.32 | 152.58 / 141.04 | 167.16 / 153.47 | 270.5 / 271.4 |
| Two-worker exact, sparse | 0.52 / 0.48 | 6.55 / 5.67 | 115.02 / 102.61 | 129.13 / 114.97 | 265.4 / 265.3 |
| Template GAMG | 0.13 / 0.11 | 14.46 / 12.54 | 146.07 / 121.69 | 160.80 / 134.43 | 302.4 / 302.6 |
| Global GAMG | 0.11 / 0.11 | 14.28 / 11.80 | 138.25 / 120.11 | 151.50 / 132.30 | 299.0 / 300.7 |

Total includes preparation, edits, validation, solving and FPProc
at all nine positions. The rejected edit, warm repeat and exports
are excluded from total but included in the process RSS high-water
mark. These are paired measurements on a shared host. The ranges
describe the two runs, without a statistical confidence claim.

- **Boundary cost.** The 91,665-row bandwidth and 57,600 endpoint calls
  again made band scans expensive. Sparse elimination cut this phase
  by 98.6–99.1% and assembly by 82–86%. Serial exact finished about
  20% sooner in both orders. Ordinary packed took 4.7% longer / 10.0%
  less overall. In run 1 its linear time alone rose from 209.73 to
  253.66 s with unchanged iterations, more than the assembly saving.
- **Condensation.** Against the fastest ordinary total (global GAMG),
  sparse serial exact saved 19.4% / 10.6% and two-worker exact saved
  14.8% / 13.1%. The first cumulative lead sustained against the
  fastest ordinary prefix was at position 1 / 2 for serial and 1 / 1
  for two workers. Ordinary packed used the least memory.
- **Worker contribution.** Compare sparse against sparse. The helper
  cut local wall time from 26.17 / 25.07 to 20.26 / 19.44 s. The trace
  solve, which stays serial, took 68.13 / 66.03 s with one worker and
  76.41 / 67.70 s with two. The coarse ring retains 5,340 rows versus
  6,120 dense, despite having 58% fewer field nodes. The available
  parallel work is a smaller fraction of the total here.

## Four independent jobs on four CPUs

For an outer optimisation such as a genetic algorithm, start with
one solver worker per concurrent evaluation. Size the outer pool
according to CPU and memory budgets. Measure completed evaluations
per hour before enabling helpers. Do not automatically halve the
number of concurrent evaluations to make room for them.

Each batch below completed **four** independent coarse sweeps in
fresh processes. The two-slot case started another job when a slot
became free. The four-slot cases allowed all four to run together.
Each uses the same four logical CPUs with no dedicated assignment
per job. The second order reverses the first.

| Concurrent jobs × workers per job | Batch wall s | Sweeps/hour | CPU s/sweep | Mean busy CPUs |
|---|---:|---:|---:|---:|
| 4 × 1 | 155.35 / 158.97 | 92.7 / 90.6 | 140.2 / 142.0 | 3.61 / 3.57 |
| 2 × 2 | 236.42 / 220.18 | 60.9 / 65.4 | 124.6 / 119.0 | 2.11 / 2.16 |
| 4 × 2 | 152.45 / 152.12 | 94.5 / 94.7 | 141.3 / 143.1 | 3.71 / 3.76 |

The two-slot configuration used fewer CPU seconds per sweep, but
lost 34% / 28% of throughput against four serial jobs. The helper
runs only during local elimination. Much of the time just two
callers were active. With four concurrent jobs the helpers could
compete for CPU time, yet measured throughput rose 1.9% / 4.5% and
CPU time per sweep rose about 0.8%. This small advantage on one
shared host is insufficient to choose a new default. Peak RSS per
process stayed below 266 MiB. Aggregate simultaneous RSS was not
measured.

Unlike the isolated totals, batch wall time includes process launch,
queuing, verification exports, the rejected edit and the repeat,
through the last process exit. Offline validation is excluded.
Throughput is 14,400 divided by batch seconds. CPU time sums user
and system time of completed child processes, including helpers.
Mean busy CPUs divides that sum by wall time.

### Keeping the choice with the caller

The C++ backend starts serially. To try the experiment, install an
exact Newton plan and explicitly call
`FSolverAnalysisBackend::setNativeNewtonTwoWorkers(true)`.
Passing `false` disables the helper. Installing another plan also
restores serial execution. These are backend controls. There is no
new public binding, automatic worker selection or default change.
The `native_static2d` regression checks the default, opt-in, disable
and replacement paths and compares their solutions.

## Checks and limits

The isolated bank contains 144 cold solves and 16 unchanged warm
repeats. The 60 scalar/sparse pairs gave byte-identical coordinates
and potentials, including repeats. The five current methods in both
orders also matched the corresponding archived [coarse O2](paired-motion.md#coarse-ring)
binary exports. Current and voltage errors were zero. Across methods
the largest absolute differences were below 5.57e−14 in nodal
potential, 3.04e−11 N in either force component, 6.74e−13 N m in
torque and 9.41e−15 Wb-turn in linkage. The largest nonlinear
residual was below 5.09e−14.

Each sweep used 80 assemblies and 71 corrections. Linear counts were
68,476 for ordinary packed, 3,813 for template GAMG, 3,860 for global
GAMG and 15,392 for both exact paths. The paired path completed
1,491 pairs of private contributions per sweep. Serial runs required
zero pairs. Each pool job must reproduce its isolated counterpart
bit for bit and paired results must also match serial. The test
exercises concurrent copies of one workload. A real optimisation can
have variable solve lengths, candidate-dependent meshes, additional
fitness calculations and different memory demands.

## Reproduce

Use the [dense build instructions](packed-boundary.md#reproduction)
with the same scalar control at `d06acb94a85144b4457885a887fe39019a7aa4e5`
and run these commands from `c3b6270673ef73153edb291e39d26caf9fb3f5d8`
or this documentation revision. The solver executables are the same
as in the dense study. The changes here affect benchmark scripts,
checks and documentation. Allow about 1 GB for raw arrays and set
`TIME_BIN` if GNU time is outside /usr/bin.

```bash
bash docs/benchmarks/motion_cost.sh build-bc/coarse coarse-boundary \
  "$scratch/control/cfemm/bin/native_machine_g5_5_test"
python3 -B docs/benchmarks/fixed_motion.py boundary build-bc/coarse --coarse
python3 -B docs/benchmarks/motion_pool.py run build-bc/coarse
# Recheck an existing pool without rerunning the simulations.
python3 -B docs/benchmarks/motion_pool.py report build-bc/coarse
```

The [fixed-motion inputs](fixed-motion.md#protocol), 5 A balanced
drive, annealed steel, bonded magnets, H1/H2, 50 µm stator-fixed offset,
50 µm ovality and nine angles from 0° to 30° are unchanged. The coarse
mesh uses a 15° minimum angle and a 1.428125 mm default element size
with maximum area enforced. Each isolated run follows the dense order,
then reverses it. Both GAMG orderings reuse interpolation. Keep one
MPI rank and one thread each for OpenBLAS and OpenMP. The runner
uses the same 70-minute timeout and 5 GiB per-process RSS acceptance
limit as the dense study.

Local Release build on a shared Xeon Platinum 8573C with a four-CPU
quota and 16 GiB memory, GCC 14.2, complex PETSc 3.22.5 and Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`. The pool needs Linux CPU
affinity support. It shares the first four allowed logical CPUs across
all processes and helpers. For this run they were CPUs 0–3. The
isolated timings used the original process affinity and quota.
