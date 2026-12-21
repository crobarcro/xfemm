# M7 | Isolated nonlinear sector qualification

[Series summary](native-newton-qualification-summary.csv) · [All points](native-newton-qualification.csv) · [Runner](native_qualification.sh) · [Validation](native_newton_qualification.py)

**Use an ordinary solver for these nonlinear sector drives.** No full,
hybrid or lagged method sustained a lead over the fastest ordinary
control on either schedule in either run. Warm global GAMG and warm
packed PCG traded first place on the phase series. Cold template and
cold global GAMG traded first place on the tooth reversal.

All **416 operating points** passed. Two repetitions covered 13 paths,
two seed policies and two independent schedules in 104 processes.
The largest final nonlinear residual was $7.655\times10^{-14}$.
No cold retry occurred. All 26 warm phase repeats preserved the field
bit for bit with one residual assembly and zero linear iterations.

## End-to-end results

Times include setup, all drives and post-processing. Each time pair
gives **run 1 / run 2** in seconds. Work counts give **cold / warm**
totals per series, including the final residual assembly at every point.
The two runs agreed exactly in assembly, iteration, factor build and
restart counts and final residuals. Setup took 0.093–0.479 s. Peak RSS is the maximum across
the two runs and both seed policies for each row. See the
[series CSV](native-newton-qualification-summary.csv) for separate
peaks, first and subsequent costs and all six crossover comparisons.
A trace iteration and a full PCG iteration have different costs.

### Six phase points including motion

| Path | Cold s | Warm s | Assemblies C / W | Iterations C / W | Peak MiB |
|---|---:|---:|---:|---:|---:|
| packed | 96.53 / 111.50 | 39.89 / 44.04 | 73 / 39 | 33,386 / 15,364 | 93.9 |
| global | 69.41 / 57.16 | 36.76 / 45.51 | 73 / 43 | 2,455 / 1,132 | 130.8 |
| gamg | 62.65 / 68.11 | 44.10 / 52.38 | 80 / 41 | 3,107 / 1,358 | 133.2 |
| tiles | 79.56 / 78.98 | 55.37 / 53.19 | 77 / 45 | 6,701 / 3,731 | 122.3 |
| triples | 92.77 / 93.95 | 51.49 / 55.13 | 80 / 45 | 6,191 / 3,267 | 117.8 |
| tiles-gamg | 207.87 / 255.66 | 138.94 / 91.31 | 81 / 44 | 5,576 / 2,810 | 126.0 |
| triples-gamg | 167.02 / 227.13 | 115.44 / 93.80 | 83 / 46 | 4,562 / 2,358 | 122.7 |
| hybrid | 317.67 / 374.93 | 170.20 / 171.37 | 73 / 40 | 32,045 / 16,592 | 132.3 |
| hybrid-gamg | 589.89 / 605.36 | 254.99 / 245.80 | 75 / 40 | 7,478 / 3,614 | 259.2 |
| lagged-tiles | 296.18 / 310.06 | 125.88 / 98.59 | 76 / 44 | 3,830 / 1,350 | 141.8 |
| lagged-triples | 213.95 / 164.97 | 76.77 / 74.00 | 78 / 44 | 3,873 / 1,371 | 134.9 |
| short-tiles | 385.37 / 371.55 | 145.11 / 136.72 | 86 / 43 | 1,993 / 657 | 163.7 |
| short-triples | 271.63 / 229.66 | 97.65 / 108.76 | 86 / 49 | 1,972 / 764 | 142.0 |

### Two tooth points including reversal

| Path | Cold s | Warm s | Assemblies C / W | Iterations C / W | Peak MiB |
|---|---:|---:|---:|---:|---:|
| packed | 38.31 / 40.39 | 32.24 / 31.34 | 26 / 27 | 12,242 / 12,349 | 87.7 |
| global | 26.65 / 20.64 | 26.94 / 28.20 | 30 / 27 | 868 / 870 | 129.0 |
| gamg | 22.31 / 23.67 | 28.87 / 36.86 | 27 / 28 | 1,064 / 1,029 | 126.3 |
| tiles | 30.18 / 26.24 | 25.73 / 34.29 | 27 / 27 | 2,334 / 2,331 | 122.4 |
| triples | 33.62 / 35.82 | 37.54 / 37.21 | 27 / 28 | 2,078 / 2,161 | 110.2 |
| tiles-gamg | 70.17 / 102.23 | 86.79 / 73.89 | 26 / 28 | 1,777 / 1,925 | 125.9 |
| triples-gamg | 57.97 / 39.04 | 71.47 / 59.55 | 27 / 28 | 1,447 / 1,504 | 124.8 |
| hybrid | 150.06 / 153.00 | 104.47 / 125.35 | 26 / 27 | 11,788 / 12,286 | 129.6 |
| hybrid-gamg | 203.06 / 248.73 | 187.91 / 226.32 | 26 / 29 | 2,586 / 2,960 | 234.6 |
| lagged-tiles | 119.38 / 120.64 | 138.94 / 84.58 | 32 / 27 | 1,842 / 1,879 | 159.6 |
| lagged-triples | 89.67 / 63.72 | 69.32 / 67.16 | 27 / 31 | 1,588 / 2,309 | 136.7 |
| short-tiles | 146.61 / 136.77 | 139.28 / 144.31 | 26 / 28 | 599 / 639 | 160.5 |
| short-triples | 86.83 / 88.71 | 94.08 / 115.48 | 27 / 29 | 610 / 653 | 138.6 |

### Where the time went

* **Full condensation.** With packed PCG, cold tiles beat cold ordinary
  packed PCG from point one in both runs on both schedules. Cold triples
  crossed at points two and one respectively on each schedule. On the
  phase series even warm tiles and triples never sustained a lead over
  warm packed PCG. On the tooth series cold tiles beat warm packed PCG
  from points two and one, but lost to cold GAMG. A crossover against
  only the cold packed control would overstate the case for elimination.
* **Partition size.** Warm phase tiles built 273 numerical factors and
  reused 266 symbolic patterns. Triples built 117 factors with 114 hits.
  Shrinking the trace from 1,198 to 762 rows reduced packed trace time
  from 7.46 / 7.28 s to 2.92 / 3.28 s. Local elimination grew from
  24.87 / 23.39 s to 30.86 / 33.23 s. The two partitions changed rank.
  GAMG reduced trace iterations on both, but its setup and solve time
  on these small traces outweighed the savings.
* **Hybrid elimination.** Both warm phase paths built 70 factors and
  reused 406. Local elimination took at most 2.07 s. The 29,606-row
  trace alone took 145.10 / 145.52 s with packed PCG and
  226.84 / 217.39 s with GAMG. This partition never paid for itself
  against any ordinary control. Hybrid GAMG also had the highest
  peak RSS at 259.2 MiB. Ordinary packed PCG stayed below 94 MiB.
* **Warm starts.** The phase repeat removes a whole solve. The other
  changes also benefited. On the 0.25° move warm packed PCG used
  1,935 iterations and six assemblies against 5,421 and twelve cold.
  On the tooth reversal a field from the opposite excitation can increase
  work. For example, warm
  hybrid GAMG needed 29 assemblies over the two points against 26 cold.
  The timings on this shared VM are too variable to rank close pairs.

### Cost of the preconditioner refresh

The table isolates the **second tooth point** from each warm series.
Times are run 1 / run 2 in seconds. Setup includes the initial set and
all replacements for that point. Trial time covers only aborted work.

| Partition | Budget | Assemblies | Iterations | Discarded | Restarts | Setup s | Trial s | Point s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Tiles | 128 | 14 | 1,177 | 256 | 2 | 40.50 / 30.89 | 2.19 / 1.78 | 56.46 / 43.58 |
| Tiles | 32 | 15 | 324 | 192 | 6 | 72.70 / 75.68 | 1.54 / 1.74 | 80.30 / 83.83 |
| Triples | 128 | 18 | 1,606 | 256 | 2 | 20.07 / 20.21 | 1.86 / 1.97 | 39.23 / 38.28 |
| Triples | 32 | 16 | 339 | 192 | 6 | 45.98 / 57.46 | 1.40 / 1.78 | 53.93 / 67.04 |

The shorter trial cut wasted iterations by a quarter but tripled
restarts. Preparing successful snapshots took 0.06–0.13 s in these
runs. During replacement the numerical factors alone occupied up to
28.16 MiB for tiles and 26.22 MiB for triples. Across all lagged
runs the 32-iteration budget incurred 200 restarts and discarded 6,400
iterations, compared with 92 and 11,776 at 128. Keep the existing
128-iteration diagnostic default. The setup cost gives little reason
to pursue a shorter fixed trial here.

## Numerical checks and scope

Largest absolute differences over all same-run comparisons follow.
Current and voltage agreed exactly. Winding force reached 17.54 N
in x and 6.37 N in y, so these comparisons exercise nonzero outputs.

| Quantity | Maximum difference |
|---|---:|
| Nodal magnetic vector potential | 2.857e−12 Wb/m |
| Circuit linkage | 5.080e−11 Wb-turn |
| Winding force x | 2.341e−12 N |
| Winding force y | 2.665e−12 N |
| AGE torque | 1.017e−11 N·m |

Maximum reported relative residuals for the full linear, private and
inner equations were 4.371e−10, 4.281e−10 and 3.919e−10. Exact, hybrid
and lagged diagnostics retained the M1–M6 acceptance checks for the
current equations. All solves use the same geometry and winding model.
This qualifies the nonlinear sector comparison only. The [independent
redraw](native-recovery.md) and [linear break-even counts](native-qualification.md)
remain separate linear results. No nonlinear full ring, distorted mesh
or independent nonlinear redraw was measured.

**Next step.** Keep the nonlinear experiments opt-in. Start J1 with a
rigid motion and an explicit coordinate control. Retain ordinary cold
and warm controls for N4. Defer optional M8 until a proposed partition
can plausibly save enough global iterations to cover local nonlinear
work. The linear ring benefit in L9 depended on numerical reuse that
changing steel tangents do not generally allow.

## What was measured

Use the 40,329-row 60° sector from [M5](native-warm.md#machine-series).
Start each series in a new process with one solver, one mesh and one
ordering. Do not run per-step reference solves inside the process.
Compare the exported fields and physical outputs afterwards. The
production defaults and numerical gates remain unchanged.

| CSV path | Method | Ordering | Linear solve |
|---|---|---|---|
| packed | Ordinary | Template | Legacy packed PCG |
| global | Ordinary | Global Cuthill–McKee | PETSc CG/GAMG |
| gamg | Ordinary | Template | PETSc CG/GAMG |
| tiles, triples | Full current elimination with M3 symbolic reuse | Template | Packed PCG on 1,198 or 762 trace rows |
| tiles-gamg, triples-gamg | Same elimination and reuse | Template | PETSc CG/GAMG on the same rows |
| hybrid, hybrid-gamg | M4 winding and magnet elimination | Template | Packed PCG or PETSc CG/GAMG on 29,606 trace rows |
| lagged-tiles, lagged-triples | M6 block preconditioner, 128-iteration trial | Template | Native PCG on all rows, legacy assembly |
| short-tiles, short-triples | Same with a 32-iteration trial | Template | Native PCG on all rows, legacy assembly |

The shorter trial is a sensitivity test for the large discarded work
in M6. It spends at most one quarter of the M6 trial budget before a
refresh. Both policies limit each linear step to 4,000 total iterations.
No numerical preconditioner survives a Newton attempt. The two lagged
partitions have different factor payloads and the same full operator.

For each path, run both cold and checked warm policies. Cold series
invalidate only the seed between points by toggling the native warm
policy. This keeps the ordinary solver's nonlinear residual checks
active and permits M3 symbolic reuse. A warm series starts cold, then
uses the last converged full field. Each process synchronizes one
logical view and builds the ordering once. H1 stiffness reuse and
H2 volume batching are enabled.

* **Phase** uses the M5 light drive, exact repeat, balanced high load,
  asymmetric drive, 0.25° motion and return to the light drive. The
  final point has the usual warm budget. The one-assembly forced
  rejection remains in the M5 and M6 correctness tests.
* **Tooth** uses the [M2 winding](native-tooth.md) at +5 A and −5 A.
  The circuit layout changes, so its setup and first solve are separate
  from the phase sweep. The winding current is in the shared runner's
  `slot0` column and the fourth circuit is named `test_tooth`.

## Equivalence and cost definitions

The reader requires a complete schedule, the intended backend,
ordering and seed decisions, one view and order, zero materialisations,
finite outputs and the expected build, reuse and restart counts. It
rejects unplanned cold retries. Each final constrained nonlinear
residual must be at most $10^{-12}$. Keep the [M1 linear tolerances](native-newton.md#what-the-measurements-establish).
Ordinary solves use the $10^{-12}$ sector precision. Packed trace and
lagged solves request $10^{-14}$ or tighter. PETSc uses the explicit
$10^{-12}$ KSP override. For condensed and preconditioned
paths the current full and inner residual limits are $10^{-5}$ and
the private limit is $10^{-8}$. M1–M6 separately check individual
updates against independent solves. M7 times the paths without those
extra solves.

At each drive compare **every** path with all six ordinary controls
in the same run. Map every output vector to logical node order using
the actual backend permutation. Require identical coordinates first.
This preserves distinct IDs at coincident points. Apply the
[L9 field and circuit gates](native-qualification.md) to potential,
current, linkage and voltage. Compare AGE torque and the two Lorentz
force components over all circuit labels using G5.4 tolerances.
The AGE force integral only evaluates a full ring. A sector zero from
that integral would give no force check. The sector winding load is
a different observable from full-ring unbalanced magnetic pull.

* `setup_s` starts before reading the fixture and includes meshing,
  synchronization, ordering and partition selection. `point_s` includes
  changes to the drive, the solve, FPProc circuit outputs, winding force
  and AGE torque. `cumulative_s` charges setup once plus every point
  through that row. The summary's `first_s` includes setup. The median
  of later points includes the exact repeat for the phase series.
* Use [L9 sustained crossover](linear_sweep.py). The break-even count
  is the first one-based prefix strictly faster than the control at
  that prefix and every remaining prefix. A tie ends a lead. `vs_best`
  compares against the cheapest of all six ordinary prefixes at each
  length. `none` applies only to the measured schedule. Do not extrapolate
  from a median or concatenate the two different circuit layouts.
* `process_s` and `peak_KiB` cover the whole process including diagnostic
  exports. They are repeated on each point. Field serialization and
  logging are outside the timed prefixes. The RSS includes FPProc
  and full tangent storage. It excludes the separate validation process.
* `assembly_s` and `linear_s` are subsets of solve time. For exact
  elimination `local_s` includes `factor_s`. `trace_assembly_s` measures
  retained matrix preparation and insertion. `trace_s` includes the
  backend's setup and solve. `recovery_s` covers reconstruction.
  These timers need not sum to the solve total.
* For lagged runs `pc_setup_s` includes initial and replacement
  preconditioners. `snapshot_s` measures current matrix and vector
  preparation for successful PCG runs. `discarded_s` includes all work
  of aborted linear trials, including their own snapshots. Discarded
  iterations count toward `iterations`. `lagged_bytes` counts numerical
  factor payload. `overlap_bytes` counts both old and new payloads during
  refresh, excluding maps, workspaces and allocator overhead.
* Method-specific counters are zero when unused. In particular the
  ordinary solver reports the final nonlinear residual and aggregate
  work only. It does not populate the condensed step records for
  corrections, exact factors or intermediate equation residuals.

## Reproduce

Use the [M1 Release build](native-newton.md#reproduce), GCC 14.2,
pinned Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b` and
single-rank complex PETSc 3.22.5. The cfemm source tree at
`f151a1a799b5778ec2e4a9ef6ca31c32c87c5309` is
`85b9469e7576f89cb17875bc4e1eeb1e8eae4902`. The SHA-256 of
`mfemm/testing/radial_machine/data/radial_machine_tiled.json` is
`5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
No RNFoundry checkout is required.

Each invocation of the [shell runner](native_qualification.sh) uses
one thread, packed storage and `-ksp_rtol 1e-12 -ksp_max_it 4000`
for PETSc. It uses a fresh process for each of phase and tooth, with
a 70-minute timeout and 5 GiB RSS acceptance ceiling. Use GNU time,
Bash, Python 3.9+, NumPy and SciPy. Run from the checkout root.

```bash
set -eu
mkdir -p results
variants=(packed-cold global-warm short-tiles-warm hybrid-gamg-warm
  hybrid-cold tiles-cold gamg-warm triples-cold lagged-tiles-warm
  short-triples-cold hybrid-warm lagged-triples-cold global-cold
  hybrid-gamg-cold packed-warm short-tiles-cold tiles-warm
  lagged-tiles-cold gamg-cold triples-warm lagged-triples-warm
  short-triples-warm)
{
  for v in "${variants[@]}"; do echo 1 "$v"; done
  for ((i=${#variants[@]}-1; i>=0; i--)); do echo 2 "${variants[i]}"; done
  extra=(triples-gamg-cold tiles-gamg-warm tiles-gamg-cold triples-gamg-warm)
  for v in "${extra[@]}"; do echo 1 "$v"; done
  for ((i=${#extra[@]}-1; i>=0; i--)); do echo 2 "${extra[i]}"; done
} >results/order
xargs -n2 -P4 --process-slot-var=slot bash -c '
  taskset -c "$((slot+1))" bash docs/benchmarks/native_qualification.sh results newton "$1" "$2"
' _ <results/order
python3 -B docs/benchmarks/test_native_qualification.py
python3 -B docs/benchmarks/native_newton_qualification.py results results
```

Measurements used four workers pinned to separate logical CPUs 1–4
on a shared Xeon Platinum 8573C VM with a four-CPU quota and 16 GiB
RAM. Within each group the second run reversed the dispatch order.
The four full GAMG variants were added as a separate group at the
end. The command above reproduces the queue with GNU xargs. Each
worker takes the next path as it becomes available. CPU placement and contention can
vary between measurements. Process isolation separates solver memory
and prevents cross-path reuse. It does not isolate memory bandwidth
or CPU frequency. Brief build and validation jobs also shared the VM
during the first group. For a serial run on another machine replace the
`xargs` command with the following loop.

```bash
while read -r run variant; do
  bash docs/benchmarks/native_qualification.sh results newton "$run" "$variant"
done <results/order
```

## Regression coverage

Release CTest passed all 117 enabled tests on pinned Tangle with legacy
and again with PETSc, and 115 on Triangle with legacy and PETSc disabled.
Each suite had five previously disabled tests. Coverage includes the
mixed-ring trial budget and reset, logical ordering, native equivalence,
circuit checks, warm starts and the nonlinear sector. Tangle also
exercised template multigrid. The new extended tooth qualification
passed separately. Other extended machine jobs were excluded.
All seven Python tests passed. Regenerating the L9 CSVs from its
previous exports reproduced both files byte for byte.

From the Tangle build described above, run the following commands.
Use a separate checkout for Triangle because the builds share the
source tree's binary directory. Configure that checkout with
`-DXFEMM_MESHER_BACKEND=Triangle -DXFEMM_USE_PETSc=OFF` in Release,
leave extended tests off and run the legacy command.

```bash
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -j2 -LE extended-machine \
    --no-tests=error --output-on-failure
done
ctest --test-dir build -R '^instanced_newton_qualification$' \
  --no-tests=error --output-on-failure
```
