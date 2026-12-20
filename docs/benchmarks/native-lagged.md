# M6 | Lagged block factors in a full Newton solve

[Operating points](native-lagged.csv) · [Successful steps](native-lagged-steps.csv) · [Validator](native_hybrid.py) · [Equations](../instanced-mesh-condensation.md#m6-lagged-block-preconditioning)

**All 32 sector comparisons passed with bounded reuse.** The solver kept
the current constrained Newton equations throughout. On high load,
asymmetric excitation and rotor motion the initial preconditioner lasted
the entire warm attempt. The saturated winding reversal required two
refreshes per attempt. Keeping the same factors indefinitely failed
the warm-start check in the [initial experiment](#why-the-preconditioner-can-be-refreshed).

## Measured work

Each cell gives **full PCG iterations / nonlinear assemblies**, including
the final residual assembly. The two assembly backends produced the
same iteration counts per partition. Both are recorded in the CSVs.

| Operating point | Tiles | Grouped triples | PCG restarts per solve |
|---|---:|---:|---:|
| Cold light drive | 635 / 13 | 635 / 13 | 2 |
| Exact repeat | 0 / 1 | 0 / 1 | 0 |
| Balanced high drive | 202 / 7 | 239 / 8 | 0 |
| Asymmetric drive | 361 / 10 | 361 / 10 | 0 |
| Rotor motion only | 83 / 7 | 67 / 6 | 0 |
| Forced rejection, successful cold retry only | 635 / 13 | 635 / 13 | 2 |
| Cold tooth control | 702 / 13 | 703 / 13 | 2 |
| Tooth reversal into saturation | 1177 / 14 | 1606 / 18 | 2 |

The successful trajectories contained 260 field solves and 28
corrections. Of 288 solves, 28 built initial factor sets, 32 restarted
with fresh factors and 228 used earlier factors throughout. These
60 sets contained 300 private factors and 60 trace factors in total.
For tiles the factor payload was 14,766,104 bytes per set, including
the factor on 1,198 interface rows. For triples it was 13,746,552
bytes with 762 interface rows.

There were 16,386 current PCG products and 16,082 preconditioner
applications. The latter **include 4,096 discarded iterations** before
restarts (25.5%). The four separately forced M5 warm rejections each
cost one more assembly, one factor set and one iteration before the
cold retry. Every successful retry reproduced the original cold
light-load steps. No other Newton attempt retried cold.

## Accuracy

| Maximum absolute difference | Potential (Wb/m) | Flux linkage (Wb) | Voltage (V) | AGE torque (N·m) |
|---|---:|---:|---:|---:|
| Lagged PCG vs ordinary cold | 1.96e-12 | 3.12e-11 | 0 | 7.68e-12 |
| Lagged PCG vs cold exact condensation at changed points | 1.92e-12 | 2.51e-11 | 0 | 7.14e-12 |

The largest final nonlinear residual was 7.61e-14 for the lagged
candidate. The maximum scaled discrepancy from the independent
full solve, before or after relaxation, was 2.39e-8. Maximum full
and private equation residuals were 2.28e-10 and 2.25e-10.
The ordinary and exact cold control assemblies and residuals and
the exact cold trace iteration counts matched [M5](native-warm.csv)
where those controls were run. The driven tooth mean rose from
0.238 to 2.024 T. The adjacent means were 0.389 and 0.602 T after
reversal. Both paths passed the individual steel tangent checks.

## Implications for M7

The [M7 results](native-newton-qualification.md) now cover both
trial budgets and the isolated ordinary and exact controls.

Keep both partitions in the comparison. Triples needed fewer iterations
on the rotor move but four more assemblies than tiles on the reversal.
For that reversal, both partitions rebuilt at steps 1 and 4. The triples
trajectory later damped two updates. Partitions can change the numerical
trajectory even when their final solutions agree.

A full iteration applies the entire current tangent and solves with
every private factor twice plus the interface factor once. Its cost
differs from a trace iteration in M5. For M7, measure isolated time
and peak memory on identical loads, including factor setup, discarded
work, current matrix copies and any overlap of old and new factors.
Compare a shorter trial budget on the reversal with the 128-iteration
control. Use packed PCG and both global and template-ordered GAMG.
These sector measurements support keeping the diagnostic opt-in.

## Why the preconditioner can be refreshed

In the first machine experiment (commit
`d9a268896884102951154025c8307ed9e16afcc7`), each attempt kept
its initial factors throughout. For the +5 A control, both backends
required 7,246 full iterations with tiles and 7,826 with triples.
The initial tangent needed two iterations with tiles. The second
needed 857. All four −5 A reversals failed the benchmark's required
warm sequence. An instrumented repeat with PETSc assembly and tiles
showed the second warm tangent exhausting 4,000 PCG iterations. The
session retried cold. Counting that result as a warm success would
hide the failed trial. To reproduce the initial experiment use the
`lagged-tooth` commands below at that commit.

For the measured series below, limit a stale trial to 128 iterations.
This is an experimental budget, chosen well below the hundreds of
iterations observed after the first cold tangent. If it is exhausted,
discard the PCG iterate, rebuild the preconditioner from the current
tangent, and restart on the same system. Charge those iterations
against the same 4,000 limit. The stopping tolerances and M5 retry
policy are unchanged. The tables and CSVs exclude the initial experiment.

## Tests in development order

1. In the [analytical test](../../cfemm/fsolver/test/native_retained_system_test.cpp),
   freeze the two private factors and the trace factor at the first
   [M1 cubic tangent](native-newton.md#checks-in-development-order).
   Check all four rows against the analytical field and correction at
   each of ten iterates, including the prescribed increment. The first
   two updates use half relaxation. The solution is $(1,1,-1,1.25)$.
2. Build the preconditioner from the identity. Then change the private,
   retained and coupling entries and solve

   $$
   \begin{pmatrix}
   4096 & -2 & 0 \\
   -2 & 3 & -1 \\
   0 & -1 & 2
   \end{pmatrix} x =
   \begin{pmatrix}4092 \\ 5 \\ -4\end{pmatrix}.
   $$

   A single application of the old inverse returns the RHS. A
   one-iteration PCG budget reports failure and preserves the output
   buffer. With the normal budget, require at least three iterations,
   the solution $(1,2,-1)$ within $10^{-11}$ and relative residual
   below $10^{-12}$. Then force a one-iteration trial with refresh
   enabled. Check one discarded iteration, one iteration with fresh
   factors, and successful reuse at the next solve. Also check an
   exact seed, zero load with a nonzero seed and rejection of negative
   curvature.
3. Run the [M5 mixed ring](../../cfemm/fsolver/test/native_static2d_test.cpp)
   through the lagged session. Verify full-field guesses, zero work
   after the exact repeat assembly, fresh factors on a controlled retry,
   failed retry isolation, stale trial rejection and partition invalidation.
4. Repeat the [M5 machine series](native-warm.md#machine-series) on
   the 40,329-row sector. Start with the M2 test winding and its local
   saturation check. Separately run the light drive, exact repeat, high
   load, asymmetric drive, motion-only change and forced rejection.
   Use the M5 one-assembly warm budget only at that last point.

## Controls and accounting

The backend column identifies the implementation assembling the
constrained system and solving the ordinary, independent full-step
and cold exact condensation controls. Both candidates use the same
native full-space PCG algorithm. PETSc GAMG and packed legacy PCG
provide independent controls. No backend substitution occurs.

* Use an ordinary cold session at every point. Compare nodal potential,
  circuit outputs and AGE torque at convergence. Verify every raw field
  or correction and the relaxed update against an independent full
  solve at the current iterate. Reassemble for the nonlinear residual.
* At each changed point, including the forced retry, also compare
  directly against a fresh cold **exact** Newton condensation session
  with the same partition. The `cold_` columns describe this control.
  Its iterations act on the trace. Compare the cold lagged retry with
  the first cold lagged light-load point for iteration counts.
* The `retained` column counts interface rows in the preconditioner.
  All 40,329 rows participate in every candidate PCG solve.
  `lagged_builds` counts private factors plus one trace factor.
  `factor_bytes` counts stored pivots and lower entries, excluding
  couplings, maps, workspace and allocation overhead. `builds` counts
  exact current elimination outside preconditioning and stays zero.
* Each iteration uses one preconditioner application and one current
  product. Add a product for the explicit residual at exit and another
  on a seeded first field solve. `pcg` measures the reapplied action.
  `full` and `interior` check the original backend rows. Both use
  the full current RHS norm. See the [M1 limits](native-newton.md#what-the-measurements-establish).
* Only successful trajectories appear in the step CSV. Rejected work
  appears separately in the points CSV. A rejected attempt here builds
  one additional set of factors. Exact repeats have no step rows.
  Within a successful step, `restarted_iterations` counts the work
  discarded before a PCG restart. It is included in `iterations`.
  This differs from rejecting an entire Newton attempt.
  Process seconds and peak KiB include all controls and are repeated
  per series. The processes shared a four-CPU Xeon Platinum 8573C VM
  with 16 GiB RAM. These data cannot establish isolated speedup or
  break-even counts.

## Regression coverage

| Release configuration | Passed |
|---|---:|
| Pinned Tangle, legacy backend, excluding extended machine tests | 117/117 |
| Pinned Tangle, PETSc backend, excluding extended machine tests | 117/117 |
| Triangle, legacy only | 115/115 |
| M6 extended CTests, packed PCG controls | 2/2 |

Each ordinary suite excludes five existing disabled tests. The eight
standalone processes cover both assembly backends and both partitions.
M6 uses the 60° machine sector. Full-ring nonlinear qualification remains
open. The updated validator reproduced both M4 and both M5 CSVs byte for
byte. It also rejected 27 deliberately damaged M6 logs, including
incorrect seed, restart, factor, iteration and residual records.

## Reproduce

Use the [M1 Release build](native-newton.md#reproduce) with extended
machine tests enabled. The cfemm tree was
`11a76e50866634d47c8051c9362c7be5c044c54d`. Use pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, GCC 14.2 and single-rank
complex PETSc 3.22.5. The unchanged fixture SHA-256 is
`5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
The shared Xeon Platinum 8573C VM had a four-CPU quota and 16 GiB RAM.
Run from the repository root with Bash, GNU time, timeout and Python 3.
No RNFoundry checkout is required.

```bash
set -eu
mkdir -p results
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -LE extended-machine \
    -j2 --no-tests=error --output-on-failure
done
ctest --test-dir build -R '^instanced_newton_lagged(-tooth)?$' \
  --no-tests=error --output-on-failure
export XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS='-ksp_rtol 1e-12 -ksp_max_it 4000'
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  extra=()
  if [[ $backend == petsc ]]; then extra=(--multigrid); fi
  for plan in tiles triples; do
    for mode in lagged-tooth lagged; do
      out=results/$backend-$plan-$mode
      /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
        cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
        --instance-divisor 6 --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
        --stiffness-cache on --batch-volume --verify-newton "$plan" "$mode" "${extra[@]}" \
        >"$out.log" 2>&1
    done
  done
done
python3 -B docs/benchmarks/native_hybrid.py --lagged results results
```
