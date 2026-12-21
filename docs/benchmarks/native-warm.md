# M5 | Checked warm starts for condensed Newton solves

[Operating points](native-warm.csv) · [Successful updates](native-warm-steps.csv) · [Validator](native_hybrid.py) · [Seed lifetime](../instanced-mesh-condensation.md#m5-checked-warm-starts)

**All 32 sector comparisons passed.** Each comparison checked two
condensed paths against an ordinary cold solve. Of the 64 candidate
solutions, 16 started cold, eight repeated a drive exactly, 32
converged from a different operating point and eight used a deliberately
forced cold retry. Every exact repeat finished with one full residual
assembly and zero trace iterations. No unplanned retry occurred.

## Trace iterations

Each cell gives **warm / fresh cold** Krylov iterations for the same
operating point, partition and backend. The trace is the retained
system after elimination. Counts include corrections. They exclude
the ordinary and independent verification solves.

| Backend | Partition | Balanced high | Asymmetric | Motion only | Tooth reversal |
|---|---|---:|---:|---:|---:|
| Packed PCG | Full tiles | 762 / 1214 | 577 / 1214 | 594 / 1156 | 1208 / 1211 |
| Packed PCG | Full triples | 658 / 1163 | 574 / 1006 | 596 / 1007 | 1074 / 991 |
| Packed PCG | Hybrid | 3412 / 5739 | 2949 / 5270 | 2488 / 5202 | 6606 / 6108 |
| PETSc GAMG | Full tiles | 663 / 962 | 515 / 888 | 376 / 1062 | 1037 / 889 |
| PETSc GAMG | Full triples | 465 / 755 | 404 / 708 | 426 / 786 | 744 / 687 |
| PETSc GAMG | Hybrid | 639 / 1427 | 622 / 1273 | 671 / 1289 | 1695 / 1321 |

A full-field seed reduced trace iterations in every phase-current
and motion comparison. On the 0.25° move, full tiles with GAMG needed
6 assemblies instead of 15. The tooth reversal raised the driven
tooth's mean flux density from 0.238 to 2.024 T. Five of the six
paths needed more iterations with the seed. Hybrid GAMG needed 16
assemblies instead of 13. The residual check establishes accuracy
but cannot predict the cost of convergence. Keep warm starts opt-in
and include the reversal alongside the phase changes in M6.

## Rejection and recovery

All eight retries reproduced the fresh cold assembly and iteration
counts. Reported differences in nodal potential, flux linkage, voltage
and torque were zero. Each rejected attempt also cost one assembly and
one recovered field solve. The table separates the trace iterations of
that discarded update from the cold retry. The one-assembly limit is
artificial and gives no estimate of how often real drives require a retry.

| Partition | Packed discarded | Packed retry | GAMG discarded | GAMG retry |
|---|---:|---:|---:|---:|
| Full tiles | 86 | 1039 | 72 | 888 |
| Full triples | 75 | 1005 | 57 | 771 |
| Hybrid | 435 | 5278 | 102 | 1163 |

Both tables count the hybrid run once per backend. Its printed step
records matched between the two full controls. The CSVs include both
runs. Across all successful trajectories, 492 field solves and 56
corrections took 99,755 trace iterations. Discarded steps added 1,364.
There were 1,796 numerical factor builds, 3,304 exact hits within hybrid
attempts and 5,100 load reductions on successful trajectories.

## Accuracy

| Maximum absolute difference | Nodal potential (Wb/m) | Flux linkage (Wb) | Voltage (V) | AGE torque (N·m) |
|---|---:|---:|---:|---:|
| Full vs ordinary | 2.39e-12 | 3.25e-11 | 0 | 8.15e-12 |
| Hybrid vs ordinary | 1.72e-12 | 3.05e-11 | 0 | 5.14e-12 |
| Hybrid vs full | 3.09e-12 | 2.10e-11 | 0 | 8.09e-12 |
| Full vs fresh cold full | 1.09e-12 | 1.34e-11 | 0 | 7.62e-12 |
| Hybrid vs fresh cold hybrid | 1.44e-12 | 2.57e-11 | 0 | 7.60e-12 |

Maximum final nonlinear residuals were 7.65e-14 for ordinary, 7.60e-14
for full and 7.55e-14 for hybrid. The largest scaled raw or relaxed
step discrepancy was 2.94e-8. The maximum trace, full and private
equation residuals were 3.92e-10, 4.37e-10 and 4.28e-10 respectively.
Across the 33,501 steel triangles, the largest scaled hybrid tangent,
load and permeability discrepancies were 3.76e-12, 7.30e-12 and 8.54e-12.
At shared M4 drives the printed cold assembly counts and nonlinear
residuals matched M4, as did the condensed cold trace iteration counts.

## What the experiment checks

Start with the [M4 mixed ring](../../cfemm/fsolver/test/native_static2d_test.cpp).
The observer compares all 24 entries of the initial internal field,
including previously eliminated rows, at each of the 12 B-H triangles.
Check a repeat at 750 A and a changed drive at 755 A against a fresh
solve. For both full and hybrid condensation, limit the warm attempt
at −500 A to one assembly. The trial has already recovered an update
when it reaches the limit. Compare the retry's field, assembly count
and Krylov iteration count with an independent cold session.

Next request 400 A and inject a failure in the cold retry. No new result
or solution ID is published. Restoring −500 A recovers the previous
field in one assembly. A stale trial cannot be accepted. Reinstalling
the partition discards the field but retains the ordering. Periodic and
antiperiodic tests separately check exact repeats and preservation of
an explicitly accepted state when the diagnostic rejects it as an input.

### Machine series

Use the [M4 sector](native-hybrid.md). Compare full condensation by
tiles or grouped stator triples with hybrid elimination of 12 winding
sides and two magnets. Each process contains an independent cold
ordinary solve at every point, a full condensation session and a
hybrid session. At each changed point also start two independent cold
sessions using the same partitions as the candidates. Check the current
equation at every recovered step. Compare potential, circuit current,
flux linkage, voltage and AGE torque at convergence. Use the existing
[M1 residual limits](native-newton.md#what-the-measurements-establish)
and [M2 tangent and tooth gates](native-tooth.md). Warm constitutive
coverage includes iteration zero.

| Series | Point | Inner AGE | Phase currents in A | Test winding in A | Purpose |
|---|---:|---:|---|---:|---|
| warm | 0 | 5.25° | 0.125, −0.0625, −0.0625 | absent | Cold light load |
| warm | 1 | 5.25° | 0.125, −0.0625, −0.0625 | absent | Exact repeat |
| warm | 2 | 5.25° | 5, −2.5, −2.5 | absent | Balanced high load |
| warm | 3 | 5.25° | −1.25, 0.5, 0.25 | absent | Asymmetric drive |
| warm | 4 | 5.50° | −1.25, 0.5, 0.25 | absent | Rotor motion only |
| warm | 5 | 5.25° | 0.125, −0.0625, −0.0625 | absent | Forced rejection and cold retry |
| warm-tooth | 0 | 5.25° | 0, 0, 0 | +5 | Cold tooth control |
| warm-tooth | 1 | 5.25° | 0, 0, 0 | −5 | Local saturation |

The outer angle stays at zero. The two series use separate sessions
and circuit layouts. The ordinary solution is always independent of
both candidates. A repeated seed still has to pass the full constrained
residual check. The final phase point uses the one-assembly diagnostic
budget to exercise rejection reproducibly. All other warm attempts
retain the usual 25-assembly bound. The cold limit is 100.

### Reading the files

The points CSV follows [M4](native-hybrid.md#checks). Unprefixed values
describe full condensation. The `hybrid_` prefix describes the mixed
partition. `initial` is the first attempt's starting residual, `seed`
records the initial field and `trace_seed` records projection into the
first trace solve. `retry` indicates that a cold retry supplied the
reported solution. `rejected_steps` and `rejected_iterations` give the
discarded work separately. `cold_` columns report same-partition cold
controls and differences from them. They are blank at initial and
repeat points. Other errors compare against ordinary or, for
`hybrid_paired_`, against full condensation.

The steps file records successful trajectories, including cold retries.
An exact repeat has no step row or factored domains. For a rejected
attempt, count its assembly and iterations in addition to the successful
trajectory when evaluating total work. Process time and peak KiB are
repeated per series and include all controls. CPU resources were shared
with other tests. These measurements cannot establish an isolated
memory cost, end-to-end speedup or break-even count.

## Regression coverage

| Release configuration | Passed |
|---|---:|
| Pinned Tangle, legacy backend, excluding extended machine tests | 117/117 |
| Pinned Tangle, PETSc backend, excluding extended machine tests | 117/117 |
| Triangle, legacy only | 115/115 |
| M5 extended machine CTests, packed PCG | 2/2 |

Five existing disabled tests in each ordinary suite were excluded.
The eight measured processes below exercise both backends and both
full controls. The M5 machine runs cover the 60° sector only. Full-ring
nonlinear qualification and isolated costs remain open. Reprocessing
the original M4 logs with the updated validator reproduced both M4
CSVs byte for byte.

## Reproduce

Use the [M1 Release build](native-newton.md#reproduce) with extended
machine tests enabled. The cfemm tree was
`0cf9970517931a206b57c63a32f289173158fe4e`. Use pinned Tangle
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
ctest --test-dir build -R '^instanced_newton_warm(-tooth)?$' \
  --no-tests=error --output-on-failure
export XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS='-ksp_rtol 1e-12 -ksp_max_it 4000'
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  extra=()
  if [[ $backend == petsc ]]; then extra=(--multigrid); fi
  for plan in tiles triples; do
    for mode in warm warm-tooth; do
      out=results/$backend-$plan-$mode
      /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
        cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
        --instance-divisor 6 --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
        --stiffness-cache on --batch-volume --verify-newton "$plan" "$mode" "${extra[@]}" \
        >"$out.log" 2>&1
    done
  done
done
python3 -B docs/benchmarks/native_hybrid.py --warm results results
```
