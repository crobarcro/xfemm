# A cheaper guard for the fine-grid Chebyshev smoother

The [#167 investigation](gamg-iterations.md) showed that on the dense
moving ring, the initial GAMG estimate and later Chebyshev estimates
both missed a high-frequency mode near the air gap. Increasing both
estimation limits from 10 to 30 improved dense convergence, at the cost
of extra memory and a slowdown on coarse. This follow-up tests a
matrix-dependent alternative on the same two meshes and two orderings.

**Dense end-to-end time fell by a factor of 2.84 in template order and
2.50 in global order against fresh default controls.** Peak RSS fell by
72–74 MiB. On coarse the guard left all 144 linear solves alone, with
unchanged iteration counts and byte-identical field exports in both
orderings. These are historical measurements from the diagnostic executable.
The [subsequent qualification](gamg-repeats.md) led to a default guard
for [compatible GAMG solves](../native-multigrid.md#spectral-guard).

## How the guard works

For the real symmetric constrained Newton matrix A with positive diagonal
D, the Jacobi-scaled operator is similar to the symmetric matrix
D⁻¹ᐟ² A D⁻¹ᐟ². Let B = I − D⁻¹ A and start with unit weights. Each pass
computes

```text
y[i] = sum(j ≠ i, abs(A[i,j]) * w[j]) / A[i,i]
U    = 1 + max(i, y[i] / w[i])
w[i] = max(1, y[i]) for the next pass
```

For any positive w the maximum ratio is the infinity norm of B after
diagonal similarity scaling by w. This bounds the spectral radius of
B, hence U bounds the top eigenvalue of D⁻¹ A in exact arithmetic.
The weight floor handles isolated prescribed rows. Scanning the CSR
data needs two real vectors and no extra sparse matrix. Permuting rows
and columns together preserves the mathematical bound. The sums are
ordinary floating-point operations without directed rounding.

A diagonally dominant matrix gives U ≤ 2 on the first pass. The study
uses 2.2 as a heuristic trigger, allowing the same 10% upper margin as
the PETSc Chebyshev setup. It stops early at or below that trigger.
After at most five passes, if U still exceeds 2.2, the experiment sets
the finest Jacobi/Chebyshev interval to [U/11, U], preserving PETSc's
usual 1:11 endpoint ratio. The lower endpoint is a smoothing target.
There is no assertion that it bounds the smallest eigenvalue.

The trigger does **not** certify that PETSc's automatic range covers
every unguarded system. It is a practical screen. The scan runs on each
new operator. After the first intervention the study updates the explicit
interval for every subsequent matrix in that nonlinear attempt, even if
U falls. A new pose starts with a fresh solver and clears this state.
The coarse grids, smoothed aggregation construction, interpolation reuse,
CG tolerance and iteration cap retain their original settings.

The original study used the optional Linux diagnostic executable. The
timed path switches off matrix capture, the diagnostic PETSc event
logger, geometry scans and residual re-evaluation. It includes the bound
calculation, any explicit smoother setup and a per-solve record. The
method assumes sequential AIJ, real coefficients, positive diagonals
and ordinary diagonal Jacobi scaling on a Chebyshev fine level. This
experiment covers a single rank and PETSc 3.22.5. It does not qualify
distributed, harmonic or different smoother configurations.

## Frozen systems at 0°

The original eight constrained matrices per mesh, loads, initial guesses
and reference vectors were replayed in template order and under the same
symmetric permutation used for global ordering. The initial system
hashes match [the original archive identities](gamg-replay-summary.csv).
The first two result columns are [previously measured counts](gamg-replay.csv)
on those systems. The last two are from this follow-up.

| Mesh and ordering | Default iterations | Both 30 | Guard | Explicit intervals |
|---|---:|---:|---:|---:|
| Coarse template | 466 | 492 | 466 | 0/8 |
| Coarse global | 421 | 437 | 421 | 0/8 |
| Dense template | 1,700 | 515 | 477 | 8/8 |
| Dense global | 1,628 | 542 | 524 | 8/8 |

On the dense first matrix the unweighted bound was 2.899. Five passes
tightened it to 2.341, above the 2.200 independent Rayleigh quotient.
The driver reads back PETSc's actual fine-level targets and checks every
explicit upper endpoint. All 32 solves reached KSP_CONVERGED_RTOL.
The largest true relative residual was 1.34e-11 and largest relative
solution difference from the frozen reference was 1.31e-11. The coarse
template replay reproduced every captured vector exactly. Replay clocks
include instrumentation and overlapped other checks. Use the motion
results for timing comparisons.

## Live motion

Use the same stator-fixed 50 μm offset, 50 μm ovality, 29-point steel,
5/−2.5/−2.5 A drive and expanded FPProc outputs as in the
[original study](gamg-iterations.md#end-to-end-validation). The two
meshing settings yield 102,462 nodes and 201,972 triangles on coarse,
243,108 nodes and 482,976 triangles on dense. At each size, all methods
share the mesh and 0–30° schedule in 3.75° steps. Each move starts cold.
The H1 and H2 controls, interpolation reuse within a position, logical
mesh indexing and `-ksp_rtol 1e-12 -ksp_max_it 4000` are common.

| Mesh and order | Method | Iterations | Linear s | End-to-end s | Peak MiB |
|---|---|---:|---:|---:|---:|
| Coarse template | Default | 3,945 | 144.46 | 177.59 | 313.60 |
| Coarse template | Both 30 | 4,158 | 166.43 | 198.02 | 339.03 |
| Coarse template | Guard | 3,945 | 140.85 | 172.82 | 313.58 |
| Coarse global | Default | 3,878 | 146.34 | 178.89 | 311.56 |
| Coarse global | Both 30 | 4,032 | 168.04 | 199.49 | 346.41 |
| Coarse global | Guard | 3,878 | 144.22 | 175.97 | 310.63 |
| Dense template | Default | 15,896 | 1,479.87 | 1,562.29 | 682.42 |
| Dense template | Both 30 | 4,386 | 570.01 | 661.90 | 726.15 |
| Dense template | Guard | 4,218 | 463.31 | 550.12 | 609.96 |
| Dense global | Default | 14,499 | 1,410.35 | 1,496.33 | 683.73 |
| Dense global | Both 30 | 4,437 | 520.32 | 604.83 | 763.68 |
| Dense global | Guard | 4,467 | 505.08 | 599.68 | 609.87 |

All 12 sweeps are fresh. Against both estimators at 30, the dense
template guard took 16.9% less time and 116 MiB less memory. In global
order it used 154 MiB less memory but needed 30 more iterations.
Treat the 0.9% time difference there as a tie. The small apparent coarse
time gains against the default are also within likely timing variation.
The scans add work even when no change is made.

| Mesh and order | Linear solves | Explicit intervals | Matrix scans | Bound s |
|---|---:|---:|---:|---:|
| Coarse template | 72 | 0 | 162 | 0.55 |
| Coarse global | 72 | 0 | 162 | 0.65 |
| Dense template | 70 | 70 | 350 | 3.56 |
| Dense global | 70 | 70 | 350 | 3.97 |

The dense upper endpoints ranged from 2.3408 to 2.3464 across the live
solves. Computing the bound took less than 0.7% of total time on every
sweep. The explicit setting avoids the fine smoother's subsequent
estimation work. Peak RSS measures the whole process, so these runs
cannot assign the memory difference to individual PETSc allocations.

All cases used 81 assemblies on coarse and 79 on dense, with zero
retries. The eight default and longer-estimator controls reproduced the
previous iteration counts. Against both same-mesh default orderings the
largest absolute nodal difference was 1.12e-13, force component
difference 3.87e-11 N, torque difference 9.59e-13 N·m and linkage
difference 1.56e-14 Wb-turn. Phase currents and voltages agreed exactly.
The existing clearance, area, steel range, coordinate, seed, rejected
movement and unchanged-repeat checks all passed.

The end-to-end clock charges preparation once, mesh and ordering work,
edits, validation, assembly, solution and post-processing. Peak RSS is
the GNU time maximum for one process including export, rejected edit
and the unchanged warm repeat. Those last two checks are excluded from
the nine-point timing and iteration totals. The bound clock measures
the CSR scan and workspace management. It sits inside the solve clock.

Run order at each density was default, both 30, guard in template order,
then guard, both 30, default in global order. All twelve processes ran
serially, pinned to CPU 2 with one MPI rank and one BLAS/OpenMP thread
on a shared Xeon Platinum 8573C VM (four CPUs of quota, 16 GiB RAM).
One sweep per combination gives observed times, with no statistical
error bars. The comparison concerns the PETSc stage of the
[performance report](performance-guide.md). The untiled cold benchmark
uses different triangles and is excluded from the ratios.

## Recommendation

The [sector qualification](gamg-sectors.md) subsequently exercised warm
starts, both seam signs, wider sectors and five altered clearances. It
confirmed live activation and reset near the threshold. The 30° linear
mesh benefited, while the node-matched fine mesh stayed automatic.
On nonlinear sectors the guard intervened frequently with little change
in iterations on many meshes. The [five-repeat study](gamg-repeats.md)
assesses these slower cases.

Prefer the guard for further testing of this dense case. The coarse
and dense results split cleanly on the trigger, so this fixture alone
does not exercise a transition partway through a live attempt. The
small analytical tests cover activation, retained explicit mode after
a drop in the bound, new-attempt reset, diagonal scaling and invalid
inputs. Future work should extend the study to other
machine families, material contrasts and PETSc versions. Check for
bounds far above the actual spectral maximum and underestimated
automatic intervals that escape the trigger. Keep explicit user-specified smoother
settings independent of any future opt-in guard.

## Reproduce

Use the [precision build](performance-guide.md#reproduce-the-precision-baseline)
and [diagnostic prerequisites](gamg-iterations.md#reproduce) at
`67dfb18` with GCC 14.2 Release, complex PETSc 3.22.5 and pinned Tangle
`9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc`. All controls used this checkout, before the separate in-memory
lamination change in #170 reached master. All four input materials
have unit lamination fill. The generated input SHA-256 is
`e4370c53e86cdd147040233fc5ec9d4c59884b970cde91872b772b1979e8067b`.
Use separate directories for original and guarded motion series. To
reuse existing frozen data, skip capture and point the first two
guarded commands at the original archive directory.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake --build build-precision --target native_machine_g5_5_test native_gamg_study
cfemm/bin/native_gamg_study --test-guard
python3 -B docs/benchmarks/test_native_qualification.py
study=docs/benchmarks/gamg_study.py
python3 -B "$study" capture archive
python3 -B "$study" replay archive --guard
python3 -B "$study" analyse archive --guard
taskset -c 2 python3 -B "$study" motion guard-results --guard
python3 -B "$study" check guard-results --guard
```

[Replay steps](gamg-guard-replay.csv) · [Replay summary](gamg-guard-replay-summary.csv) ·
[Motion points](gamg-guard-motion.csv) · [Motion totals](gamg-guard-motion-summary.csv) ·
[Driver](gamg_study.py)

In the motion tables, `gamg` means template order, `global` means global
Cuthill–McKee. Cases `base`, `both` and `guard` select the original
settings, the two 30-step limits and the adaptive guard. Blank guard
counters denote controls or the unchanged repeat. Replay `active` and
motion `guarded` record explicit intervals. `passes` counts matrix scans.
