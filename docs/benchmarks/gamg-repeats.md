# PETSc GAMG guard default and repeat measurements

**The guard is now on for compatible CG/GAMG solves on PETSc 3.22+.**
Solver selection is unchanged. To restore PETSc's automatic estimates,
append `-xfemm_gamg_guard false` to `PETSC_OPTIONS` before PETSc initializes.
See [compatibility and controls](../native-multigrid.md#spectral-guard).

## Why enable it?

The [dense moving ring](gamg-guard.md) previously ran 2.84× faster in
template order and 2.50× faster in global order. That was a separate
cold-start study. We did not repeat those timings here. The matched
[sector study](gamg-sectors.md) showed smaller gains and 11 apparent
slowdowns in 48 single comparisons. Those 11 together took **1,262.88 s
without the guard and 1,251.94 s with it** in five fresh rounds, 0.9%
less overall. The two previously slowest comparisons went from 5.3%
slower to paired medians of 3.5% and 2.1% faster.

The remaining downside is measurable in some runs. Two cases were slower
in all five diagnostic pairs. A separate production check below found
smaller or similar median penalties. Neither case changed the smoothing
interval or the iteration count. On the cases that did activate, the
largest paired median slowdown was 3.04% and the largest iteration
increase was 16 out of 1,894 (0.84%). All field and output checks passed.
Given the large benefit on the moving ring, the modest median costs here
and the available opt-out, we accepted this trade-off. There is no
guarantee of a speedup on any given mesh.

## Five fresh pairs per case

The cases come from the [previous series](gamg-sectors-summary.csv).
We selected every end-to-end slowdown plus the largest percentage
increase in each of iterations, assemblies and peak RSS. The latter
three are marked *. Each pair uses separate processes with identical
inputs. We alternated execution order between rounds and neighbouring
cases. The original measurements are excluded from the medians.

Each row gives the change in end-to-end time, computed within each
six-point pair as 100 × (guard / automatic − 1). Positive means slower.
The two seconds columns are separate medians. Their ratio can differ
from the median of paired ratios. Angles in the sector column are
machine spans. The original mesh uses a 30° meshing angle. All cuts
are periodic except the two marked anti. T and G denote template and
global ordering.

| Mesh and sector | Steel | Gap mm | Order | Auto s | Guard s | Median Δ | Range | Slower |
|---|---|---:|---|---:|---:|---:|---:|---:|
| Dense 60° | linear | 2 | T | 16.46 | 16.37 | -1.10% | -3.5 to +2.5% | 2/5 |
| Dense 60° anti \* | nonlinear | 2 | T | 44.22 | 45.22 | +3.04% | -5.2 to +14.3% | 4/5 |
| Dense 60° anti | nonlinear | 2 | G | 43.35 | 42.76 | -3.49% | -7.3 to -0.9% | 0/5 |
| Coarse 120° | linear | 2 | G | 14.73 | 14.61 | -0.15% | -2.2 to +1.0% | 2/5 |
| Coarse 120° | nonlinear | 2 | T | 46.14 | 46.83 | +1.44% | -4.0 to +4.1% | 3/5 |
| Coarse 180° | linear | 2 | G | 23.35 | 24.13 | +3.35% | +0.8 to +5.2% | 5/5 |
| Original 60° \* | linear | 2 | G | 17.53 | 15.68 | -9.77% | -11.8 to +8.3% | 1/5 |
| Original 60° | nonlinear | 2 | T | 43.05 | 41.58 | -2.80% | -8.9 to +2.4% | 1/5 |
| Coarse 60° \* | nonlinear | 1.35 | T | 31.51 | 27.89 | -12.12% | -16.6 to -7.9% | 0/5 |
| Coarse 60° | linear | 1.475 | G | 6.76 | 6.78 | -1.21% | -3.8 to +0.4% | 1/5 |
| Coarse 60° | nonlinear | 1.475 | T | 19.54 | 19.08 | -2.09% | -8.5 to +7.0% | 1/5 |
| Coarse 60° | nonlinear | 1.475 | G | 20.28 | 20.25 | ≈0% | -1.6 to +7.6% | 2/5 |
| Coarse 60° | linear | 1.485 | T | 7.20 | 7.13 | +0.34% | -5.8 to +3.6% | 3/5 |
| Coarse 60° | linear | 1.485 | G | 6.69 | 7.01 | +4.08% | +1.2 to +5.6% | 5/5 |

Across these deliberately selected 70 pairs, the guard took longer in
30 pairs. Total time changed from 1,728.88 to 1,702.11 s. Matrix scans
accounted for 10.53 s inside the guarded runs. The worst single slowdown
was 14.3%. Five rounds on a shared machine do not establish a tail bound
or resolve small differences.

Krylov iteration counts were reproducible in each configuration. The
1.35 mm nonlinear case used three extra assemblies per series, while
iterations fell from 4,037 to 3,412. The original memory outlier (linear
30° mesh) had median process peaks of 118.9 MiB automatic and 118.6 MiB
guarded. The largest increase in median peak RSS was about 1.4 MiB.

## Production cross-check

The ordinary `instanced_solver_benchmark` uses the real backend and no
diagnostic wrapper. We compared its default against an explicit opt-out
on all 14 configurations and repeated the two consistent inactive
slowdowns for five production pairs each. Both sides reproduced the
diagnostic iteration and assembly counts in all 22 pairs. We use the
single pairs to check integration, not to rank timings.

| Inactive linear case, global order | Median paired change | Range | Slower | Median scan time in diagnostic series |
|---|---:|---:|---:|---:|
| Coarse 180°, 2 mm | +3.58% | −5.59% to +10.76% | 4/5 | 10 ms |
| Coarse 60°, 1.485 mm | +1.16% | −1.46% to +10.21% | 3/5 | 16 ms |

For the 180° sector the median production time difference was +0.93 s,
including a median +0.35 s in assembly alone. For the smaller sector the
median total difference was +0.087 s and the linear solve difference
was +0.001 s. Phase medians need not sum. The scan costs are much
smaller than the whole-run differences. The timing data cannot isolate
all effects of the guard from system variability.

Across all 92 pairs the largest same-mesh discrepancies were 1.54e−12
in nodal potential, 1.20e−10 N·m in torque and 2.50e−13 Wb-turn in
phase linkage. Net force components, phase currents and voltages agreed
exactly. The sector symmetry limits the force check. The independent
full-ring checks belong to the earlier study.

## Reproduce

Follow the [sector setup](gamg-sectors.md#reproduce). The diagnostic
runs used `47925b1` with the repeat driver from `1c9a6f4`. The production
runs used `fa0f174`. The subsequent change to reset an explicitly
re-created backend is outside these single-attempt lifetimes. All
timings used Linux, GCC 14.2 Release, PETSc 3.22.5 complex, pinned
Tangle `9e22684246e7e5b7998bf5b11b4bd6d56bfda5bc` and CPU 2 of a shared
Xeon Platinum 8573C with one MPI rank and one BLAS/OpenMP thread.
Other PETSc releases and other machine families remain unmeasured.

The [repeat driver](gamg_repeats.py) uses the original fixture hashes,
triangle and node counts, regional checks, coordinate alignment, H1/H2,
interpolation reuse, six drives, warm starts, tolerances and expanded
FPProc outputs. Times include setup once plus the six edits, solves and
output evaluations. GNU time supplies per-process RSS. The diagnostic
executables explicitly disable the production guard so that their
wrappers retain control. In the production CSV, `base` opts out and
`guard` uses the new default.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake --build build-precision --target instanced_gamg_study instanced_solver_benchmark petsc_gamg_guard_test
ctest --test-dir build-precision -R '^petsc_gamg_guard$' --output-on-failure
python3 -B docs/benchmarks/test_native_qualification.py
study=docs/benchmarks/gamg_repeats.py
taskset -c 2 python3 -B "$study" repeat-results
taskset -c 2 python3 -B "$study" repeat-results --production
python3 -B "$study" repeat-results --summary-only
```

Start with a new results directory. Each pair's raw fields are checked
before its temporary directory is released. The summary command works
from the saved pair table alone.

[Diagnostic pairs](gamg-repeats.csv) · [Diagnostic medians](gamg-repeats-summary.csv) ·
[Production pairs](gamg-production.csv)
