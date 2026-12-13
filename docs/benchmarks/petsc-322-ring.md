# Full-ring PETSc 3.22.5 convergence check

This repeats all eight operating points from the [serial machine comparison](serial-machine.md)
with the tighter tolerance used by the nightly balanced-circuit check. Each
run uses template ordering and CG with reusable GAMG interpolation. The
complete [per-step counts](petsc-322-ring.csv) include every Newton solve.

All 73 linear solves converged by relative tolerance. The longest took
109 of the permitted 4,000 iterations. The eight cold solves took 325.59 s
in total. At 5° and 5 A the third linear solve took 84 iterations.

| Mechanical angle (°) | Peak (A) | Solve (s) | Peak RSS (MiB) | Assemblies | Total iterations | Largest step |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 39.93 | 319.8 | 9 | 674 | 106 |
| 0 | 1.25 | 41.78 | 319.8 | 9 | 703 | 107 |
| 5 | 0 | 39.88 | 319.8 | 9 | 665 | 101 |
| 5 | 1.25 | 41.33 | 319.7 | 9 | 664 | 101 |
| 5 | 5 | 37.76 | 319.8 | 9 | 695 | 99 |
| 12.5 | 0 | 41.51 | 319.7 | 9 | 722 | 109 |
| 12.5 | 1.25 | 40.32 | 318.9 | 9 | 728 | 109 |
| 12.5 | 5 | 43.08 | 318.9 | 10 | 791 | 109 |

## Reproduction

Use xfemm 0c6eed6 with a Tangle Release build and complex PETSc 3.22.5.
Follow the [original timing recipe](serial-machine.md#repeating-the-timings)
with these two changes.

1. Set `PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_converged_reason"`.
2. Inside the CSV loop, skip rows where `row['series'] != '1' or row['variant'] != 'G'`.

The run used one fresh process per point on vCPU 4 of an AMD EPYC 9V74
virtual machine. The controller ran on vCPU 0. Builds and other local
solver runs were scheduled separately. Each row reports the stock
benchmark's first solve time and process peak RSS. These are single runs
on a shared host. No statistical comparison to the earlier timings is intended.

The mesh has 240,906 nodes and 478,500 elements. The recipe preserves the
four coordinate adjustments used for the original measurements. The nightly
circuit workflow uses the repository fixture directly and also checks field,
circuit and force agreement. The serial timing sweep alone cannot establish
numerical equivalence. Keep the legacy solver available for independent
checks. These data cover one family of full-ring problems and do not justify
changing the backend for unrelated problems.
