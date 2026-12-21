# Legacy PCG storage and node ordering

[Individual timings, iteration counts and solution hashes](packed-pcg.csv)

Packed rows improved median PCG time on all 12 conventional workloads that took iterations. Packed won 134 of the 144 pairs on those workloads. The complete native sector solve sped up by 1.90–2.08× across three orderings. In all 218 pairs the two storage modes took identical iteration counts at each step and produced byte-identical solutions within each ordering.

**Recommendation.** Prefer packed storage for large iterative solves when memory permits. Keep a linked option. The zero-current controls cost 1.55–1.76× as much with packing, an extra 13–162 µs per solve. A size threshold alone misses the difference between zero and nonzero loads on the same mesh. Consider deferring packing until PCG has checked the initial residual. Measure this separately for warm starts before changing defaults.

## Native radial machine

The 60° sector and 360° ring used 5° mechanical displacement and (+5, −2.5, −2.5) A phase currents. Both used template geometry and native assembly. Only the node permutation changed across orderings. CM denotes global Cuthill–McKee. RCM reverses the global CM permutation.

The times below cover the complete native session solve, including ordering, assembly and packing. The sector shows medians of three runs per cell. Each ring cell has one run. Peak memory is the difference between median process high-water marks.

| Nodes | Ordering | CG iterations | Linked (s) | Packed (s) | Speedup | Added MiB |
|---:|---|---:|---:|---:|---:|---:|
| 40,329 | CM | 5,117 | 11.417 | 6.024 | 1.90× | 2.87 |
| 40,329 | RCM | 5,113 | 11.330 | 5.444 | 2.08× | 2.79 |
| 40,329 | Template | 5,016 | 10.101 | 5.178 | 1.95× | 2.78 |
| 240,906 | CM | 13,953 | 518.211 | 74.228 | 6.98× | 21.18 |
| 240,906 | Template¹ | 11,733 | 549.336 | 62.571 | 8.78× | 21.30 |

¹ The template ring measurement comes from the earlier [PR #124 experiment](https://github.com/crobarcro/xfemm/pull/124) and is excluded from the new CSV. Both experiments used the same runner and operating point. Compare storage within each row. Timing differences across experiments may include host variability.

For a separate check across orderings, invert the permutation before comparing the final potential in logical node order. The relative L2 differences from CM were 1.80e-11 for sector RCM, 6.02e-11 for sector template and 5.83e-11 for ring template. The sector comparison used an extra packed run per ordering whose hash matched the timed runs.

The [60° replay](performance-guide.md#sector-storage-at-5-a) compares
all three orderings on 19,061 and 40,329 nodes. Only the dense resolution
has an original archive here.

The [full-ring 5 A replay](performance-guide.md#did-the-earlier-speedup-reproduce)
matched the iteration histories on a different host. Its four measured
ratios ranged from 1.86× to 2.42×. The two original ring ratios above
come from a single pair per ordering.

## Conventional models

The three command-line solvers use their standard Cuthill–McKee ordering. The following medians cover the sum of all real PCG calls per process, including conversion and destruction of packed rows. Process startup, file I/O, meshing and assembly are outside these timers. Wins count pairs in which the packed time was lower.

| Fixture | Unknowns | Iterations | Linked (ms) | Packed (ms) | Speedup | Packed wins |
|---|---:|---:|---:|---:|---:|---:|
| uniform.fem | 228 | 11 | 0.0659 | 0.0588 | 1.12× | 14/16 |
| loaded_0.2.fem | 771 | 20 | 0.3572 | 0.2883 | 1.24× | 14/16 |
| loaded_0.05.fem | 1,738 | 33 | 1.2525 | 0.9773 | 1.28× | 16/16 |
| test.fee | 2,042 | 57 | 2.5737 | 2.1989 | 1.17× | 13/16 |
| loaded_0.03.fem | 3,941 | 52 | 4.6834 | 3.6149 | 1.30× | 14/16 |
| a3_2_antiperiodic.fem | 4,481 | 71 | 7.5276 | 5.7746 | 1.30× | 15/16 |
| Temp0.feh | 4,863 | 208 | 23.9187 | 18.5465 | 1.29× | 8/8 |
| Temp1.feh | 4,863 | 239 | 28.3799 | 20.5022 | 1.38× | 8/8 |
| TorqueBenchmark.fem | 4,892 | 116 | 14.2824 | 10.7047 | 1.33× | 8/8 |
| loaded_0.018.fem | 10,530 | 84 | 22.8308 | 16.7910 | 1.36× | 8/8 |
| Temp.fem | 15,306 | 369 | 193.5726 | 114.2443 | 1.69× | 8/8 |
| Temp1.fem | 15,306 | 369 | 204.0609 | 117.0184 | 1.74× | 8/8 |
| series_circuit.fem | 771 | 0 | 0.0219 | 0.0352 | 0.62× | 1/16 |
| series_0.05.fem | 1,738 | 0 | 0.0430 | 0.0666 | 0.65× | 1/16 |
| series_0.03.fem | 3,941 | 0 | 0.0941 | 0.1658 | 0.57× | 1/16 |
| series_0.018.fem | 10,530 | 0 | 0.2600 | 0.4222 | 0.62× | 2/16 |

## Method

- xfemm `f0f97d7` from #124, Triangle Release, GCC 14, legacy real PCG with SSOR, AMD EPYC 9V74 virtual machine. One solver process at a time on vCPU 2, controller on vCPU 0, one thread, no concurrent builds or other benchmarks. The physical host was shared.
- Select `XFEMM_LEGACY_PCG_STORAGE=linked` or `packed` before launching each process. Keep the input and executable identical in each pair. Alternate which mode runs first between pairs. Rotate the three sector orderings by one position each round. The single CM ring pair ran linked first.
- Use a temporary steady-clock timer around the complete body of `CBigLinProb::PCGSolve`. Log the dimension, bandwidth argument, iterations, elapsed seconds and success flag for each call. Record process peak RSS using GNU time. The CSV's process wall and CPU counters have only 0.01 s resolution and include instrumentation. Use the more precise PCG and native timers for comparisons.
- For the machine, use the G5.7 harness with `radial_machine_tiled.json --excited --single`. [Change the single point](history/storage.py) from 1.25 A to the 5 A stress point and time just `fixture.native.solve()`. Add `--full` for the ring or `--template-ordering` for template numbering. For RCM, replace each CM index i with n − 1 − i before computing the bandwidth and inverse map. Use a linear tolerance of 1e-12 and a 4,000-iteration limit. Keep the nonlinear tolerance at fixture precision.
- For the conventional cases, remesh with fmesher before each solve and run fsolver, esolver or hsolver as appropriate. Keep fixture precision. Provide the Temp0.anh result in the working directory for Temp1.feh. An initial launch without that prerequisite crashed before PCG and is excluded. Take 16 pairs when the initial linked PCG time is under 10 ms, eight under 250 ms, four under 3 s and two otherwise.
- Use the repository fixtures in `python/tests/data`, `cfemm/esolver/test`, `cfemm/hsolver/test`, `cfemm/fsolver/test`, `cfemm/fpproc/test/fixtures` and `test/TorqueBenchmark.fem`. For the series circuit, set all three label mesh diameters to the value in the CSV filename in metres. The original uses 0.2 m. The `series_` variants use zero current. Set TotalAmps_re to 1 for the loaded variants and leave it at zero for the controls.
- Compute SHA-256 over raw doubles in the final native nodal magnetic vector potential, or the concatenated PCG solution vectors for conventional runs. Compare within each model and ordering. The bandwidth column records the solver argument, which can include a conservative bound.
