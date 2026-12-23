# O2 | Two workers on the moving ring

**Follow-up.** The [air-gap preallocation study](petsc-assembly.md)
repeated the dense comparison against faster ordinary PETSc controls.
O2 beat serial exact twice but beat the best ordinary total only once.
The [subsequent boundary study](packed-boundary.md) accelerated both
exact paths. O2 then passed the joint target in both dense runs.
The [matched coarse repeat](coarse-packed-boundary.md) missed it twice
and also measured throughput for concurrent simulations.

**Keep serial exact Newton as the supported option.** On the dense ring, paired elimination
saved 8.69% in one order and cost 1.67% in reverse. Both missed the
[predeclared 10% target](fixed-motion.md#decision-and-stop-conditions). The
prototype remains an opt-in backend experiment. No new solver selector,
binding or default follows from these results.

[Per-position results](paired-motion.csv) · [Process totals](paired-motion-summary.csv) ·
[Workload, materials and hardware](fixed-motion.md)

## Dense ring

Each entry covers the same nine stator-fixed positions, from 0° through
30° in 3.75° steps. All use 240,906 nodes, H1/H2, a 50 µm stationary
offset and 50 µm ovality. There are 6,120 retained rows in the exact
paths. The ordinary controls solve the full system. Each process loads,
meshes and prepares its own machine. Total includes every edit, field
solve and FPProc evaluation. Rejection, a final unchanged repeat and
binary export are outside the timed sum. RSS is the process high-water
mark including those diagnostics.

| Method in first-run order | Solve s 1 / 2 | Total s 1 / 2 | Peak MiB 1 / 2 |
|---|---:|---:|---:|
| Paired exact | 254.64 / 349.99 | 286.09 / 389.66 | 607.43 / 607.47 |
| Serial exact | 286.29 / 350.48 | 313.31 / 383.28 | 611.70 / 611.73 |
| Template GAMG | 465.54 / 512.09 | 497.68 / 549.39 | 707.18 / 707.49 |
| Global GAMG | 422.38 / 611.96 | 456.27 / 653.76 | 753.37 / 753.21 |
| Packed PCG | 721.21 / 945.87 | 752.95 / 988.79 | 443.98 / 444.25 |

Run 2 reversed the order. Paired beat the fastest ordinary method in
both. Peak RSS was 4.27 / 4.26 MiB below serial, well under 5 GiB.
This small observed difference does not guarantee a memory saving. Two
private contributions can be live simultaneously. Unchanged ordinary
workloads varied by up to 43% in total time across runs on this shared
VM. The results do not establish a repeatable improvement over serial.

## Where time went

The caller and one asynchronous helper build private local factors,
loads and Schur corrections for consecutive owners. The caller merges
in owner order, updates symbolic handles after successful work and
handles an odd final owner alone. Workers make no PETSc calls. Neither
the global trace solve nor field recovery is parallelised.

| Nine-pose component, s | Run 1 | Run 2 |
|---|---:|---:|
| Serial local wall including insertion | 109.66 | 134.13 |
| Paired local wall including insertion | 69.76 | 106.49 |
| Paired caller / helper work | 63.67 / 64.68 | 90.84 / 95.96 |
| Sum of absolute time gaps within pairs | 7.38 | 20.53 |
| Serial / paired assembly | 84.61 / 88.06 | 102.17 / 116.50 |
| Serial / paired trace solve | 76.43 / 79.72 | 94.39 / 103.79 |

Seventy Newton steps produced 1,470 pairs per order. The local clock
saved 39.90 / 27.64 s. In reverse, assembly and trace alone consumed
23.72 s more, leaving little for other differences. Both worker clocks
include private contributions. The factor timer sums work across both
threads, so adding it to the local wall clock would double-count.
The current per-pair launch and rendezvous also cost time. This experiment
cannot apportion host variability, launch costs and memory contention.
Stop here. Revisit only with a measured local bottleneck and tighter
machine control. [#155](https://github.com/crobarcro/xfemm/issues/155)
tracks the separate PETSc assembly question.

## Verification and reproduction

All 90 positions and ten unchanged repeats passed. Paired geometry and
fields matched serial bit for bit within each order and across orders.
Iteration counts, Newton residuals, forces, torque, linkages and steel
maxima agreed exactly with serial. Across all comparisons with ordinary
controls the largest nodal potential difference was 8.49e−14 or less,
flux linkage 1.32e−14 Wb turns, force component 3.03e−11 N and torque
7.74e−13 N m. The largest nonlinear residual was below 8.29e−14,
checked correction residuals below 3.37e−11, and trial flux density
below 2.334 T within the handbook curve. Rejected updates preserved
the last geometry and field. All runs used one ordering without a cold
retry. The warm seed was used only on the unchanged repeat.

Build source `1128a6b19e412bca50eb590569fe7fd8c842e14e` using the
[serial recipe](fixed-motion.md) with pinned Tangle, PETSc 3.22.5 and
Release flags. Use one process at a time and a new output directory.
The manual extended workflow also offers `o2-motion-cost`.

```bash
bash docs/benchmarks/motion_cost.sh /tmp/paired o2
python3 -B docs/benchmarks/fixed_motion.py o2 /tmp/paired --output /tmp/paired
```

## Coarse ring

[All coarse points](coarse-paired-motion.csv) · [Totals](coarse-paired-motion-summary.csv)

Repeat on the 101,784-node, 200,616-triangle control from the
[matched guide](performance-guide.md). Only the mesh settings change.
The same checks passed on all 100 solves including repeats. There are
5,340 trace rows and 1,491 pairs per run.

| Method | Solve s 1 / 2 | Total s 1 / 2 | Peak MiB 1 / 2 |
|---|---:|---:|---:|
| Paired exact | 146.87 / 150.16 | 161.02 / 165.78 | 271.37 / 270.59 |
| Serial exact | 155.65 / 172.34 | 169.20 / 186.10 | 267.67 / 267.63 |
| Template GAMG | 216.43 / 176.94 | 232.86 / 191.41 | 304.43 / 318.12 |
| Global GAMG | 173.67 / 196.24 | 186.45 / 210.09 | 320.52 / 320.52 |
| Packed PCG | 256.59 / 276.68 | 270.14 / 291.64 | 203.96 / 203.96 |

The paired local wall clock was 19.27 / 20.75 s against 27.99 /
31.91 s serial. The sum of within-pair imbalances was 4.36 / 5.01 s.
Peak memory increased by 3.70 / 2.96 MiB. End-to-end savings were
4.84% / 10.92%. The second run saved more time overall than the entire
local improvement. Other timing variation therefore contributed to
passing the threshold once. The requirement to pass twice still fails.

To reproduce, use source `482a72930994c1185ccd7f2b5f0d54ff4ae98c13`
and the same build and environment as above.

```bash
bash docs/benchmarks/motion_cost.sh /tmp/coarse-o2 coarse-o2
python3 -B docs/benchmarks/fixed_motion.py o2 /tmp/coarse-o2 --coarse --output /tmp/coarse-o2
```
