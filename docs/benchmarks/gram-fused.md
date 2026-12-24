# Fusing sparse traversal with the Newton Gram update

**Keep the full scan as the default Gram implementation.** Fusing sparse
traversal saved time inside the Gram phase against the full scan, but
the full sweep was faster in only 8 of 24 pairs. The previous two-pass
sparse traversal had a lower mean Gram time and a lower mean total time
than the fused traversal in all four workloads. The largest repeatable
end-to-end improvement came from that two-pass variant on the dense
eccentric machine, where it beat the scan in all six orders.

## Like-for-like comparison

The [first experiment](gram-study.md) suggested walking only pivot rows
reachable from the current coupling column. Its diagnostic implementation
first propagated the column and then read the visited rows again to
accumulate products. Here we compare three variants of the same serial
exact Newton solver, all with the same METIS local ordering, AMD interface,
packed assembly, template ordering, H1 and H2 and native scalar outputs.

| Code | Mode in CSV | Work per coupling column |
|---|---|---|
| C | `control` | The original fused loop scans all pivot rows in order. For a nonzero pivot it propagates the value and immediately updates the packed Schur block. |
| S | `reach` | Walk parent chains in the current filled LDL factor, sort the reachable rows, then propagate and accumulate in separate passes with diagnostic counters and subclocks. |
| F | `fused-reach` | Find the same sorted rows as S and consume them in the original fused loop. There is no second traversal, per-column clock or scalar product counter. The visited-row count is updated once per column. |

In the matched benchmark use `--newton-amd --local-gram` for C, then
append `--gram-study reach` for S or `--gram-study fused-reach` for F.
The moving harness uses `--gram-study=reach` or
`--gram-study=fused-reach` in place of `--gram-native-outputs`.

C and F compile separate specialisations of one loop. S and F share the
same reach calculation. We rebuild the parent links from the current
numeric factor, follow paths from the current coupling entries and
preserve the original pivot order. An exact cancellation still skips
that pivot. No numerical dropping, persistent row plan, additional
worker or new solver default is involved. Unmeasured diagnostic fields
are zero in the CSV.

The [same full rings, materials, loads, accuracy and output checks](gram-study.md#workloads-and-checks)
apply here. The concentric six-point series has 101,736 nodes and
200,484 triangles coarse or 240,948 and 478,548 dense. It includes
one cold start and five warm starts. The eccentric ring uses 102,462
or 243,108 nodes, a fixed 50 µm offset, 50 µm ovality and the validated
29-point steel curve. Geometry changes invalidate the warm field at
each of nine positions. A rejected move and unchanged repeat are
checked outside the timed points.

Run each method in a fresh process, serially on one logical CPU.
Within each mesh and workload, run CSF, FSC, SCF, FCS, CFS and SFC.
Each method occupies each position twice. Within a process the physical
trajectory stays fixed. [Process records](gram-fused-summary.csv) and
[point records](gram-fused.csv) include every run, including slower
observations. Use the contemporary C and S controls. The old untiled
timings cover different triangles and do not enter these comparisons.

## End-to-end results

Totals in seconds include setup once, point edits, solves and output
queries. Diagnostic exports are excluded. For each comparison **mean**
is the change in arithmetic mean time, **median** is the median of the
six paired percentage changes within method orders, and **wins** counts
orders in which F took less time. Negative percentages mean less time.

| Ring | C | S | F | Mean vs C | Median vs C | Wins vs C | Mean vs S | Median vs S | Wins vs S |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Six points, coarse | 27.36 | 26.72 | 26.89 | -1.75% | +0.87% | 3/6 | +0.60% | -1.65% | 4/6 |
| Six points, dense | 64.06 | 65.95 | 68.52 | +6.98% | +8.51% | 1/6 | +3.90% | +0.40% | 3/6 |
| Motion, coarse | 46.34 | 47.09 | 49.65 | +7.14% | +4.99% | 2/6 | +5.44% | +6.14% | 1/6 |
| Motion, dense | 104.57 | 98.82 | 106.75 | +2.09% | +3.18% | 2/6 | +8.03% | +7.67% | 0/6 |

Gram and solve are mean wall seconds. Gram is part of solve. Peak is
maximum isolated process RSS in MiB including exports.

| Ring | Gram C | Gram S | Gram F | Solve C | Solve S | Solve F | Peak C | Peak S | Peak F |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Six points, coarse | 4.658 | 4.082 | 4.192 | 26.87 | 26.27 | 26.41 | 190.5 | 192.6 | 192.6 |
| Six points, dense | 11.425 | 10.385 | 10.964 | 62.94 | 64.79 | 67.30 | 359.7 | 360.9 | 360.7 |
| Motion, coarse | 7.240 | 6.650 | 7.184 | 40.28 | 40.80 | 43.15 | 204.7 | 204.9 | 206.5 |
| Motion, dense | 15.863 | 12.713 | 14.120 | 85.74 | 80.67 | 87.02 | 352.7 | 354.0 | 351.4 |

For example, on the dense concentric ring F saved 0.46 s of Gram time
against C but spent an additional 1.37 s in assembly, 0.85 s in numeric
factorisation and 0.58 s on the interface. Those operations were
unchanged. Variability in those clocks limits what we can attribute to
the new loop. On the coarse moving ring even S, which beat C in five
orders, lost on the mean because one pair took 27.5% longer. All runs
are retained. These results supersede the two-order pilot for deciding
whether to adopt either sparse variant.

On the dense moving ring S averaged 98.82 s against C's 104.57 s
(5.50% less time) and F's 106.75 s. Its median paired change against C
was −3.03%. This result is specific to this workload. The full set
offers little support for a general speedup. Peak RSS differences were
at most a few MiB. Stored mesh payloads were identical within each group.

## Controlling for run-to-run variability

The dense concentric result prompted a second measurement. Capture all
local matrices, couplings, loads and recovered fields from fresh C solves
of the two six-point series. Verify the capture against the corresponding
live control. Replay all three methods on **each identical tile** before
moving on. Rotate the six method orders across tiles and Newton steps,
balancing each order within the six rotor and 36 stator tiles separately.
Each call refactors the same inputs. Only the Gram clock enters this table,
excluding factorisation, capture, validation, recovery and file I/O.

Summed Gram seconds across 53 coarse and 51 dense Newton updates.
The [coarse](gram-fused-paired-coarse.csv) and
[dense](gram-fused-paired-dense.csv) records split every step by region.
The last two columns measure the percentage change for F.

| Mesh | Region | Tile blocks | C | S | F | vs C | vs S |
|---|---|---:|---:|---:|---:|---:|---:|
| coarse | rotor | 318 | 0.597 | 0.573 | 0.620 | +3.9% | +8.2% |
| coarse | stator | 1908 | 4.058 | 3.429 | 3.657 | -9.9% | +6.7% |
| coarse | both | 2226 | 4.655 | 4.002 | 4.277 | -8.1% | +6.9% |
| dense | rotor | 306 | 2.441 | 2.377 | 2.570 | +5.3% | +8.1% |
| dense | stator | 1836 | 9.192 | 7.110 | 7.677 | -16.5% | +8.0% |
| dense | both | 2142 | 11.633 | 9.487 | 10.247 | -11.9% | +8.0% |

All three methods reproduced every captured Schur entry and reduced
load exactly for all 4,368 blocks. The existing checks on recovered fields
and local residuals also passed. Summing both regions by Newton update,
S beat F on 47 of 53 coarse and 42 of 51 dense updates. S beat C on 50
and 51 respectively. F saved time against C on stator tiles in aggregate,
while rotor Gram time increased at both sizes.

**Recommendation.** Retain F as a benchmark option. The [two-pass follow-up](gram-two-pass.md)
measured S with only the outer Gram timer and all internal diagnostics
compiled out. Most of the observed gain
came from stator blocks. First test S across all tiles before introducing
any partition-specific policy. A second pass over a short pivot list
may let propagation and product updates access memory more efficiently,
but these clocks do not identify the hardware cause. Profile cache misses
and instructions before drawing that conclusion. These are local times
on repeated inputs and cannot be substituted for live sweep totals.

## Verification and reproduction

The 72 processes cover 540 timed points and 36 unchanged repeats.
Input and binary export hashes matched the [prior controls](gram-study-summary.csv)
for all runs. Each method reproduced the coordinates and fields bit for
bit. Phase currents, linkages and voltages, torque, forces, residuals,
seeds, assembly and correction counts agreed at logged precision.
Both sparse methods visited the same rows at every point and all three
made the same number of nonzero forward updates. No solver or mesher
fallback or tolerance change was used. These tests assess equivalence
to the direct solver on identical meshes. They do not repeat independent
redraw validation.

Full solves use `f24e10f4669ee16a0a0601355ab0c97bfd9f3dc8`.
`50a4407` adds local capture and paired replay in the benchmark tools.
Use the [same Release build and pinned dependencies](gram-study.md#reproduction)
including native local replay. The host reported a Xeon Platinum 8573C.
From the repository root, choose an available CPU (2 here), use a fresh
directory and keep paths unchanged. Allow several GiB for exports and
one temporary full trajectory of local matrices. The paired action
requires the series controls. The report action rereads existing runs.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B docs/benchmarks/test_native_qualification.py
for action in series motion report paired; do
  taskset -c 2 python3 -B docs/benchmarks/gram_study.py --fused "$action" fused-results --output fused-results
done
```
