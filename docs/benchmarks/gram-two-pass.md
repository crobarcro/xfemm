# Two-pass sparse Gram traversal without inner profiling

**Sparse traversal helped the dense meshes. Removing diagnostics alone
had no consistent benefit.** The unprofiled variant took 7.23% less
time than the scan on the dense concentric ring and 4.61% less on
the dense eccentric ring. It beat the instrumented version in just
11 of 24 paired full sweeps and 48 of 104 paired local replay steps.
Keep the existing default and the new path opt-in.

## What changed

The [fused experiment](gram-fused.md) found that keeping propagation
and product accumulation separate often worked better. Here the same
two-pass implementation is compiled twice. The compiler selects the
traversal and storage method for both. Only the profiling flag differs.
Every method still times the whole Gram operation once per local block.
The scan remains the default for users who enable sparse Gram elimination.

| Code | CSV mode | Implementation |
|---|---|---|
| C | `control` | Original fused full scan. Propagate and update immediately, inspecting every pivot row for each coupling column. |
| S | `reach` | Profiled two-pass traversal. Form the sorted union of parent chains reached by the coupling column. Propagate through these rows, then revisit them to update the packed Schur block. Record per-column phase times and counts of visits, nonzero forward entries and products. |
| U | `two-pass` | Same sorted reach, propagation, exact-zero handling and product order as S. Compile out all inner clock reads, elapsed-time arithmetic and work counters. |

In U the five diagnostic columns `forward_s`, `product_s`, `visits`,
`forward_entries` and `gram_products` are **unmeasured** and recorded
as zero. The runner rejects nonzero values there. It still requires a
positive outer Gram time on every point with elimination. The normal
profile checks still require positive forward work for C and S. Release
disassembly confirmed that the U specialisations in both machine
runners and the local replay tool contain no steady-clock calls.
All three S specialisations contain them.

## Matched live solves

Use [the same full rings and solver settings](gram-fused.md#like-for-like-comparison)
as the previous study. The controls were rerun alongside the candidate.
Both sparse methods use the same compile-time choices for reach and
row storage, so compare S and U within this build. Absolute times from
the preceding study are historical.

* The concentric series has 101,736 nodes and 200,484 triangles coarse or
  240,948 and 478,548 dense. Six nonlinear points cover angle, loading,
  saturation, asymmetric drive and zero current. The first solve is cold
  and the other five are warm. The 1117 Steel stress test can extrapolate.
* The nine-position series uses 102,462 or 243,108 nodes, a fixed 50 µm
  eccentricity and 50 µm ovality. The validated 29-point steel curve
  covers the trial and converged fields. Physical movement invalidates
  warm starts. The rejection check and unchanged warm repeat are excluded
  from the timed total.
* Each full ring uses 42 local METIS-ordered simplicial LDL factors, an
  AMD-ordered interface, packed assembly, template ordering, H1 and H2,
  exact Newton updates, native scalar outputs and precision 10⁻¹².
  Only one simulation ran at a time on a single logical CPU.

Each row below covers six fresh processes per method. The execution
orders were CSU, USC, SCU, UCS, CUS and SUC. Each method ran twice
in each position. Only the order of methods changed. Sweep totals
include setup, edits, solves and scalar queries, excluding diagnostic
exports. All times are seconds. [Process data](gram-two-pass-summary.csv)
and [point data](gram-two-pass.csv) include all observations.

**Mean change** is the percentage difference between arithmetic means.
**Median** is the median of six paired percentage changes, one per order.
**Wins** count pairs where U finished sooner. Negative means less time.

| Ring | Mean C | Mean S | Mean U | Mean change vs C | Median vs C | Wins vs C | Mean change vs S | Median vs S | Wins vs S |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Six points, coarse | 27.76 | 26.85 | 28.41 | +2.33% | +2.58% | 2/6 | +5.82% | +5.89% | 2/6 |
| Six points, dense | 57.82 | 53.99 | 53.64 | -7.23% | -5.79% | 6/6 | -0.65% | +0.84% | 2/6 |
| Motion, coarse | 49.33 | 49.93 | 47.58 | -3.55% | -5.60% | 4/6 | -4.70% | -1.59% | 5/6 |
| Motion, dense | 99.80 | 97.79 | 95.21 | -4.61% | -4.90% | 5/6 | -2.64% | +0.66% | 2/6 |

Gram is part of solve. Phase times are means. Peak RSS in MiB is the
maximum across six isolated processes, including exports.

| Ring | Gram C | Gram S | Gram U | Solve C | Solve S | Solve U | Peak C | Peak S | Peak U |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Six points, coarse | 4.598 | 4.110 | 4.238 | 27.28 | 26.36 | 27.93 | 190.4 | 192.5 | 192.5 |
| Six points, dense | 10.410 | 8.400 | 8.265 | 56.85 | 53.04 | 52.70 | 359.7 | 360.8 | 360.8 |
| Motion, coarse | 7.519 | 7.020 | 6.514 | 42.74 | 43.46 | 41.42 | 202.9 | 204.9 | 204.8 |
| Motion, dense | 15.033 | 12.379 | 11.882 | 82.28 | 79.80 | 77.29 | 355.6 | 354.1 | 357.3 |

U beat C on 17 of 24 full sweeps, including 11 of 12 dense sweeps.
The outer Gram phase was faster in 23 of 24 comparisons. For the
coarse concentric case U averaged 0.36 s less in Gram and 0.65 s
more overall. Timing differences elsewhere in the solve can outweigh
a small improvement to one phase.

The dense moving result illustrates why the choice of comparison matters.
U saved 3.15 s in Gram and 4.60 s overall compared with C. Against S
it saved only 0.50 s in Gram on average. The mean favoured U, while four of the
six individual paired totals favoured S. Neither a difference
in unrelated phases nor peak RSS changes of a few MiB can be attributed
to removing the clocks from these samples.

## Paired local replay

Fresh C captures of the six-point series supplied the exact same
Newton matrices, couplings, loads and recovered fields to all three
methods. Run the methods back to back on each block. Rotate the order
across tiles and steps so all six orders occur equally often for
rotor and stator separately. Each call refactors the current matrix.
Only the outer Gram timer contributes to the table, excluding
factorisation, archive I/O, verification and recovery. The
[coarse](gram-two-pass-paired-coarse.csv) and
[dense](gram-two-pass-paired-dense.csv) records contain each Newton
update by region. The forward count comes from C.

| Mesh | Region | Tile blocks | Gram C | Gram S | Gram U | U vs C | U vs S |
|---|---|---:|---:|---:|---:|---:|---:|
| coarse | rotor | 318 | 0.803 | 0.753 | 0.743 | -7.4% | -1.3% |
| coarse | stator | 1908 | 5.077 | 4.347 | 4.147 | -18.3% | -4.6% |
| coarse | both | 2226 | 5.880 | 5.100 | 4.890 | -16.8% | -4.1% |
| dense | rotor | 306 | 2.248 | 2.213 | 2.233 | -0.7% | +0.9% |
| dense | stator | 1836 | 8.631 | 6.832 | 6.975 | -19.2% | +2.1% |
| dense | both | 2142 | 10.879 | 9.044 | 9.208 | -15.4% | +1.8% |

Summed over both regions, U beat C at 48 of 53 coarse and 50 of
51 dense Newton updates. The stator accounts for nearly all the dense
saving. Against S the picture was mixed. U took 4.1% less Gram time
coarse but 1.8% more dense, winning 32 of 53 and 16 of 51 updates.
The median paired changes were −1.49% coarse and +3.18% dense.
Removing instrumentation can also change generated code. These
measurements do not isolate the cost of a clock call.

**Decision.** Use U to study two-pass traversal without internal
instrumentation and S when a phase breakdown is needed. The strongest
evidence supports the sparse traversal itself, especially on the dense
stator. A further test could vary coupling density on other geometries
to identify when sorting reachable pivots becomes more expensive than
scanning. The current data cover one machine family and do not justify
a general automatic selection rule.

## Verification

All 72 runs, covering 540 timed points and 36 unchanged repeats,
matched their live control fields and coordinates bit for bit. The
input and export hashes also match the [previous comparison](gram-fused-summary.csv).
Logged forces, torque, phase currents, voltages, linkages, residuals,
assembly counts, correction counts and seed policy agreed. No mesh
expansion or iterative interface solve occurred. The stored mesh byte
count stayed fixed within each workload and resolution.

All 4,368 replayed tile blocks reproduced each captured Schur entry
and reduced load exactly. Recovery and residual checks passed with
existing tolerances. These are equivalence checks against the same
direct solver on identical triangles. Independent redraws and untiled
comparisons were outside this follow-up.

## Reproduction

Source `126f6652a6f644a6c3794f0e68459629167173d8` on `9034ffd`.
Use the [same pinned Tangle and CHOLMOD Release build](gram-study.md#reproduction)
including both machine runners and `native_local_replay`. The host
reported a Xeon Platinum 8573C. The comparison used CPU 2, one BLAS
thread, and memory-backed temporary storage for all three methods.
Use a fresh directory with several GiB available. Keep the path
unchanged when rereading the series controls. The paired action needs
the series results. The report action rebuilds the live tables.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B docs/benchmarks/test_native_qualification.py
for action in series motion report paired; do
  taskset -c 2 python3 -B docs/benchmarks/gram_study.py --two-pass "$action" two-pass-results --output two-pass-results
done
```

The matched runner selects U with `--newton-amd --local-gram --gram-study two-pass`.
The fixed-motion AMD runner takes `--gram-study=two-pass`. The replay
method is `paired-two-pass`. The earlier `--fused` comparison remains
available in a separate results directory.
