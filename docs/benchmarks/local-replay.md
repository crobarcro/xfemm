# Local elimination on real Newton systems

**Computing the Schur contribution directly from sparse forward
solves saved 24–25% of complete coarse-ring time and 55–63% on the
dense ring.** The best local method used METIS to order each tile and
simplicial LDLᵀ to factor its private equations. The global interface
still used [AMD Cholesky](newton-amd.md). Both methods ran serially.

[Live runs](local-live-summary.csv) · [Live points](local-live.csv) ·
[Local replays](local-replay-summary.csv) · [Step detail](local-replay.csv) ·
[Exact reuse](local-reuse.csv) · [Reproduction](#reproduction)

## Whole-machine results

Each pair gives seconds with native elimination timed first, then
seconds in the reversed method order. Both passes advance through
the same operating points in the same order. Savings compare the
two means. Peak resident memory is the larger isolated process peak
in MiB. Neither method has a local helper thread.

| Workload | Native 32 runs | METIS Gram runs | Mean total s, native → Gram | Saving | Speed ratio | Peak MiB, native → Gram |
|---|---:|---:|---:|---:|---:|---:|
| Coarse concentric | 42.81 / 40.20 | 29.80 / 32.81 | 41.51 → 31.31 | 24.6% | 1.33× | 277.6 → 283.0 |
| Coarse eccentric | 60.38 / 78.74 | 52.26 / 53.51 | 69.56 → 52.89 | 24.0% | 1.32× | 287.8 → 292.6 |
| Dense concentric | 173.59 / 163.74 | 63.99 / 62.15 | 168.66 → 63.07 | 62.6% | 2.67× | 590.6 → 586.6 |
| Dense eccentric | 232.59 / 247.22 | 107.98 / 108.18 | 239.90 → 108.08 | 54.9% | 2.22× | 591.2 → 584.9 |

The local change paid back at the first point and stayed ahead at
every cumulative prefix in all eight pairs. The smallest full-sweep
saving was 13.4% on the forward coarse eccentric run. Two passes on
a shared host do not establish a precise effect size. The dense
concentric AMD control here took 168.66 s compared with 125.79 s in
the [earlier study](performance-guide.md#six-point-amd-follow-up).
Use the new paired controls to assess the local change.

Total includes setup, meshing, edits, validation, solve, field recovery
and post-processing. It excludes binary export and the eccentric
rejection and repeat diagnostics. Process peak RSS includes them all.
Mesh storage is identical within each comparison. The per-point file
reports mesh bytes separately.

| Mean seconds, native → Gram | Solve | Assembly | Local including insertion | Of which factor | Interface solve | Post-processing |
|---|---:|---:|---:|---:|---:|---:|
| Coarse concentric | 35.52 → 25.09 | 4.28 → 4.56 | 20.06 → 9.14 | 8.10 → 3.16 | 3.78 → 3.76 | 5.78 → 6.00 |
| Coarse eccentric | 54.23 → 38.57 | 6.98 → 6.90 | 29.99 → 13.50 | 11.56 → 4.40 | 5.67 → 6.25 | 9.51 → 9.05 |
| Dense concentric | 152.56 → 49.63 | 11.92 → 9.96 | 117.29 → 21.15 | 61.99 → 9.49 | 6.50 → 5.28 | 15.51 → 12.96 |
| Dense eccentric | 201.68 → 73.79 | 16.23 → 14.86 | 153.63 → 30.81 | 79.39 → 13.17 | 8.97 → 8.08 | 21.73 → 19.88 |

Solve includes the other solver clocks. Small changes in phases
outside the local code also reflect timing variability and the actual
number of Newton steps. The larger complete time savings on dense
meshes agree with the much greater original cost of local work there.

### Validation and the extra steps

Each live pass recomputed all fields. The native controls reproduced
the capture fields byte for byte. Each method also produced identical
field files in the two orders. Between methods the largest absolute
nodal potential difference was 3.37e−13, torque difference 1.84e−12
N·m, force component difference 8.76e−11 N and circuit linkage
difference 3.58e−14 Wb-turn. The reported voltages agreed. The worst
final nonlinear residual was 8.25e−14 against the 1e−12 limit. The
largest private equation residual was 2.51e−10 against 1e−8. There
were no retries. The moving runs also checked coordinates, clearance,
positive mesh quality and an unchanged repeat after a rejected motion.

**Dense concentric Newton counts differed.** Native steps per point
were 11, 5, 10, 8, 8, 7 and Gram took 12, 6, 11, 7, 8, 7. Both orders
reproduced the difference, 49 versus 51 including one correction
per point. The change in arithmetic can affect when the relative
update crosses the threshold for the correction. The exact cause at
each step was not traced. We retained the solver's update, residual
and correction criteria and charged both additional steps to Gram.
The reporting script initially stopped on this difference after the
field checks passed. We kept those measurements, recorded the count
differences and required each method to reproduce its own counts.
All other workloads took identical numbers of steps between methods.
The replay below fixes every input matrix and separates these effects.

## Recommendation

Keep the serial option experimental. It is particularly useful for
large nonlinear sweeps and leaves outer-loop parallelism available.
The local share with Gram is now 26–34% of the total. Post-processing
alone costs another 17–21%. On dense eccentric motion, the local,
assembly and post-processing clocks are 30.81, 14.86 and 19.88 s.
The [next experiment](native-outputs.md) measured the cost of producing
the requested physical outputs directly from the native field and
checked torque, force and circuits against expanded FPProc. Full
post-processing remains available. For further local work, split insertion and extraction
from the Gram update and measure ordering by forward fill as well as
factor fill. A different tile topology may have a different winner.

These data cover two resolutions of one ring, two material and motion
schedules, and a single worker. There is no sector, linear, hybrid,
multi-worker or independent distorted redraw timing for this option.
The [historical comparison](performance-guide.md#six-point-local-elimination)
applies to concentric motion only.

## Isolating local elimination

The [88 process records](local-replay-summary.csv) and
[per-step rotor and stator records](local-replay.csv) cover 9,996
tile visits across 238 Newton steps. Numbers below are
arithmetic means of two independent runs in opposite method orders.
Each includes the first symbolic analysis. Times are seconds, and
speed ratios divide means. Small differences can be host noise.

### Four-step screen

The screen takes the first tangent and final correction at the first
and fourth operating points. Each cell covers the same 168 tile visits
within its column. Width is the maximum number of simultaneous
right-hand sides.

| Factor and Schur method | Coarse concentric | Coarse eccentric | Dense concentric | Dense eccentric |
|---|---:|---:|---:|---:|
| Native LDL, width 32 | 2.50 | 2.49 | 14.87 | 19.66 |
| Native LDL, width 128 | 2.38 | 2.28 | 16.95 | 17.76 |
| AMD supernodal LL, width 32 | 3.47 | 3.05 | 11.29 | 10.86 |
| AMD supernodal LL, width 128 | 3.36 | 3.95 | 12.32 | 11.51 |
| METIS supernodal LL, width 32 | 4.16 | 3.65 | 12.75 | 11.26 |
| AMD simplicial LDL, width 32 | 2.15 | 1.76 | 6.70 | 5.59 |
| AMD simplicial LDL, sparse Gram | 0.87 | 1.04 | **2.29** | **2.48** |
| METIS simplicial LDL, sparse Gram | **0.86** | **0.90** | 2.81 | 2.59 |

Larger panels gave inconsistent gains. Supernodal LL helped on dense
meshes but lost to the native method on coarse ones. Holding AMD and
simplicial LDL fixed isolates the gain from avoiding the panel solves.
METIS has a larger initial ordering cost. It lost both short dense
comparisons, so the longer series matters.

### Complete trajectories

| Mesh and schedule | Native 32 | AMD Gram | METIS Gram | Native / METIS | Replay RSS MiB native / AMD / METIS |
|---|---:|---:|---:|---:|---:|
| Coarse concentric | 18.79 | 10.84 | 6.98 | 2.69× | 54 / 44 / 46 |
| Coarse eccentric | 34.55 | 15.24 | 10.25 | 3.37× | 54 / 44 / 46 |
| Dense concentric | 108.27 | 26.99 | 20.55 | 5.27× | 156 / 105 / 109 |
| Dense eccentric | 157.48 | 36.74 | 25.35 | 6.21× | 156 / 105 / 109 |

METIS Gram won all eight complete local comparisons. On dense
eccentricity, native factorization took 82.01 s and triangular panel
solves 68.48 s. The final packed update took only 0.55 s. METIS
required 1.49 s of analysis and checks, 10.27 s of factorization and
11.54 s of sparse forward solves and updates. The stator accounted
for 87% of the original local time.

The first dense concentric step illustrates how choosing solely by
factor fill can mislead. METIS used 3,801,282 factor entries versus
3,401,970 with AMD. Yet it produced 1,031,520 nonzeros in Y versus
1,953,048 with AMD, roughly halving the forward work stored. The
coarse counts were 555,318 versus 1,114,836. Both methods built only
42 symbolic patterns over each entire sweep, with fresh numerical
factors every step.

Across both screens and full replays the worst relative differences
were 2.64e−15 in the packed Schur term, 2.31e−11 in the reduced
load and 3.69e−13 in the recovered private vector. The worst
independent private residual was 9.65e−15.

### Does caching the numerical factors help?

The [exact equality audit](local-reuse.csv) compares private upper
triangles in their local numbering, including the column indices and
all numerical entries. No two Kii matrices within any single step
matched. None of the 9,828 same-owner comparisons to the immediately
preceding step matched either. The complete private right-hand sides
also changed every time. These counts include the correction and the
transition to the next operating point.

This rules out a simple last-factor cache for these exact nonlinear
tiles. It does not test permutations between instances, non-adjacent
steps, approximate reuse or smaller linear-only regions. Even identical
Kii would only permit reusing its factor. Reusing ΔS requires checking
Kib as well, and reusing Δg additionally depends on the load. Changes
to retained constraints or row maps still have to be handled when
scattering into the interface.

## Why the ordering matters

Partition a constrained Newton system into private rows i and retained
rows b. The retained system already contains the assembled boundary
principal matrix and load. For each tile we must add

    ΔS = −Kibᵀ Kii⁻¹ Kib
    Δg = −Kibᵀ Kii⁻¹ fi

and later recover xi by solving Kii xi = fi − Kib xb. These equations
also apply to the correction, with its own load and boundary increment.
They do not constrain two instances to have equal fields.

The original local method factors Kii with sparse LDLᵀ, solves for the
load and solves both triangular systems for each group of 32 boundary
columns. Multiplication by the sparse Kibᵀ is cheap. Most of the work
has already been done by the time that multiply starts.

The alternative factors P Kii Pᵀ = L D Lᵀ, computes Y = L⁻¹ P Kib
and accumulates **−Yᵀ D⁻¹ Y** directly into the packed upper triangle.
A nonzero forward entry visits the earlier nonzero entries in its pivot
row. The implementation skips exact zeros only. It avoids the backward
substitution on every boundary column. It still solves the private load
and recovery with the full factor. The temporary row lists last for
one tile. No dense inverse or recovery matrix survives. This method
spends memory on the nonzeros of Y, whose density depends on the
ordering and where the boundary touches the elimination tree. There
is no guarantee of sparse Y for other geometries.

## Inputs and controls

The 12-pole, 36-slot full ring has six rotor and 36 stator tiles. All
variants use the same triangles, constraints, template ordering, H1
and H2, packed field assembly and AMD supernodal Cholesky on the
interface. One process, one solver worker and one BLAS thread were
used throughout. Node counts include prescribed rows.

| Mesh | Nodes | Triangles | Retained | Private | Rotor i / b per tile | Stator i / b per tile |
|---|---:|---:|---:|---:|---:|---:|
| Coarse | 101,784 | 200,616 | 5,340 | 96,444 | 1,068 / 195 | 2,501 / 203 |
| Dense | 240,906 | 478,500 | 6,120 | 234,786 | 3,503 / 251 | 5,938 / 237 |

The last two columns give private and boundary rows per tile. Shared boundary rows
enter the retained system once. Replay checks that all private rows
are disjoint, together cover every non-retained row, and only refer
to actual retained rows at their boundaries.

* **Concentric** uses [the historical six-point schedule](history/README.md#six-point-amd-follow-up)
  with 1117 steel, angle changes, higher current, asymmetric drive and
  zero current. The first solution starts cold, the next five warm.
  There are 48 coarse and 49 dense tangent and correction systems.
* **Eccentric** uses the [stator-fixed recipe](newton-amd.md#reproduction)
  with the validated 29-point steel curve, 50 µm static offset and
  50 µm rotating ovality. Nine positions from 0° to 30° start cold.
  The rejected movement and final warm repeat test state retention.
  The repeat needs no factorization. There are 71 coarse and 70 dense
  systems. The two schedules have different steel and drive conditions.
  Comparing their times would not isolate the cost of eccentricity.

### Capture and replay

A synchronous observer writes the actual post-constraint Kii, Kib,
private load and solver row maps, native packed ΔS and Δg, followed by
the recovered full solution or correction. The observer never supplies
data back to Newton. All four final field exports matched the earlier
uncaptured AMD files byte for byte. Files are native-endian scratch
data for these fixtures. The archive SHA-256 values below identify
the exact inputs on the measured build.

| Mesh | Schedule | SHA-256 |
|---|---|---|
| Coarse | Concentric | `f5f1119d8bab6bffbde0aa0bb7c0e7de6dfb096065302b1a7bf4c2d3649e3e83` |
| Coarse | Eccentric | `3cf2dccbef7c467afc4af64c63befa8435a734ffaca8bac72caf20fc98f6015b` |
| Dense | Concentric | `3309beb2842e64c1217fe3d003a880d1c93c003c45a63d420b0801ac592de972` |
| Dense | Eccentric | `de95774f60f977e39cb3aed873c5e7771b227dba94633fe5c23da68b8d8b0bdc` |

Replay processes one full Newton step at a time and keeps all 42
factors for recovery. Each process starts with an empty symbolic
cache. It checks the packed upper triangle, load and private solution
against the capture, using the captured retained solution for recovery.
Each comparison uses the relative Euclidean norm with a limit of 1e−7
(absolute when the reference is zero). Independently multiplying the
original Kii by the recovered solution checks the private equation
against fi − Kib xb to 1e−8. This isolates local errors. The live
runs solve their own interface equations and advance their own fields.

The replay timer starts with the extracted block and includes sparse
conversion, ordering, factorization and production of both packed
outputs. It excludes reading, validation, global insertion, the trace
solve and recovery. Recovery has a separate solve clock. Native factor
time includes symbolic work. CHOLMOD has separate conversion, analysis
and numeric clocks. The Gram clock includes forward solves and updates.
Panel setup and miscellaneous allocations can leave some time outside
the component clocks. Replay peak RSS includes the archive step, native
reference outputs and validation buffers. Use live RSS for application
memory comparisons.

### Opt-in and limits

With the [AMD build](newton-amd.md#opt-in-from-c) and CHOLMOD Partition
support, select the experiment after installing the exact Newton plan
and before solving.

```cpp
session.setNativeSolver("newton");
backend->setNativeNewtonCholesky(true);   // AMD interface
backend->setNativeNewtonLocalGram(true);  // METIS private factors
```

The experiment requires serial exact Newton with symbolic reuse.
Unsupported builds, worker combinations, missing orderings and
non-positive or unsafe pivots fail explicitly. Replacing the plan
restores the defaults. The live cache holds immutable symbolic plans
per owner keyed by private solver row IDs and exact sparse structure.
Each step factors a private copy. Failed attempts cannot publish
partially updated patterns. Replay can reuse the same CHOLMOD workspace
in place, so its times cannot be substituted into a live solver
profile. No numerical factor is shared between Newton steps. There
are no new bindings or default solver changes. Review the [CHOLMOD
licensing caveat](newton-amd.md#opt-in-from-c) before distribution.

## Reproduction

Use the [Release build and BLAS setup](newton-amd.md#reproduction)
with both `XFEMM_ENABLE_TRACE_REPLAY` and `XFEMM_ENABLE_NEWTON_CHOLMOD`
enabled. The shared Xeon Platinum 8573C host had four CPUs of quota
and 16 GiB of RAM. GCC 14.2, Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, complex PETSc 3.22.5,
CHOLMOD 5.3.1 (SuiteSparse 7.10.1), METIS 5.1.0 and OpenBLAS 0.3.29
were installed. Capture source was `f14c53f` and timed replay was
`d730479`. Live C++ source was `35a3c42` with the step count check and
test changes at `5b6ddb8`. Use a fresh directory with at least 6 GiB
available.
The live command below also reads the two completed [historical
banks](history/README.md) in `../history/{forward,reverse}`. Omit the
`../history` argument to benchmark both methods without the archival
timing and untiled physical comparison. Use Python 3.11+, NumPy, SciPy and
GNU time. Run from the checkout root.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
python3 -B docs/benchmarks/test_native_qualification.py
ctest --test-dir build-amd -R '^native_(retained_system|static2d|trace_replay_small|local_replay_small)$' --output-on-failure
python3 -B docs/benchmarks/local_capture.py "$work"
python3 -B docs/benchmarks/local_replay.py "$work"
python3 -B docs/benchmarks/history/local_live.py "$work/live" ../history
```

The scripts use separate processes, a 70-minute limit per process
and GNU time for peak resident memory. The last two accept
`--report-only` for existing measurements and `--output DIR` to write
tables outside the checkout. Reporting the identity audit rereads
the archives. Run the live timer without capture.
