# Stator-fixed eccentricity over one pole pitch

**Historical control.** The [PETSc assembly rerun](petsc-assembly.md)
found the cost in air-gap matrix growth. With sparse row reservations,
ordinary GAMG beat serial exact over nine positions in both orders.
The [later packed boundary study](packed-boundary.md) removed a
second assembly bottleneck and restored the serial exact lead.

[Series totals](fixed-motion-summary.csv) · [Points and errors](fixed-motion.csv) ·
[Runner](motion_cost.sh) · [Input and checks](fixed_motion.py) ·
[Earlier rotor-fixed sweep](motion-cost.md)

**Recommend a bounded two-worker O2 prototype.** Exact packed tiles
beat the fastest ordinary solver by **18.6% and 13.4%** over nine
positions. Local work took 55% of linear time and 35% of total time.
The simulation uses lower-strength magnets and annealed steel. Keep
the ordinary default and remeasure for any production material set.
No parallel speedup was measured here.

## Measured results

Times in seconds, including setup in each cumulative column. The move
median covers eight cold moves. The repeat is outside the sweep.
Peak RSS is for the whole process.

| Path and run | 1 pose | 3 poses | 6 poses | 9 poses | Median move | Repeat | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Exact 1 | 44.65 | 110.89 | 226.35 | 342.13 | 38.31 | 3.26 | 612.1 |
| Template GAMG 1 | 49.89 | 147.46 | 300.13 | 442.05 | 49.31 | 19.65 | 707.2 |
| Global GAMG 1 | 52.90 | 135.77 | 275.22 | 420.19 | 45.71 | 15.72 | 754.1 |
| Ordinary packed 1 | 82.66 | 229.94 | 472.94 | 723.15 | 80.82 | 3.33 | 459.1 |
| Ordinary packed 2 | 88.19 | 241.86 | 485.98 | 747.42 | 82.41 | 3.30 | 459.2 |
| Global GAMG 2 | 49.66 | 136.75 | 281.32 | 422.22 | 46.41 | 14.81 | 754.1 |
| Template GAMG 2 | 45.32 | 132.26 | 277.46 | 413.75 | 45.65 | 17.68 | 707.3 |
| Exact 2 | 44.32 | 113.33 | 231.61 | 358.51 | 39.59 | 3.25 | 611.6 |

The observed break-even against **each** ordinary control and their
lower envelope was **one position** in both orders. The second
first-position lead was only 1.00 s. The nine-position leads of
78.06 and 55.24 s are stronger evidence. Even the slower exact
sweep finished before the faster ordinary sweep. Peak RSS cost
about 153 MiB more than ordinary packed and 95–142 MiB less than
GAMG. Global GAMG used fewer iterations in both runs, while the
faster ordering by elapsed time changed.

| Nine positions | Linear iterations | Assembly s, runs 1 / 2 | Linear s, runs 1 / 2 |
|---|---:|---:|---:|
| Ordinary packed | 86,616 | 91.01 / 94.94 | 599.02 / 618.86 |
| Template GAMG | 4,045 | 158.27 / 146.71 | 249.95 / 235.59 |
| Global GAMG | 3,879 | 152.99 / 162.19 | 235.98 / 228.79 |
| Exact | 14,881 | 91.40 / 94.96 | 217.24 / 229.19 |

The assembly difference accounted for 61.59 and 51.75 s against
the winning GAMG controls, most of the advantage. Linear work saved
18.75 and 6.40 s against those controls. In run 2 global GAMG even
spent 0.40 s less in the linear solve than exact. Improvements to
ordinary assembly could change the ranking.

On the *unchanged warm repeat*, assembly alone took 12.93–17.63 s for
GAMG and 1.18–1.30 s for packed paths, with zero linear iterations.
Only 0.38–0.48 s of that PETSc time was volume assembly. The next
profiling target is the rest of assembly, including repeated matrix
finalisation when prescribing boundary rows in
`PetscLinearSystemBackend::set_value`. The timers do not isolate that
function. Keep that investigation separate from O2.

## Decision and stop conditions

Each sweep required 79 assemblies and 70 Newton corrections.
Exact tiles built 42 symbolic patterns with 2,898 subsequent hits.
All 2,940 numerical factors, Schur blocks and reduced loads were
rebuilt. There were no numerical hits.

| Exact phase, seconds | Run 1 | Run 2 |
|---|---:|---:|
| Local work including factorisation | 119.17 | 126.80 |
| Factorisation within local work | 62.11 | 65.69 |
| Trace assembly | 3.75 | 3.93 |
| Trace solve | 84.27 | 87.60 |
| Recovery | 1.29 | 1.40 |

For a two-worker estimate, subtract half the target phase from
the serial total, assuming perfect balance and zero overhead.
Halving the entire local timer would give 282.54 and 295.11 s
(17.4–17.7% saving). This is optimistic. The timer covers local
elimination **and** insertion into the shared system. Halving just
factor construction, including symbolic checks, gives 311.07 and
325.67 s (about 9%). Both scenarios assume ideal scaling.

For O2, start with two workers building private factors, loads and
Schur panels. Keep bounded buffers and merge contributions in tile
order. Avoid concurrent writes to the symbolic cache. Measure worker
imbalance across six rotor and 36 stator tiles. Repeat the two orders
against serial exact and freshly timed ordinary controls. As a proposed
acceptance target, require at least 10% end-to-end improvement over
serial exact in both orders, continued wins over the best ordinary
prefix at nine poses, deterministic assembly, unchanged numerical
checks and RSS below 5 GiB. Report the increase over serial RSS.
Stop if those conditions fail. Factorisation alone is unlikely to meet
that target. Recovery offers little further saving.

## Numerical results

All 72 distinct-position solves and eight repeats passed. Raw exports
were byte-identical across process orders for each path. The converged
steel maxima were 2.1242–2.1659 T. The largest trial value was 2.33342 T
rounded up, leaving 0.0796 T to the last knot. The smallest area ratio
was 0.85446 or higher, with 0.56467 mm reported clearance. Each process
built ten views including the reference and one ordering. Stored mesh
size was 2,257,270 bytes. Every rejection preserved the previous solve.

| Check across all comparisons | Maximum absolute error or residual |
|---|---:|
| Nodal A | 8.49e−14 |
| Fx / Fy (N) | 2.87e−11 / 3.03e−11 |
| Torque (N m) | 7.74e−13 |
| Phase linkage (Wb-turn) | 1.32e−14 |
| Phase current / voltage | 0 / 0 |
| Final nonlinear residual | 8.29e−14 |
| Full / private / trace equation | 3.37e−11 / 3.11e−11 / 2.33e−11 |

The table rounds upper bounds outwards. Fx stayed positive
(12.864–13.166 N) and torque changed sign (−0.372 to +0.381 N m).

## Material evidence and limits

The original 1117 curve ends at 2.46 T and N6 reached 2.90 T.
This study uses a **different magnet and steel** on the same geometry.
Use the FEMM library's *Metals Handbook DC Magnetization Curves*
entry *Carbon steel forgings, annealed* with *NdFeB 10 MGOe (Bonded)*
(µr 1.223, Hc 445,634 A/m). The lower coercivity allows the full
loaded sweep without extending the curve or clipping any field.
Keep the original fixture intact. Changes in material, motion,
optimisations and angular spacing preclude attributing differences
from N6 to any one factor.

- Compare the DC properties and all 29 B,H pairs across the two
  repository copies. Pin the table and generated input by SHA-256.
  The copies share a source. They give one set of material data.
- Check finite, strictly increasing knots starting at zero. Check
  the natural cubic at the knots and the minimum of dH/dB on each
  interval, including interior extrema. The minimum is 604.419 A/(m T).
  Confirm xfemm's prepared data retain the original knots without
  repair and give positive slopes and the specified H values there.
- Bound every isotropic B-H evaluation in the native Newton solve
  and independently check the converged steel elements in FPProc.
  The only nonlinear material here is this steel. The last interval
  runs from 2.14585 to 2.41304 T. Even in range, interpolation
  near the top has sparse support.
- In preliminary single-position screening with the bonded magnet,
  1117 reached 2.184 T at convergence (2.328 T during iteration).
  The annealed grade has explicit handbook provenance. The hot-rolled
  low-carbon candidate failed to return a first result within a
  five-minute screen. These pilots are excluded from the timings.

This validates the published input, interpolation and operating range
for numerical comparisons. There is no batch-specific measurement,
independent nonlinear full-ring redraw or hardware validation here.
In particular this study cannot qualify the original 40 MGOe machine.

## Protocol

Use all 240,906 nodes and 478,500 triangles of the 12-pole, 36-slot
machine. Hold the three circuits at (5, −2.5, −2.5) A. Sample nine
absolute mechanical positions from 0° to 30° in 3.75° steps. This
covers one pole pitch and three slot pitches with no imposed field
symmetry. The endpoints both count as solves. These samples do not
resolve a full revolution or high-order torque harmonics.

Keep +50 µm along the stator x axis and zero dynamic offset. Retain
N6's two-lobed 50 µm rotor ovality at 22.5°. Displace through radius
56.501 mm and taper to zero 1 µm inside the circular AGE trace.
Relative to 0°, the rigid part in the drawing must move by
50 µm × (cos θ − 1, −sin θ). Check this in the rotor, unchanged
coordinates outside the collar and collinear fractional motion
in between to 1e−12 m. Check all exported coordinates for equality
between solves after undoing each ordering.

Enable native mode, warm starts, H1 stiffness caching and H2 volume
batching. Each position changes drawn coordinates, so all nine
distinct solves must start cold. Require one ordering, a new view per
pose, no materialisations and no retries. After the last pose try an
additional +3 mm dynamic offset at 25°. Require a clearance failure
with geometry, field and observables intact. The unedited 30° repeat
must reuse the seed, with one assembly, zero linear iterations and
identical nodal coordinates and potential.

Compare packed PCG with exact Newton elimination (6,120 retained rows)
against ordinary packed PCG and ordinary PETSc CG/GAMG in template and
global order. Packed paths use template ordering. PETSc reuses GAMG
interpolation across Newton steps within a solve. Each new geometry
gets a fresh system. These are the existing optimisation switches,
without an exhaustive PETSc parameter search. Set model precision
to 1e−12 and request PETSc relative tolerance 1e−12, maximum 4,000
iterations. Run one rank with OpenMP and OpenBLAS set to one thread.

Run exact, template GAMG, global GAMG and ordinary packed in isolated
processes, then reverse that order. Charge meshing and setup once,
then the edit and validation, solve including ordering and recovery,
and full postprocessing on every position. Exclude rejection, repeat
and verification exports from cumulative costs. Process wall time and
peak RSS include them. Bound each process to 70 minutes and reject
RSS at or above 5 GiB. Compute break-even as the first strict
cumulative win sustained through nine positions, including against
the fastest ordinary prefix at each length. Two orders give a check
on timing sensitivity, with no claim of statistical significance.

Use the [N4 tolerances](nonlinear-motion.md#gates-and-csv-columns)
and [N6 accounting](motion-cost.md#reading-the-csvs). Compare every
point with all three ordinary solves in its run and each second run
with its matching first run. Report maximum errors over these checks.
The summary's move statistics describe the eight changes after 0°.
Volume time is part of assembly, factorisation part of local work,
and local work and trace solution part of linear time. The zero
entries for condensed diagnostics on ordinary paths are inapplicable.

## Reproduce

Use commit `5b1ccbc9026d40cd583b93e552b0e2a0a221b9e0` for the
benchmark code on #153 (`187bc83911d44a7fb399229ac24441bb8d8dfc43`).
Rebuild clients of the C++ report for its additional scalar.
Use the manual `fixed-motion-cost` suite of Extended machine validation
or run from the repository root with GNU time, NumPy and SciPy.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_USE_PETSc=ON -DXFEMM_MESHER_BACKEND=Tangle
cmake --build build -j2 --target native_machine_g5_5_test \
  eccentric_machine_test analysis_session_options_test native_static2d_test
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -j1 --no-tests=error \
    -R '^(analysis_session_options|native_static2d|eccentric_machine_(nonlinear|linear)_motion)$' \
    --output-on-failure
done
ctest --test-dir build -R '^native_machine_template_multigrid$' --no-tests=error --output-on-failure
python3 -B docs/benchmarks/test_native_qualification.py
bash docs/benchmarks/motion_cost.sh build/fixed stator
python3 -B docs/benchmarks/fixed_motion.py report build/fixed
cat build/fixed/fixed-motion-summary.csv
```

Allow about 0.5 GB for the raw native double exports. Each process
writes ten consecutive triples of x, y and A arrays in logical order.
The manual job retains raw files for 14 days. Set `TIME_BIN` if GNU
time is installed outside `/usr/bin`.

Local run on x86-64 Xeon Platinum 8573C, four CPU quota, 16 GiB
container limit, GCC 14.2 Release (`-O3 -DNDEBUG`), PETSc 3.22.5
complex, NumPy 2.5.5 and SciPy 1.18.1. The local build enabled
extended tests and supplied the pinned Tangle checkout
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b` via `TANGLE_PROVIDER=local`.
The default fetch uses the same revision.

| Input | SHA-256 |
|---|---|
| radial_machine_tiled.json | `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08` |
| mfemm/matlib.dat | `91036f17157305531980cb1db2c48055a8949074a72e6095e4c24844d06e0e96` |
| cfemm/femmcli/release/matlib.dat | `00497fcf9171b55189b162d5fae594a91b026ed7b42b807437fb45be4de237ab` |
| Generated stator.json | `e4370c53e86cdd147040233fc5ec9d4c59884b970cde91872b772b1979e8067b` |

## Validation record

- [All eight CI jobs](https://github.com/crobarcro/xfemm/actions/runs/50684722185)
  passed on the benchmark commit. Each of Tangle and Triangle ran
  121 enabled CTests. The PETSc build ran 123 with each backend.
  Sanitizers, MATLAB with and without PETSc, Octave, 22 Python
  interface tests and 13 qualification tests passed.
- The eight serial sweeps ran locally. Open MPI printed socket
  warnings in the container. The one-rank PETSc solves completed
  on the requested backend. The manual job provides a rerun path.
- Reprocessing the exports reproduced both new CSVs byte for byte.
  The original N6 exports reproduced both earlier CSVs as well.
  On copies of the global-order exports, the checks rejected bad
  ordering and GAMG flags, missing H1 reuse, a stale seed, an incorrect
  view count, an out-of-range trial peak, changed coordinates, a
  corrupted potential and a moved repeat.
- After the timing runs all nine local CTest invocations above passed,
  including the compact nonlinear motion, session options and native
  static tests on both backends and the PETSc template multigrid case.
