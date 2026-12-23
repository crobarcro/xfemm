# Replaying the Newton interface on the eccentric full ring

**Follow-up.** The [live Newton study](newton-amd.md) measured
end-to-end savings of 46.3% coarse and 34.6% dense with opt-in AMD
Cholesky. This earlier study isolates the interface.

Across the nine positions, the mean time to solve the
captured interface equations fell from 71.24 to 3.43 seconds on the
coarse ring and from 93.46 to 5.80 seconds on the dense ring. Those
20.7× and 16.1× ratios apply **only to the reduced linear systems**.
The default in these comparisons remains packed PCG.
There is no change to worker defaults.

[Per-equation timings and errors](trace-replay.csv) ·
[Isolated runs](trace-replay-summary.csv) ·
[Capture](trace_capture.sh) · [Runner and checks](trace_replay.py)

## What changed with resolution?

| Full ring | Field nodes | Triangles | Retained rows | Stored upper entries | Newton solves | Of which corrections | Packed iterations |
|---|---:|---:|---:|---:|---:|---:|---:|
| Coarse | 101,784 | 200,616 | 5,340 | 704,310–706,542 | 71 | 9 | 15,392 |
| Dense | 240,906 | 478,500 | 6,120 | 978,666–980,898 | 70 | 9 | 14,881 |

Increasing field size by 137% added only 15% to interface dimension.
Eliminating tile interiors produces many connections between boundary
nodes. The symmetric interface matrices occupy about 5% of a full
square, counting both triangles. Each PCG iteration must traverse this
graph. Direct elimination processes more entries but solves each new
tangent in one factorization and one back-substitution pair.

## Complete trajectory

The first timing column gives forward / reverse **method order** in
seconds. The next four columns are two-run means. RSS is the higher
isolated process peak. Setup and solve have different meanings for
direct and iterative methods, detailed [below](#timing-boundaries).
All rows except the reference BLAS comparison use one OpenBLAS thread.

| Coarse, 71 equations | Total s by pass | Setup s | Factor s | Solve s | Mean total s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Packed PCG | 71.41 / 71.07 | 1.99 | — | 67.52 | 71.24 | 72.1 |
| Natural LLᵀ | 8.34 / 8.81 | 0.13 | 8.18 | 0.27 | 8.58 | 61.2 |
| AMD LLᵀ | 4.06 / 2.81 | 0.27 | 3.02 | 0.14 | **3.43** | 78.5 |
| AMD LLᵀ, fresh analysis | 5.26 / 5.04 | 1.93 | 3.09 | 0.13 | 5.15 | 78.6 |
| METIS LLᵀ | 3.54 / 3.72 | 0.48 | 3.00 | 0.14 | 3.63 | 73.8 |
| AMD simplicial LDLᵀ | 25.81 / 25.79 | 0.36 | 25.13 | 0.31 | 25.80 | 69.3 |
| METIS LLᵀ, reference BLAS | 15.09 / 14.37 | 0.53 | 13.84 | 0.36 | 14.73 | 70.4 |

| Dense, 70 equations | Total s by pass | Setup s | Factor s | Solve s | Mean total s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Packed PCG | 89.66 / 97.26 | 2.49 | — | 88.41 | 93.46 | 89.0 |
| Natural LLᵀ | 9.54 / 12.21 | 0.19 | 10.35 | 0.33 | 10.87 | 74.4 |
| AMD LLᵀ | 4.83 / 6.77 | 0.40 | 5.20 | 0.20 | **5.80** | 101.4 |
| AMD LLᵀ, fresh analysis | 7.69 / 8.88 | 2.79 | 5.28 | 0.21 | 8.28 | 101.4 |
| METIS LLᵀ | 5.46 / 6.68 | 0.59 | 5.28 | 0.20 | 6.07 | 96.0 |
| AMD simplicial LDLᵀ | 31.92 / 48.90 | 0.33 | 39.68 | 0.41 | 40.41 | 88.3 |
| METIS LLᵀ, reference BLAS | 23.35 / 28.49 | 0.65 | 24.71 | 0.56 | 25.92 | 92.0 |

Even comparing just the packed solve clock with the entire AMD direct
clock gives 19.7× coarse and 15.2× dense. The packed control reproduced
every iteration count. Across all 2,038 solves, including the smaller
screen below, the largest true relative residual was 1.01e−10. The
largest scaled component difference was 3.01e−9 and the largest relative
vector difference 7.11e−10. For AMD LLᵀ alone, relative vector
differences stayed below 1.8e−11. All factorizations succeeded.

### Ordering, reuse and storage

| LLᵀ order | Coarse structural entries | Coarse value slots | Dense structural entries | Dense value slots |
|---|---:|---:|---:|---:|
| Natural | 2,921,019 | 3,279,796 | 3,618,909 | 4,065,032 |
| AMD | 1,568,206 | 1,921,988 | 2,069,291 | 2,578,192 |
| METIS | 1,513,738 | 1,875,802 | 2,254,265 | 2,801,856 |

These are maxima over the sweep. Structural counts sum CHOLMOD column
counts. Supernodal storage allows extra slots for dense blocks. AMD
needs up to 14.7 / 19.7 MiB for factor doubles alone, excluding indices,
workspaces and the input matrix. Peak RSS also reflects temporary
ordering storage. Natural order uses more factor slots yet has lower RSS.

- **Ordering.** Natural means the existing retained order without a
  further postorder. Both approximate minimum degree (AMD) and METIS
  nested dissection cut fill substantially. Each won one pass at each
  resolution. AMD has the lower mean and needs no METIS dependency in
  an integration experiment. METIS merits retaining as a memory control.
- **Reuse.** Nine AMD analyses instead of 71 / 70 reduced mean setup
  from 1.93 to 0.27 s coarse and 2.79 to 0.40 s dense. Total savings
  were 33% and 30%. Every equation still needed a numerical factorization.
- **Implementation.** Supernodal LLᵀ uses optimized dense kernels.
  Switching only the BLAS/LAPACK stack improved METIS time by about
  4×. Even reference BLAS beat packed on both meshes. The simplicial
  LDLᵀ variant used fewer value slots but took much longer. This
  comparison changes both the factor form and kernel strategy.

## PETSc screen

For each mesh we replayed just the first ordinary equation and final
correction at 0° and 3.75°. This exercises a pattern change and two
very different RHS scales. Rows show the same four matrices in separate
processes, two-run mean seconds, iterations per pass and peak RSS.
These are fresh one-rank PETSc CG solves using the existing complex
build with ICC(0) or GAMG, a 4,000 iteration cap and no hierarchy reuse.

| Method | Coarse s | Iterations | Peak MiB | Dense s | Iterations | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Packed PCG | 4.29 | 1,021 | 70.9 | 5.91 | 949 | 88.7 |
| METIS LLᵀ | 0.36 | — | 72.8 | 0.53 | — | 94.8 |
| PETSc ICC(0) | 7.64 | 451 | 81.8 | 12.25 | 484 | 104.9 |
| PETSc GAMG | 49.40 | 837 | 151.9 | 62.48 | 785 | 207.1 |

ICC roughly halved iterations but cost more even excluding insertion
and first-use setup. GAMG was much more expensive. These results justify
stopping the fresh-preconditioner screen here. They do not evaluate
real-scalar PETSc, reused interpolation, MATIS/BDDC, FETI-DP or ordinary
full-field GAMG. No four-equation time is extrapolated to a sweep.

## Implications for an integrated experiment

A simple estimate replaces only the historical serial exact trace solve
clock with the **entire** AMD replay time. It leaves all existing local
elimination, interface assembly, edits, recovery and post-processing
costs in place. This is a sensitivity estimate using two-run means,
not a measured machine speedup.

| Mesh | Previous nine-position total s | Previous packed trace s | New standalone AMD s | Estimated total s | Estimated reduction |
|---|---:|---:|---:|---:|---:|
| Coarse | 120.22 | 67.08 | 3.43 | 56.57 | 53% |
| Dense | 243.02 | 77.38 | 5.80 | 171.44 | 29% |

The historical dense packed solve was faster than this replay's packed
solve. Using the earlier trace clock avoids credit for that difference.
Actual savings depend on sparse conversion, allocator behaviour,
nonlinear step counts and numerical agreement. Dense local elimination
already took about 111 s per sweep. Once the interface is cheaper that
phase is the dominant opportunity. Additional workers must remain
optional for optimisers running multiple machines concurrently.

1. Prototype opt-in AMD LLᵀ on the **constrained** exact path with
   explicit failure on unsupported cases or a non-positive pivot. Keep
   packed as the default. Check dependency availability and distribution
   terms before shipping. Scope symbolic reuse to the plan, ordering,
   row map and exact pattern. Rebuild numerically on every tangent.
2. Start with analytical field and correction examples. Check the
   recovered full equation, then rerun both meshes against serial packed
   exact and ordinary controls. Include forces, torque, flux linkage,
   voltage, rejected edits, cold starts, eligible warm starts and fresh
   sessions. Measure conversion time and peak whole-process memory.
3. Require a repeatable end-to-end gain before extending to other
   partitions. Revisit iterative methods if larger interfaces make fill
   or memory prohibitive. This evidence covers only the 42-tile full ring.

## Which equations were timed?

We captured the constrained upper triangle, full solver row IDs, right-hand
side and packed solution immediately after each recovered exact Newton step.
This includes prescribed values and the actual moving air-gap stencil.
The [fixed-motion recipe](fixed-motion.md#protocol) uses the 360° 12-pole,
36-slot machine with six rotor tiles and 36 stator tiles, annealed carbon
steel (29 validated points), bonded magnets and (5, −2.5, −2.5) A. The
rotor has 50 µm stator-fixed eccentricity and 50 µm ovality at 22.5° phase.
Template ordering, H1 and H2 are enabled. All local work is serial.

Nine positions run from 0° to 30° in 3.75° steps. Each move changes
coordinates, so the first solve at every position is cold. At each position
we include the final correction but exclude the residual-only convergence
assembly. A rejected movement and an unchanged warm repeat validate the
capture. The repeat needs no linear solve. We have no seeded interface
timings. The archive has no starting-vector field.

The control produced byte-identical x, y and potential exports against
run 1 of the [coarse](coarse-packed-boundary.md) and
[dense](packed-boundary.md) serial exact studies. The existing
`check_boundary` and `compare_fixed` checks also passed against those
exports, including currents, voltages, flux linkages, force and torque.
Every packed replay must reproduce the recorded vector bit for bit and
take the recorded number of iterations. A fresh solve starts from zero
even when the same graph is reused.

The direct path interprets upper CSR as lower CSC. For each new pattern
it orders and analyses the matrix. Reuse requires identical full row IDs,
offsets and column indices, including structural zeros. The Python report
independently checks the expected rebuilds from a digest of those arrays.
The graph changed at all eight movements and never within a pose.
**Only symbolic work carries over.** Every step factors the current
matrix and solves its own RHS. Reusing a numerical factor across
permeability updates would solve a different equation.

The iterative tolerance is 1e−14. Internal convergence norms differ.
Every method must independently satisfy ‖Sx − b‖₂ / ‖b‖₂ ≤ 1e−5,
maxᵢ |xᵢ − xᵢᴾᶜᴳ| / (1 + |xᵢᴾᶜᴳ|) ≤ 1e−7 and
‖x − xᴾᶜᴳ‖₂ / ‖xᴾᶜᴳ‖₂ ≤ 1e−7. The last check matters for the
tiny corrections. Each candidate sees the original control trajectory.
Its answers do not feed the next constitutive evaluation. Field recovery,
nonlinear convergence, force and circuit agreement for the **candidate**
therefore remain to be measured.

## Timing boundaries

One process per mesh, method, scope and pass. The second pass reverses
method order within each scope. Equations always stay in Newton order.
Two runs on shared hardware show sensitivity to order and load, with no
statistical confidence claim.

- The primary clock sums work from a validated in-memory equation to a
  copied answer. It excludes archive I/O, independent verification, CSV
  writes and process startup. GNU time records separate wall time and
  peak RSS for the whole isolated process. RSS includes libraries, the
  current input and validation scratch. It cannot be added to machine RSS.
- Packed and PETSc setup includes allocation, row sizing and matrix
  insertion. Solve includes the backend solve call, including PCG
  packing or PETSc final assembly, preconditioner construction and
  iterations. Total also includes copying the answer and releasing
  the backend. PETSc initialization is charged on first use.
- CHOLMOD setup includes matrix wrapping, pattern comparison and any
  symbolic analysis. Factor and solve are numerical factorization and
  triangular solution with permutation and output copy. CHOLMOD context
  creation and final cache destruction are outside the equation clocks.
  The direct path starts with contiguous sparse arrays. Conversion from
  the live retained assembly would have a cost that this experiment
  cannot measure. Compare against packed solve alone as a cross-check.
- No meshing, full-field assembly, formation of local Schur blocks,
  recovery or post-processing enters these clocks. Comparisons to
  untiled xfemm belong in the [machine guide](performance-guide.md).

## Reproduction

Run from the repository root. Capture source
`632490b6866ff31a7c4e200e136f6ec55793eaa9` is based on
`4725f1333becad2c39f38c7aba2c856a3a23c118`. Replay source
`da9b372c4502d734e87538fcf3148d2fae21337e` includes both programs.
Use separate build trees and avoid building different configurations
concurrently into the shared `cfemm/bin` directory.

The Linux Release build used GCC 14.2 (-O3, NDEBUG), pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, complex PETSc 3.22.5
on one rank, SuiteSparse 7.10.1 (CHOLMOD 5.3.1), METIS 5.1.0,
Debian reference BLAS/LAPACK 3.12.1 and pthread OpenBLAS 0.3.29.
The host was a Xeon Platinum 8573C with a four-CPU quota and 16 GiB
RAM. Open MPI emitted container socket warnings during initialization.
The replay target alone needs CHOLMOD and is off by default.
The full runner needs a METIS-enabled CHOLMOD, the PETSc build,
Python with NumPy and SciPy, GNU time, timeout and ldd.

```sh
cmake -S cfemm -B build-trace -DCMAKE_BUILD_TYPE=Release \
    -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON \
    -DXFEMM_ENABLE_TRACE_REPLAY=ON -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build-trace --target native_machine_g5_5_test native_trace_replay native_static2d_test
ctest --test-dir build-trace -R '^native_(static2d|trace_replay_small)$' --output-on-failure
python3 -B docs/benchmarks/test_native_qualification.py

# Set the default library search path to reference BLAS/LAPACK first.
# TRACE_BLAS must contain the optimized libblas.so.3 and liblapack.so.3.
export TRACE_BLAS=/usr/lib/x86_64-linux-gnu/openblas-pthread
root=$(mktemp -d)
bash docs/benchmarks/trace_capture.sh "$root"
python3 -B docs/benchmarks/trace_replay.py "$root" --output "$root"
# Regenerate the two CSVs from completed individual runs without re-solving.
python3 -B docs/benchmarks/trace_replay.py "$root" --output "$root" --report-only
```

The scripts set one OpenMP and OpenBLAS thread, bound each process to
70 minutes and check peak RSS below 5 GiB. The driver checks BLAS resolution.
Set `TIME_BIN` if GNU time is outside /usr/bin. For nonstandard suites,
set `CHOLMOD_INCLUDE_DIR` and `CHOLMOD_LIBRARY` at CMake configuration.
The local build used the pinned Tangle checkout via
`-DTANGLE_PROVIDER=local -DTANGLE_SOURCE_DIR=...`.

The generated stator JSON has SHA-256
`e4370c53e86cdd147040233fc5ec9d4c59884b970cde91872b772b1979e8067b`.
Large binary inputs stay outside Git. These SHA-256 values identify
the measured run, not portable numerical tolerances.

| Mesh | Archive | Full-field control |
|---|---|---|
| Coarse | `a45440c62696b21d9a1941736fbea3e671a75573f8fa97712a754758732d4c5e` | `912470d8999262cee5b32e0ea17940aa9a92e032fa5cc9ce697efa7b013d7222` |
| Dense | `866ba2a0fd4a6cd7d5163de7fa5bc6b32583881eb9e7d3f13734c3abdf40e328` | `acc7d86630429a95b186026dd18622d7d61cbd5d00426d3f1886f79921472c6f` |

[Writer](../../cfemm/fsolver/test/TraceArchive.h) and
[reader](../../cfemm/fsolver/test/native_trace_replay.cpp) use local
native-endian records. Seven int32 values give magic 0x58465431,
zero-based pose and step, correction flag, dimension n, upper entries z
and packed iterations. Then come a double tolerance, int32 row IDs (n),
offsets (n+1), columns (z), and doubles for values (z), load (n) and
reference solution (n). No padding or file header. The format is for
trusted benchmark data only.
