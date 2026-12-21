# L7 | Exact local operator reuse

[Paired results](native-reuse.csv) · [Validation and CSV script](native_reuse.py) · [Cache design](../instanced-mesh-condensation.md#l7-exact-local-reuse) · [Fresh L6 controls](native-recovery.md)

**All 211 paired comparisons passed.** On the full ring with individual
tiles, 17 rotor positions took 100.61 and 106.90 s with exact reuse,
compared with 293.79 and 295.01 s when rebuilding the L6 operators.
Across both runs for every workload, cumulative L7 time stayed below
L6 from the second point onward. This crossover applies only to the
two explicit condensation paths. L9 still needs paired ordinary solver
controls and end-to-end timings.

## Workloads and controls

Use the checked-in RNFoundry-derived 12-pole, 36-slot machine with the
L6 constant-permeability law (1117 Steel, μr = 1777), template ordering
and precision 1e-12. The ring uses an independent slot-0 circuit. The
sector uses periodic seams and a periodic AGE. No symmetry constraints
are added to the full annulus. Compare one domain per tile with one per
rotor tile and one per group of three adjacent stator slots.

* **Excitation** holds the inner AGE angle at 5.25°. Start at zero current
  then apply (0.125, −0.0625, −0.0625) A and (1.25, −0.625, −0.625) A.
  On the ring reverse just slot 0 to −1.25 A. Continue with
  (−1.25, 0.5, 0.25) A, (5, −2.5, −2.5) A and zero. Slot 0 follows
  phase A except at the reversal. The high-current point tests a linear
  load change. The [L6 nonlinear controls](native-recovery.md#extended-qualification)
  cover saturation.
* **Position** holds (1.25, −0.625, −0.625) A and sweeps the inner AGE
  through 0°, 4°, 5.25°, 8° and then 12° through 60° in 4° steps.
  The outer angle stays zero. This is the same 17-point schedule as
  the [offline algebra experiment](linear-sweep.md). The gap moves by
  changing its coupling weights. The volume coordinates stay fixed.

Both paths use independent analysis sessions with the same input mesh,
the same field ordering and the same linear solver. Each step solves the
retained equations cold. L6 builds all factors and explicit Schur blocks,
keeps the factors for recovery and releases them at the end of the solve.
L7 starts with an empty cache at the start of **each** sweep. It checks
the actual sparse coefficients and retains reusable operators after
successful recovery. Both reassemble the full constrained verification
system, reproject all domain loads and solve the current interface system.

The paired timing tables use packed legacy PCG with H1, H2 and H3 off. Each pair
of sessions runs in one process. Alternate the solver called first at each
point. Start with L6 in run 1 and L7 in run 2, in fresh processes. Times
are wall seconds around each session's solve, including synchronization,
assembly, residuals, recovery and trial creation. They exclude initial
meshing and ordering, parameter setters, FPProc expansion and the later
field and circuit comparisons. The shared four-CPU VM also ran builds and
tests. Treat small differences and individual point timings cautiously.

## Measured costs

| Geometry | Drive | Partition | L6 total s (1 / 2) | L7 total s (1 / 2) | L7 ahead by point (1 / 2) |
|---|---|---|---:|---:|---:|
| Sector | Loads | Tiles | 12.71 / 17.13 | 5.63 / 7.02 | 1 / 1 |
| Sector | Loads | Triples | 16.19 / 23.49 | 5.47 / 7.12 | 2 / 1 |
| Sector | Positions | Tiles | 32.15 / 46.93 | 12.33 / 21.37 | 1 / 2 |
| Sector | Positions | Triples | 59.69 / 60.23 | 13.06 / 14.17 | 1 / 2 |
| Ring | Loads | Tiles | 92.12 / 118.12 | 39.65 / 46.69 | 2 / 1 |
| Ring | Loads | Triples | 160.32 / 181.67 | 44.77 / 49.99 | 2 / 2 |
| Ring | Positions | Tiles | 293.79 / 295.01 | 100.61 / 106.90 | 2 / 1 |
| Ring | Positions | Triples | 488.77 / 447.76 | 104.25 / 110.01 | 2 / 2 |

| Geometry | Drive | Partition | L7 cold s (1 / 2) | L7 later s, median [range] | L6 later s, median | Peak KiB |
|---|---|---|---:|---:|---:|---:|
| Sector | Loads | Tiles | 2.01 / 2.78 | 0.76 [0.69–0.94] | 2.22 | 148,316 |
| Sector | Loads | Triples | 2.65 / 3.46 | 0.61 [0.49–0.92] | 3.15 | 146,160 |
| Sector | Positions | Tiles | 1.85 / 4.41 | 0.79 [0.59–2.10] | 2.12 | 158,248 |
| Sector | Positions | Triples | 2.70 / 3.61 | 0.64 [0.49–0.83] | 3.38 | 159,284 |
| Ring | Loads | Tiles | 14.61 / 14.32 | 4.76 [3.81–6.56] | 15.31 | 722,444 |
| Ring | Loads | Triples | 23.44 / 24.14 | 4.01 [2.76–4.86] | 24.96 | 768,100 |
| Ring | Positions | Tiles | 13.74 / 17.39 | 5.41 [4.08–8.29] | 17.02 | 822,364 |
| Ring | Positions | Triples | 26.94 / 35.66 | 4.49 [3.03–7.65] | 26.58 | 828,356 |

Each total includes the first cold point. Later times pool both runs
after the first point. The crossover is the first one-based point at
which cumulative L7 time stays strictly below L6 through the end of that
run. A crossover at point one can reflect cold timing noise. The
`first` column of the CSV identifies the starting path for the run.
`process_s` and `peak_KiB` repeat the process totals on each row.
The Schur timer covers key lookup, any elimination, load projection
and local scatter and is nested in the session time.

**Keep both partitions for L8.** On the full ring individual tiles had
the lower total in both repetitions of both sweeps. Stator triples had
larger cold costs but lower median update times. Their retained dimension
fell from 6,120 to 3,504. The measured ranges overlap. Two runs on a
shared machine do not establish a universal winner. The earlier offline
crossover against full sparse LU uses a different algorithm and control.

For implicit application, compare operator actions on local basis vectors
and signed assemblies against the explicit path first. Count every local
solve and preconditioner application. The explicit packed blocks account
for only 6.12–10.63 MB on this ring. Include interface assembly and solver
memory as well as the cost of applying the implicit operator.

## Reuse and validation

Across 188 paired packed-PCG points L7 built 280 interior factors and
280 Schur matrices on the first points, then reused each kind 3,060
times. L6 built 3,340 of each. Both paths rebuilt 3,340 domain loads.
The four full-ring slot reversals changed the field while keeping the
operator matches. All 42 individual tiles or all 18 grouped domains
matched after every AGE update, including fractional angles.

There were **zero within-solve hits on the machine**. Equal template
identity does not establish exact equality of local matrices assembled
in welded coordinates. The measured benefit comes from reuse over time.
A new rotation-equivalence rule would need its own proof or error study.

| Geometry | Partition | Domains | Retained | Keys MB | Factors MB | Packed Schur MB |
|---|---|---:|---:|---:|---:|---:|
| Sector | Tiles | 7 | 1,198 | 3.22 | 10.07 | 1.77 |
| Sector | Triples | 3 | 762 | 3.21 | 11.87 | 1.02 |
| Ring | Tiles | 42 | 6,120 | 19.34 | 60.41 | 10.63 |
| Ring | Triples | 18 | 3,504 | 19.26 | 71.22 | 6.12 |

Payloads in decimal MB count live entries of one cache generation.
They exclude spare vector capacity, map nodes, scratch space and the
previous generation during lookup. A process peak includes both sessions,
ordinary full verification systems and transient FPProc expansion. It
cannot measure the memory increase of one strategy in isolation.

The analytical tests cover changed private and trace loads, permuted
insertion order, an isolated trace coefficient change, a coupling
change, a one-ULP interior change and rejection of non-finite results.
The native session tests use translated copies with different drives
to exercise real within-solve sharing. One changed material rebuilds
only its own operator. A magnetisation direction edit changes a load.
A mixed boundary marker invalidates the old partition. A welded
anisotropic ring tests an axis rotation while all physical nodes stay
fixed, then a changed canonical weld representative in another domain.
Both edits cause one local miss and leave the other domain reusable.

Across all packed-PCG points the largest retained, full and private
residuals were 2.22e-12, 1.46e-12 and 3.84e-13. A separate check with
PETSc GAMG, H1 and H2 enabled covered 6 sector drives on tiles and
17 positions on triples. It built 10 factors and Schur blocks, hit 83
of each and rebuilt 93 loads. Its maximum full residual was 2.28e-13.
Across both backends the maximum reported differences in nodal A,
FPProc flux linkage and voltage were zero. Each comparison also checks
circuit identity and current. These are linear L6 equivalence checks.
The independent physical redraw and saturation qualifications remain
the [separate L6 measurements](native-recovery.md#extended-qualification).

The ordinary suites passed 112 enabled tests each with legacy and PETSc
on Tangle, and 110 with PETSc disabled on Triangle. Five previously
disabled tests per configuration remained disabled. The first Triangle
build preceded the final cache publication guard and extra rejection
checks. Its six focused tests passed again after rebuilding the final tree.

## Reproduction

The measurements use the [L6 machine fixture and dependency versions](native-recovery.md#reproduce)
with GCC 14.2, complex PETSc 3.22.5 and Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`. The final cfemm tree is
`9feafff7e1c3177a1bcfeb70fcf050b0b0bf3576`. The first pass began on
the development build before adding the reverse-order switch and
guarding cache publication after failed recovery. The second pass uses
the final tree. The matrix comparison, factorisation, projected load,
solver tolerances and successful recovery path are the same.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build -j2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -LE extended-machine \
    --no-tests=error --output-on-failure -j1
done
export XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed
model=mfemm/testing/radial_machine/data/radial_machine_tiled.json
mkdir -p results/repeat
for dir in results results/repeat; do
  extra=()
  if [ "$dir" = results/repeat ]; then extra=(--cached-first); fi
  for divisor in 6 1; do
    for partition in tiles triples; do
      for sweep in loads positions; do
        out=$dir/$divisor-$partition-$sweep
        /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
          cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
          --instance-divisor "$divisor" --tiled "$model" "${extra[@]}" \
          --reuse-sweep "$sweep" "$partition" > "$out.log" 2>&1
        read -r seconds kib < "$out.time"
        test "$kib" -lt 5242880
      done
    done
  done
done
export XFEMM_SOLVER_BACKEND=petsc PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000"
for sweep in loads positions; do
  partition=tiles
  if [ "$sweep" = positions ]; then partition=triples; fi
  out=results/gamg-$sweep
  /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
    cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
    --instance-divisor 6 --multigrid --stiffness-cache on --batch-volume \
    --tiled "$model" --reuse-sweep "$sweep" "$partition" > "$out.log" 2>&1
done
python3 docs/benchmarks/native_reuse.py results > native-reuse.csv
```

Run up to two full-machine commands concurrently. The extended CTests
`native_reuse_ring_{loads,positions}_{tiles,triples}` also expose the
first pass. Run one per resource-bounded job. Routine
`instanced_linear_reuse_loads` and `instanced_linear_reuse_positions`
use the sector with H1 and H2 enabled and test tiles and triples
respectively. No RNFoundry installation is required.
