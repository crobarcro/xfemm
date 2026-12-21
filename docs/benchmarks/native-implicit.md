# L8 | Implicit Schur application

[Per-point CSV](native-implicit.csv) · [Log validation](native_implicit.py) · [Operator design](../instanced-mesh-condensation.md#l8-implicit-trace-solve) · [L7 control](native-reuse.md)

**All 211 paired comparisons passed.** The implicit solve reduced
interface storage and finished sooner in all eight sector runs.
The explicit solve finished sooner in all eight full-ring runs.
On the ring the extra operator applications cost more than the saved
assembly time. Keep explicit triples as the leading ring candidate for
L9, retain explicit tiles as a cold-start control and test implicit
tiles on the sector. Neither path has yet been qualified against the
fastest ordinary linear solver.

## Controls and acceptance

Start with [the small systems](../../cfemm/fsolver/test/native_retained_system_test.cpp).
The shared node of two tiles has solution 1/3 for either load order.
A second block uses a non-diagonal interior and reversed trace numbering.
Its exact Schur matrix has diagonal 3.4 and off-diagonal −1.4. Compare
the implicit action with that matrix and L4 on both basis vectors, a
mixed-sign vector and zero. Change the load, coupling and trace diagonal
while retaining the factor, then change the interior and require a miss.
Check zero RHS, all-fixed, disconnected interior, nonzero prescription,
signed endpoints with a direct edge and rejected overlapping pairs.
[Native tests](../../cfemm/fsolver/test/native_static2d_test.cpp) compare
both signs of a sector cut against a full solve, and a welded point load
with an uncondensed neighbour against materialised assembly and fields.

Run the [L7 schedule](native-reuse.md#workloads-and-controls) unchanged
on the 40,329-node periodic sector and 240,906-node closed ring.
Use 1117 Steel at constant μr = 1777, template ordering and precision
1e-12. Tiles means one domain per instance. Triples groups three adjacent
stator slots, leaving each rotor tile separate. Each run has independent
explicit and implicit sessions with identical meshes and fresh caches.
Both reassemble the full verification system, reproject every load and
solve the trace cold at each point. H1, H2 and H3 are off for the timed
legacy comparisons. The ring includes the independent slot reversal
during the seven-point load schedule. The sector omits this reversal.
The 17 inner AGE angles run from 0° to 60°, including 5.25°. The volume
coordinates remain fixed.

Compare against L7 with verified reuse on **both** paths. The L7
reference uses L4 packed blocks and the L5 retained solve with L6
kept-factor recovery. [Prior L7 checks](native-reuse.md#reuse-and-validation)
paired that control with forced L6 rebuilding. At each point require
the existing nodal and FPProc circuit gates, including name, current,
flux linkage and voltage. Check the trace and original full residuals
at 1e-5 and the interior residual at 1e-8 before publishing the solution.
Require a field change of at least 1e-7 between successive points, one
ordering build per path, no session materialisation and no new factors
after the first point. The [independent redraw and saturation
results](native-recovery.md#extended-qualification) belong to L6. They
were not repeated here.

## Measured costs

Times are wall seconds around each session solve, including assembly,
cache lookup, verification, recovery and trial creation. They exclude
meshing, initial ordering, parameter setters and subsequent FPProc
expansion and comparisons. The totals include cold setup at point one.
The later columns pool all other points across both runs. Alternate
which path goes first at every step. Start with L7 in run 1 and L8 in
run 2, using new processes. The CSV records the actual order per point.
Peak RSS is the larger paired process peak in KiB. The shared host had
substantial timing variation, especially between the two runs.

| Geometry | Drive | Plan | L7 total s (1 / 2) | L8 total s (1 / 2) | L7 later median s | L8 later median s | Peak KiB |
|---|---|---|---:|---:|---:|---:|---:|
| Sector | Loads | Tiles | 6.12 / 9.36 | 4.77 / 7.08 | 0.92 | 0.59 | 154,680 |
| Sector | Loads | Triples | 6.10 / 10.99 | 5.00 / 9.28 | 0.74 | 0.67 | 160,228 |
| Sector | Positions | Tiles | 13.83 / 16.57 | 10.43 / 13.41 | 0.71 | 0.51 | 168,308 |
| Sector | Positions | Triples | 12.08 / 22.58 | 10.52 / 21.72 | 0.79 | 0.74 | 172,344 |
| Ring | Loads | Tiles | 48.45 / 50.86 | 63.70 / 55.63 | 5.54 | 7.24 | 791,164 |
| Ring | Loads | Triples | 46.77 / 40.17 | 71.00 / 51.60 | 3.31 | 6.18 | 840,508 |
| Ring | Positions | Tiles | 115.01 / 101.23 | 151.76 / 118.98 | 5.43 | 7.16 | 863,484 |
| Ring | Positions | Triples | 101.79 / 70.12 | 150.45 / 110.25 | 3.32 | 5.33 | 908,448 |

The following counts are per sweep. They agreed in both runs. Times
here are from run 1. Every L8 iteration uses one preconditioner solve
and one operator application. Each point adds one application for
the true residual. The machine's prescribed values are zero. Each
application solves once per domain. The all-local column also counts
one load projection and one field recovery per domain per point.
Each local solve includes both triangular passes and diagonal scaling.
The PC column times the preconditioner solves. Setup includes projection
maps and sparse preconditioner construction. Application, PC and setup
times are nested within `implicit_solve_s`.

| Geometry | Drive | Plan | L7 iterations | L8 iterations | Applies | Local solves in applies | All local solves | Apply s | PC s | Setup s |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sector | Loads | Tiles | 480 | 812 | 818 | 5,726 | 5,810 | 1.47 | 0.019 | 0.015 |
| Sector | Loads | Triples | 420 | 624 | 630 | 1,890 | 1,926 | 1.11 | 0.009 | 0.008 |
| Sector | Positions | Tiles | 1376 | 2273 | 2290 | 16,030 | 16,268 | 3.87 | 0.047 | 0.031 |
| Sector | Positions | Triples | 1206 | 1779 | 1796 | 5,388 | 5,490 | 3.45 | 0.032 | 0.028 |
| Ring | Loads | Tiles | 1365 | 1895 | 1902 | 79,884 | 80,472 | 35.59 | 0.357 | 0.114 |
| Ring | Loads | Triples | 1204 | 1617 | 1624 | 29,232 | 29,484 | 35.96 | 0.210 | 0.111 |
| Ring | Positions | Tiles | 3356 | 4502 | 4519 | 189,798 | 191,226 | 91.58 | 0.940 | 0.358 |
| Ring | Positions | Triples | 2962 | 3853 | 3870 | 69,660 | 70,272 | 87.42 | 0.515 | 0.243 |

For later points, pool both workloads and both runs within each
partition. The medians below explain the change with machine size.
Assembly here covers the second system after local scatter. Solving
includes the L8 preconditioner and true residual. L7 uses the existing
backend timer, which ends before its independent residual check.
Session totals above include both checks.

| Geometry | Plan | L7 assembly s | L7 solve s | L8 assembly s | L8 solve s | L8 apply s |
|---|---|---:|---:|---:|---:|---:|
| Sector | Tiles | 0.330 | 0.106 | <0.001 | 0.243 | 0.238 |
| Sector | Triples | 0.259 | 0.079 | <0.001 | 0.317 | 0.312 |
| Ring | Tiles | 1.235 | 1.671 | 0.001 | 4.643 | 4.566 |
| Ring | Triples | 0.668 | 0.702 | 0.001 | 3.378 | 3.336 |

On the ring, applications took over 98% of the implicit trace solve
time after the first point. Switching from tiles to triples reduced
action solves by 63% on the position sweep. The larger factors offset
much of that gain. For example, in run 1 each action's local solve
cost about 0.48 ms on tiles and 1.25 ms on triples, including the
amortised cost of gather, scatter and the sparse multiply.

Across 188 packed-control points, L8 built 280 interior factors, reused
3,060 and freshly projected 3,340 loads. Its 34,710 PCG iterations
required 34,898 operator applications, 795,216 action solves and
801,896 total local solves. The additional PETSc control used GAMG
only for L7. Both paths used the PETSc verification system with H1
and H2 on. These 23 sector checks covered the six tile loads and
17 triple positions, with another 11,300 total local solves.

| Control | Max trace residual | Max full residual | Max interior residual | Max nodal A difference | Max flux difference (Wb) | Max voltage difference (V) |
|---|---:|---:|---:|---:|---:|---:|
| Packed | 1.0033e-12 | 6.681e-13 | 1.284e-13 | 2.825e-13 | 4.386e-15 | 0 |
| PETSc GAMG | 9.905e-13 | 6.454e-13 | 1.276e-13 | 1.583e-13 | 1.137e-15 | 0 |

## Where the memory goes

Decimal MB, maxima across packed runs. The first table shows one
generation of exact cache payload plus the recovery data per solve.
Both paths keep the same interior factors, private RHS, row maps and
couplings. Implicit entries only need the interior key and allocate
**zero bytes for packed Schur blocks and dense panels**.

| Geometry | Plan | Trace rows | Factors | Recovery | L7 keys | L8 keys | L7 packed Schur |
|---|---|---:|---:|---:|---:|---:|---:|
| Sector | Tiles | 1,198 | 10.07 | 0.55 | 3.22 | 2.78 | 1.77 |
| Sector | Triples | 762 | 11.87 | 0.52 | 3.21 | 2.83 | 1.02 |
| Ring | Tiles | 6,120 | 60.41 | 3.32 | 19.34 | 16.71 | 10.63 |
| Ring | Triples | 3,504 | 71.22 | 3.10 | 19.26 | 16.98 | 6.12 |

| Geometry | Plan | L7 upper | L8 upper | L7 solver estimate | L8 preconditioner | L8 vectors |
|---|---|---:|---:|---:|---:|---:|
| Sector | Tiles | 6.32 | 0.26 | 7.69 | 0.07 | 0.14 |
| Sector | Triples | 3.71 | 0.22 | 4.66 | 0.06 | 0.20 |
| Ring | Tiles | 32.26 | 1.51 | 35.70 | 0.46 | 0.54 |
| Ring | Triples | 18.68 | 1.27 | 20.80 | 0.35 | 0.42 |

The upper triangle counts actual allocated row capacity including
overlaps and structural zeros. L7 scatters dense blocks and reserves
signed edges. L8 stores the uncondensed sparse trace with global and
AGE contributions. The L7 solver column estimates the additional
[packed PCG](../../cfemm/libfemm/spars.cpp) payload as $36e+64n+8$
bytes for $e$ nonzero upper entries and $n$ retained rows. Count a
24-byte linked entry, a double and int per packed off-diagonal, double
diagonal, 64-bit offsets and row pointers, six double vectors and flags.
Stored zeros and spare capacity can raise actual usage. L8 counts the
preconditioner factor entries, three trace vectors, six free vectors,
three integer maps and the largest private action vector.

These figures omit allocator overhead, previous-generation overlap,
temporary factorisation graphs, common data and the original full
verification systems. The paired process peak includes both sessions
and transient post-processing. The tables show which allocations the
implicit path avoids. Separate process peaks are still needed to measure
the actual reduction for a standalone solve.

## L9 decision

Repeat the comparisons with ordinary packed PCG and PETSc, including
eligible warm starts, identical outputs, setup, recovery, verification
and post-processing. Report isolated process peaks, factor fill and
cumulative break-even from the first solve. Recheck both explicit
partitions since L7's earlier runs favoured tiles in total time.
For this implicit method, improving the cost or count of local solves
has substantially more potential than caching the preconditioner setup.
Keep production defaults unchanged.

## Regression results

The ordinary Release suites passed 114 enabled tests each with legacy
and PETSc on Tangle, and 112 with legacy on Triangle with PETSc disabled.
Five previously disabled tests in each configuration remained disabled.
The full-ring commands below ran separately under the extended limits.
Reprocessing the prior L7 logs with the shared reader reproduced the
checked-in L7 CSV byte for byte.

## Reproduce

Use the [L6 dependencies and fixture](native-recovery.md#reproduce).
The checked-in JSON has SHA-256
`5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
GCC 14.2, complex PETSc 3.22.5 and pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b` were used for the sweeps.
The final cfemm tree is `a4a1e5a152de63ce64fe2f0ba3494c6632351ad8`.
The first runs started before adding the control-only GAMG switch
and extra signed and welded solver tests. The numerical implementation
is the same throughout. The repeated measurements used a shared
four-CPU VM with concurrent builds and tests. Run at most two ring
jobs concurrently. Keep one rank and one thread per process.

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
measure_pair() {
  local out=$1 divisor=$2 sweep=$3 partition=$4
  shift 4
  /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
    cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
    --instance-divisor "$divisor" --tiled "$model" "$@" \
    --implicit-sweep "$sweep" "$partition" > "$out.log" 2>&1
  read -r seconds kib < "$out.time"
  test "$kib" -lt 5242880
}
for dir in results results/repeat; do
  extra=()
  if [ "$dir" = results/repeat ]; then extra=(--cached-first); fi
  for divisor in 6 1; do
    for partition in tiles triples; do
      for sweep in loads positions; do
        measure_pair "$dir/$divisor-$partition-$sweep" "$divisor" "$sweep" \
          "$partition" "${extra[@]}"
      done
    done
  done
done

export XFEMM_SOLVER_BACKEND=petsc PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000"
measure_pair results/gamg-loads 6 loads tiles --explicit-multigrid --stiffness-cache on --batch-volume
measure_pair results/gamg-positions 6 positions triples --explicit-multigrid --stiffness-cache on --batch-volume
python3 docs/benchmarks/native_implicit.py results > native-implicit.csv
```

The ordinary CTests `instanced_linear_implicit_loads` and
`instanced_linear_implicit_positions` use the sector with H1 and H2.
The extended tests `native_implicit_ring_{loads,positions}_{tiles,triples}`
expose the first ring pass. Each has a 4,200 s timeout. Use the commands
above to record elapsed time, peak RSS and both solve orders.
For the Triangle configuration use a separate Release build with
`-DXFEMM_MESHER_BACKEND=Triangle -DXFEMM_USE_PETSc=OFF` and run the
ordinary legacy suite.
