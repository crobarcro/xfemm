# L6 | Native linear field recovery

[Direct native comparisons](native-recovery.csv) · [Full-ring cases](native-recovery-qualification.csv) · [Independent redraw](native-recovery-redraw.csv) · [Algorithm](../instanced-mesh-condensation.md#l6-field-recovery)

**All 15 recovered full-ring states passed.** The maximum full residual
was 1.82e-12 and the largest private residual was 2.09e-13. Both
recovery policies also passed against ordinary native solves. Keep
factors for the next reuse experiment when memory permits. Leave
production defaults unchanged.

## What the checks establish

1. The analytical tests recover $7/6$ and $1/6$ on two private nodes
   around a shared $1/3$ trace, then swap the loads. They include a
   prescribed sole anchor, an isolated SPD block, both signs of a paired
   cut, and invalid maps. Native tests cover mixed global and local
   triangles, welded loads, all-retained blocks, stale plans, rejected
   nonlinear input and resetting the diagnostic.
2. The benchmark solves by direct insertion, then repeats each drive
   with stator triples and individual tiles. It compares constrained
   matrices, loads, all solver rows and physical potentials, verifies the
   exact conversion factor and reads each solution through
   `FPProc::OpenNativeDocument`. Circuit identity, current, linkage and
   voltage use the C6 limits. The direct field never enters recovery.
3. The machine harness independently solves the materialised mesh and
   uses the recovered field in the ordinary native trial. It checks
   coordinate association, element B and H including the Lua magnet
   directions, circuit linkage, energy, coenergy, AGE, weighted stress
   and driven winding Lorentz results. The loaded 5° sector passed on
   legacy and PETSc. Peak differences across the two runs were
   6.70e-13 Wb/m in A, 1.68e-10 T in B, 1.25e-5 A/m in H and
   7.86e-14 Wb-turn in linkage.
4. The full-ring qualifications below also use a separate conventional
   drawing for the independent case. The linear controls remove the
   B-H curve for 1117 Steel in memory on all paths, including FPProc.
   They preserve the initial relative permeability of 1777. There is no
   nonlinear elimination or factor reuse between domains or solves.

## Direct comparisons

The usual field and circuit tolerances apply. The periodic sector uses
H1 and H2. The antiperiodic diagnostic and closed ring use neither. H3
is off. The antiperiodic case exercises both the seam and AGE sign, with
no claim of physical periodicity. At 0° run zero current then
(1.25, −0.625, −0.625) A. Move to 5.25° at fixed current. The ring adds
a fourth drive reversing only the independent slot-0 winding.

All 52 checks passed. Each of 26 combinations of backend, partition,
drive and geometry ran under both policies. The residual and field error
columns agree between policies at the reported precision.

| Case | Checks | Max full residual | Max private residual | Max ΔA (Wb/m) | Max Δlinkage (Wb-turn) |
|---|---:|---:|---:|---:|---:|
| Periodic sector, legacy and PETSc | 24 | 1.27e-12 | 2.20e-13 | 6.93e-13 | 1.82e-13 |
| Antiperiodic sector, packed | 12 | 1.14e-12 | 3.13e-13 | 2.80e-14 | 1.36e-14 |
| Independent winding ring, packed | 16 | 1.48e-12 | 1.27e-13 | 3.96e-13 | 3.18e-13 |

The full and private residuals use the original constrained load norm.
The CSV reports the maximum absolute error in physical A for each solve.
The circuit columns compare FPProc linkage and voltage on the direct
and recovered results. A zero voltage difference is expected
for identical DC winding data and currents.

## Keep or rebuild

| Case | Partition | Payload MB keep / rebuild | Recovery s keep / rebuild | Session s keep / rebuild |
|---|---|---:|---:|---:|
| Periodic sector | Tiles | 10.62 / 4.59 | 0.0032 / 1.69 | 2.21 / 4.45 |
| Periodic sector | Stator triples | 12.39 / 4.61 | 0.0038 / 3.26 | 3.40 / 9.23 |
| Ring | Tiles | 63.74 / 27.55 | 0.0315 / 7.85 | 14.68 / 21.93 |
| Ring | Stator triples | 74.33 / 27.68 | 0.0375 / 14.85 | 22.94 / 34.28 |

The table uses medians across three sector or four ring drives on packed
PCG. Recovery includes gathering the retained solution, sparse load
updates, any refactorisation, triangular solves and mapping back.
`session_s` includes the full verification assembly, capture and residual
check, and excludes the later FPProc comparisons. Payload counts live
entries in the private maps, loads, coupling rows and either factors or
sparse interior blocks, including the latter's row objects and node IDs.
It excludes vector spare capacity, allocator overhead, common container
headers, transient scratch, full and trace systems, trial vectors and
post-processing geometry. It is a storage calculation, separate from
the measured process RSS.

The packed ring processes took 261.10 s and 341.65 s with peaks of
710,748 and 660,752 KiB for keep and rebuild respectively. Each process
includes four ordinary controls and both partitions per point.
`native_direct_s` repeats that point's control for each partition.
The ordinary solve median was 14.82 s in the keep run and 15.35 s in
the rebuild run. A 14.68 s tile median is too close to the control to
claim a benefit on this shared host. The [offline sweep](linear-sweep.md)
repaid setup by position six for triples with reusable operators and a
different factorisation. Its crossover cannot be transferred to these
cold native diagnostics.

**Next experiment.** Keep the factors when memory permits and use
individual tiles as a cold control. In L7 compare reuse off and on
for the same loads and positions, including triples. Recompute the
condensed load after a source change. Check operator equality before
sharing and test a deliberate miss after a local change. L8 should
account for every triangular solve in implicit application. L9 needs
paired repeated timings with the verification matrix removed, including
residual evaluation and post-processing.

## Extended qualification

All six jobs passed within the 70 minute and 5 GiB limits. Times include
the complete CTest invocation and any fixture setup. RSS is the largest
process high-water mark. Each row covers both control and candidate
work, with different physics and backends between rows.

| Case | Field path | States | Wall s | Peak KiB |
|---|---|---:|---:|---:|
| Independent redraw | Linear recovery | 4 | 541.87 | 1,665,340 |
| Full-pitch electrical | Linear recovery | 6 | 334.19 | 1,138,196 |
| Original winding balanced | Linear recovery | 5 | 258.09 | 1,127,408 |
| Independent redraw | Ordinary nonlinear | 4 | 3,221.95 | 2,235,252 |
| Full-pitch electrical | Ordinary nonlinear | 6 | 2,001.72 | 2,308,112 |
| Original winding balanced | Ordinary nonlinear | 5 | 1,576.08 | 1,958,256 |

The independent comparison uses all six rotor and 36 stator tiles,
304,968 tiled nodes and 249,405 independently drawn nodes. The AGE
rings have 2,880 and 3,000 intervals respectively. The other two
comparisons use 240,906 tiled nodes. The qualification CSV reports
same-mesh differences, with recovery-specific columns empty for ordinary
nonlinear runs. Step numbers are zero-based. Independent steps 2 and 3
have identical phase currents and opposite slot-0 current. The redraw
CSV compares native against the conventional drawing for each of the
12 observables at each point, in the indicated units. Materialised
against conventional must also pass. Use the existing
[physical gates](../circuit-verification.md) without retuning.

Across all 15 linear positions the maximum differences from the same-mesh
materialised solve were 6.47e-13 Wb/m in A, 3.00e-10 T in B, 4.12e-5 A/m
in H, 6.16e-12 Wb-turn in linkage, 1.59e-8 N in force and 2.62e-10 Nm
in torque. The retained systems had 6,120 rows on the base ring and
10,854 on the refined ring. The maximum retained residual was 3.67e-12.

The separately meshed linear drawing gave a 4.393 mT local B change
on reversal. The materialised and recovered results gave 4.311 mT.
The error of 0.0818 mT stayed below 0.232 mT. The ordinary nonlinear
control gave 3.318 and 3.249 mT, an error of 0.0697 mT against 0.200 mT.
The largest fraction of a redraw gate used was 74.4% for linear and
76.2% for nonlinear, both for loaded rotor force. Retain that independent
check. Agreement on one mesh alone would miss this discretisation effect.

The full-pitch cases passed the phase cycle, period, EMF, single-phase
and unbalanced checks. The phases gave −0.00127, 19.511 and −19.512 V
per rad/s in the linear test. Only the nonlinear control qualifies
saturation at 5 A. Both paths test the reversed drive at 12.5°.

## Reproduce

The non-extended suites passed all enabled tests. Tangle ran 110 each
with legacy and PETSc. Triangle with PETSc disabled ran 108. Each build
has five previously disabled tests.

Use the [I1 Release build](i1.md#reproduce), cfemm tree
`925fa2319fc6e132890eb17ec528b3a67ece40f1`, GCC 14.2, pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b` and complex PETSc 3.22.5.
The shared Xeon Platinum 8573C VM has a four-CPU quota. Tests and builds
overlapped. These are single qualification runs with variable wall times.
The original nonlinear independent and electrical controls started on
the first L6 solver build, before the residual helper cleanup and the
new linear harness modes. They ran the unchanged nonlinear equations.
The original balanced case, ordinary suites and recovered electrical
case used the tree above. The first linear redraw attempt stopped at
setup because the separate drawing defines the same steel twice.
Tree `58655b197e98ef8c6c9d682b1565bdfc3392e193` validates and updates
both records. The corrected independent test, balanced linear run and
a repeat of the sector machine test used this change. Solver and
benchmark sources are identical between the two trees. The controls use the pinned data in `mfemm/testing/radial_machine/data`.

| File | SHA-256 |
|---|---|
| radial_machine_tiled.json | `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08` |
| radial_machine_sliding_full.fem | `8e1b9ace13d38c3600ec1527cc5eaafd96c123af7dc399a19fa4c986118c1cd3` |
| CTest-prepared redraw | `fec45974bfa8e5ddbecf49d4384f912df051eaf07fbae25c434feccfa9f97b15` |

Run these commands from the checkout root with the dependencies above.
The PETSc sector test uses the ordinary backend with the CTest precision
options. The two nonlinear circuit jobs use template ordering with GAMG.
The nonlinear independent test keeps its G5.8 settings. Each linear
full-ring test explicitly selects packed legacy PCG and template ordering.
Use one rank and one BLAS thread. The original CTests and the L6 CTests
are separate jobs with at most two running concurrently.

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build -j2
mkdir -p results
for b in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$b ctest --test-dir build -LE extended-machine \
    --no-tests=error -V > "results/$b.log" 2>&1
done
export XFEMM_SOLVER_BACKEND=petsc
for t in native_machine_g5_8_independent_full circuit_full_electrical circuit_full_balanced \
         native_recovery_independent native_recovery_electrical native_recovery_balanced; do
  /usr/bin/time -o "results/$t.time" -f '%e %M' timeout --kill-after=30s 70m \
    ctest --test-dir build --no-tests=error -R "^$t$" -V > "results/$t.log" 2>&1
  read -r seconds kib < "results/$t.time"
  test "$kib" -lt 5242880
done
```

Generate `results/anti.json` with the [L5 fixture recipe](native-retained.md#reproduce).
Run both direct comparisons with the same tight precision as the sector
CTest. Each output prefix also writes the direct linear algebra capture.

```bash
export XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed
for extent in anti ring; do
  model=mfemm/testing/radial_machine/data/radial_machine_tiled.json
  if [ "$extent" = anti ]; then model=results/anti.json; fi
  for policy in keep refactor; do
    out=results/$extent-$policy
    /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
      cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
      --tiled "$model" --linear-experiment "$out" --verify-recovery "$policy" \
      --tight-precision > "$out.log" 2>&1
    read -r seconds kib < "$out.time"
    test "$kib" -lt 5242880
  done
done
```

Read `linear_experiment`, `retained_check` and `recovery_check` records for the direct comparison, `L6 position`
and `G5.5 full` for physical results and `G5.8 path=native` for redraw
errors and limits. `C6 phase` records report voltage, linkage and EMF.
