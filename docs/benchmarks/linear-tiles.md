# Offline linear tile prototype

The [L1 survey](l1.md) suggested individual tiles and groups of three stator
slots. This experiment tests both on the **actual constrained native
equations**. It uses sparse interior backsolves and compares full field
recovery with both the originating native solve and an independent full
sparse factorisation. It is a benchmark only. Ordinary xfemm sessions do
not load Python, build partitions or use Schur complements.

**Stator triples merit a position sweep.** On the full ring, updating and
solving at one new angle took 0.30–0.31 s with stator triples, 0.41–0.43 s
with individual tiles and 1.36–1.63 s with full sparse refactorisation.
Initial condensation cost more. When only currents changed, the existing
full sparse factor gave the quickest solve. These are offline algebra
timings, with no production speedup claim.

[All 36 measurements](linear-tiles.csv) · [Coordinate and partition contracts](../instanced-mesh-identities.md#coordinate-snapshots-and-element-ownership)

## Reproduce

Use the [I1 Release build](i1.md#reproduce) on this revision with the same
Tangle pin, complex PETSc 3.22.5, Python 3.12.14, NumPy 2.5.5 and SciPy 1.18.1.
Run the following Bash commands from the repository root. Allow about
0.5 GiB for the two sets of text captures. The original fixture stays intact.

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p results/{packed,petsc}
python3 - <<'PY'
import json
from pathlib import Path
model = json.loads(Path("mfemm/testing/radial_machine/data/radial_machine_tiled.json").read_bytes())
model["problem"]["precision"] = 1e-12
Path("results/packed/machine.json").write_text(json.dumps(model))
PY
python3 -B docs/benchmarks/test_l1.py
python3 -B docs/benchmarks/test_linear_tiles.py
for extent in sector ring; do
  divisor=1
  if [ "$extent" = sector ]; then divisor=6; fi
  common=(cfemm/bin/instanced_solver_benchmark --method native --template-ordering --instance-divisor "$divisor")
  XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed \
    "${common[@]}" --tiled results/packed/machine.json --linear-experiment "results/packed/$extent"
  XFEMM_SOLVER_BACKEND=petsc PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_converged_reason" \
    "${common[@]}" --multigrid --linear-experiment "results/petsc/$extent"
done
for b in packed petsc; do
  /usr/bin/time -f '%e %M' taskset -c 4 python3 -B docs/benchmarks/linear_tiles.py \
    "results/$b/sector" "results/$b/ring" --csv "results/$b.csv"
done
```

The Tangle full-ring mesh export matches the [L1 SHA-256](l1.md#reproduction-and-scope)
for both runs. The precision-adjusted JSON has SHA-256
`fe0d5a05117a71c838a5fb4cceb1693ae2473574530984e1cfe801865b06c9e0`.
The CTest `instanced_linear_capture` exercises the sector exporter at
fixture settings. The optional Python comparisons require the more accurate
reference runs above.

## What is measured

* At the original concentric placement, retain the permanent magnets,
  prescribed rows, winding and AGE. Use the fixture's constant relative
  permeability of 1,777 for 1117 Steel by clearing its B-H curve in memory.
  Sample zero current, (1.25, −0.625, −0.625) A, then the same drive with
  the inner AGE at 5.25° mechanical. The first two points use 0°. This is
  a linear problem. No conclusion about nonlinear factor reuse follows.
* The benchmark writes the original L1 incidence, two validated I5 range
  plans and three upper-triangle systems. A logical-to-solver permutation
  associates each node with the captured RHS, scaled unknown and physical
  potential. This preserves separate endpoints of the sector cut. The
  exporter checks that each drive uses one native assembly, one shared
  view and ordering, and no expanded mesh. Each captured matrix already
  includes boundary conditions and coupling.
* [The Python experiment](linear_tiles.py) uses the L1 ownership rule.
  Reserve every possible AGE node, shared corner, fixed value and signed
  pair endpoint. Reject any direct coupling between distinct interiors.
  Determine each trace from the actual interior-to-retained coefficients.
  This includes additional support created by applying constraints.
* Factor Kii separately per domain using SuperLU with symmetric ordering
  and MMD on Aᵀ+A. Reject singular blocks, asymmetric systems, unexpected
  row pivoting or nonpositive pivots. Form the explicit Schur update in
  panels of at most 32 RHS columns and add each to the global Kbb once.
  Reduce each RHS, solve the retained system and backsolve all interiors.
  There is no dense recovery matrix, cross-instance numeric sharing or
  field symmetry assumption.
* The second capture must change the RHS and leave the entire sparse
  operator equal. For the third, verify that every changed entry has both
  indices retained before adding the difference to the Schur matrix and
  refactoring the interface. A rejected update leaves the previous factors
  usable. The full SuperLU control reuses its factor for the load change
  and refactors after the angle change.
* Check the reconstructed residual against the original full equations.
  Require a relative two-norm below 1e-9 and maximum absolute potential
  difference below 1e-9 Wb/m against full LU. Compare nodal A in the fixed
  gauge and the vector B error over **every triangle** against xfemm with
  the existing absolute-plus-relative limits for A (1e-7, 1e-7) and B
  (1e-6, 1e-5). The G5 tests remain independent acceptance gates.

## Reference precision

An initial sector trial with the fixture's default 1e-8 packed precision
failed the A comparison. At zero current its full relative residual was
1.39e-8 and the maximum difference from full LU was 1.78e-6 Wb/m. The
individual-tile result differed from full LU by 3.14e-13 Wb/m with a
9.34e-14 relative residual. The recorded runs tighten the reference solver
settings only. No production default or field acceptance limit changed.

## Measurements

The table uses the packed capture on a Xeon Platinum 8573C VM. The second
capture comes from PETSc CG/GAMG. **Every row times SciPy SuperLU** on the
captured equations. Setup includes partition classification, local
factorisation, explicit interface formation and retained factorisation
where applicable. Solve includes reduction and full recovery. Angle time
adds the matrix change check and refactorisation to the solve. Assembly,
capture, file input and field checks are excluded. CPU 4, one numerical
thread, after regression jobs finished. Each setup is one sample and each
solve is the median of seven calls on the same RHS. The CSV records zero
setup when the drive reuses an existing factor.

| Extent | Partition | Retained | Initial setup s | Initial solve s | Load solve s | Angle update + solve s |
|---|---|---:|---:|---:|---:|---:|
| 60° | Full | 40,329 | 0.120 | 0.0031 | 0.0030 | 0.205 |
| 60° | Individual tiles | 1,198 | 0.634 | 0.0065 | 0.0068 | 0.101 |
| 60° | Stator triples | 762 | 0.735 | 0.0060 | 0.0063 | 0.033 |
| 360° | Full | 240,906 | 1.602 | 0.0399 | 0.0268 | 1.629 |
| 360° | Individual tiles | 6,120 | 3.349 | 0.0496 | 0.0499 | 0.414 |
| 360° | Stator triples | 3,504 | 4.348 | 0.0554 | 0.0489 | 0.297 |

For the full ring the two condensed systems had 1,951,212 and 1,134,852
stored entries at zero angle. Both gained 4,464 entries at 5.25°. The
base patterns are smaller than L1's dense-trace estimates because
constrained rows and sparse coupling restrict the actual trace. Across
all 24 condensed cases, maximum relative residual was 9.77e-14 or less.
Maximum absolute A error against full LU was 3.14e-13 Wb/m or less. Against
the corresponding native solutions the maxima were 7.02e-13 Wb/m and
4.39e-10 T. Both processes include reading both meshes in sequence,
storing full matrices for comparison and building sparse factors and
panels. Peak RSS was 997,452 KiB for the packed capture and 973,160 KiB
for PETSc. Neither number is incremental factor storage.

## Decision

Keep individual tiles as a control. Test stator triples first for a
multi-angle sweep with linear materials, where each new position changes
only the AGE. Measure cumulative cost including setup and compare with
full sparse reuse, native packed and GAMG at matched accuracy. No measured
break-even follows from one change. A load-only workload already has an
effective control in the full sparse factor. Wider interfaces, Newton
updates and moving air could erase the advantage of cheaper interface
updates.

This experiment starts after ordinary constrained assembly. It cannot
establish correctness of local element scatter, predicted cache eligibility
before assembly or recovered circuit and stress outputs through FPProc.
Keep I4, I6, I7 and L2–L9 open. The unchanged nonlinear controls and the
independent physical reference remain necessary for eventual qualification.
