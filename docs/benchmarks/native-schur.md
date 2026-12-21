# L4 | Local Schur matrices on the linear machine

[Machine-readable results](native-schur.csv) · [Algebra](../instanced-mesh-condensation.md#local-elimination) · [Native assembly control](native-blocks.md)

**All 24 comparisons passed** across 420 local blocks. The largest
normalised discrepancy was 6.62e-14 using the ordinary native field and
1.07e-15 using prescribed test traces. Full-ring stator triples need
6.12 MB for local Schur triangles versus 10.63 MB for individual tiles.
Their private factors are larger and took longer to construct.

The full scatter checks matched the constrained RHS exactly. The maximum
matrix difference was 8.88e-16 in solver units, the largest difference in
A was 5.29e-13 Wb/m and the maximum relative residual was 2.01e-12.
The ordinary captures, mesh and ownership files matched the L3 files byte
for byte. The loaded and moved captures also matched points 0 and 2
of the [existing sweep](linear-sweep.md) on both backends and extents.
These are the two common positions at that drive. The other 15 positions
were outside this three-point test.

## Analytical checks first

The [small CTest](../../cfemm/fsolver/test/native_local_schur_test.cpp)
starts with the [two-domain problem](../instanced-mesh-condensation.md#two-domain-regression).
Both Schur coefficients are 3/2. The excited domain contributes 1 to the
reduced load and the other contributes 0. The shared value is 1/3. The
private values 7/6 and 1/6 swap with the excitation. Prescribing the shared
value as 1 gives 3/2 and 1/2 with a net reaction of 2. Each case checks
the original equations.

A three-row interior with a higher-degree first row forces a permutation.
A three-row trace checks both halves of S and a nonzero retained load
at panel widths 1, 2 and 32. A cycle checks sparse fill. Additional cases
cover an empty interior, an empty trace, and a disconnected singular or
indefinite component. The latter must fail with the domain, component and
gauge diagnostic.

## What the machine comparison tests

The benchmark runs an ordinary native control, then L3 assembly with
stator triples and individual tiles. The optional `--verify-schur`
observer factors and checks each actual local block before scattering
its original rows. It leaves prescribed values, point sources, signed
pairs and the AGE to the ordinary global code. All field comparisons
within a domain use internal solver units and the template permutation.

For each domain compare $Kx-f$ with $[0, Sz-g]^T$ where $z$ is the
retained part of $x$. An isolated domain typically has nonzero interface
reactions. Divide the largest absolute discrepancy by
$\max(10^{-30},\lVert |K||x|+|f|\rVert_\infty)$ over that domain.
Report the maximum across domains.

* `control_error` uses the field from direct insertion, including its
  original private values. The limit is 1e-6 to allow for iterative
  solver error at ordinary fixture precision.
* `probe_error` uses a zero trace to isolate g and then
  $z_j=\sin(1.7(1+\mathrm{logicalID}_j))$ to exercise additional modes.
  Form the private load directly from the original sparse rows, solve
  once for each probe and substitute into every original row. The limit
  is 1e-10. The exact analytical controls separately check the factor.
* The [L3 acceptance checks](native-blocks.md#what-this-checks) run on
  every comparison. The sector CTest `instanced_linear_scatter` also
  exercises this path at ordinary fixture precision with H1 and H2 on.

## Storage and work

| Extent | Plan | Domains | Retained | Factor entries | Packed S bytes | Largest panel bytes |
|---|---|---:|---:|---:|---:|---:|
| Sector | Triples | 3 | 762 | 722,120 | 1,020,600 | 4,616,192 |
| Sector | Tiles | 7 | 1,198 | 609,732 | 1,772,280 | 1,520,128 |
| Ring | Triples | 18 | 3,504 | 4,332,720 | 6,123,600 | 4,616,192 |
| Ring | Tiles | 42 | 6,120 | 3,658,392 | 10,633,680 | 1,520,128 |

Counts sum entries of the strict lower triangle and diagonal of the
sparse LDLᵀ factors, including fill, before any sharing. S uses one packed
triangle per domain, including repeated interface rows. Its total size
matches [L1](l1.csv) for both ring partitions. L1 used a different
ordering and a unit-coefficient operator to estimate fill. Here the
factors contain 10.2% more entries for triples and 7.0% more for tiles
than those estimates. The last column counts the largest temporary
32-column solve panel. It excludes the sparse graph, factor and RHS.

The times below are medians [range] over six checks per partition
(three operating points on each of two backends). Errors are maxima.

| Extent | Plan | Factor s | Form S and g s | Probe error | Control error |
|---|---|---:|---:|---:|---:|
| Sector | Triples | 3.50 [2.82–4.15] | 0.39 [0.23–0.44] | 6.44e-16 | 1.21e-14 |
| Sector | Tiles | 1.91 [1.58–2.39] | 0.25 [0.20–0.32] | 8.05e-16 | 1.82e-14 |
| Ring | Triples | 23.40 [19.37–28.32] | 2.49 [1.76–3.10] | 8.40e-16 | 2.20e-14 |
| Ring | Tiles | 11.77 [8.05–15.54] | 1.40 [0.92–2.23] | 1.07e-15 | 6.62e-14 |

The production backends supply the full-field controls. Both use the
same portable reference implementation for the diagnostic. `factor_s`
includes constructing the sparse graph, exact minimum-degree ordering
and numerical elimination. `form_s` is the remainder of construction,
including extraction, the private load solve, coupling solves and packed
updates. Both are wall seconds summed over domains. They exclude action
checks and ordinary scatter. They are nested in assembly time.

| Backend | Extent | Process s | Peak RSS KiB |
|---|---|---:|---:|
| Packed PCG | Sector | 36.63 | 76,788 |
| PETSc CG/GAMG | Sector | 45.04 | 112,524 |
| Packed PCG | Ring | 344.62 | 332,792 |
| PETSc CG/GAMG | Ring | 419.07 | 638,840 |

Each process includes three controls and six verification solves,
meshing, snapshots and file I/O. Measurements ran alongside other jobs
on a shared Xeon Platinum 8573C. Each observer releases its factor and
Schur block before the next domain. These peaks do not size a solver
that keeps every factor for recovery. No global retained solve, recovery
timing, numerical reuse or new break-even measurement is included.

## Decision for L5

Start with stator triples and keep individual tiles as a control. In the
ring, triples save 42.7% of the retained rows and 42.4% of packed storage
but add 18.4% more factor entries and roughly triple the largest panel.
For the reference implementation, sparse elimination dominates formation.
Profile ordering and numerical updates separately before selecting a
production factor library. The [offline sweep](linear-sweep.md) used a
different sparse solver and amortised factorisation across positions.
Its crossover cannot be transferred to this diagnostic.

Compare small retained equations first, including signed constraints and a
nonzero prescribed value. Then check both machine partitions with global
elements, canonical point sources and AGE inserted once. Keep the ordinary
full solve as the published field until L6 validates recovery and units.

## Reproduce

Use the [I1 Release build](i1.md#reproduce) on cfemm tree
`9af6203354ab2e4973180da3d0c44f86aee4e876` with the same pinned Tangle,
complex PETSc 3.22.5, GCC 14.2 and one MPI rank. Use the
[linear experiment](linear-tiles.md#reproduce) precision-adjusted checked-in
fixture (SHA-256 `fe0d5a05117a71c838a5fb4cceb1693ae2473574530984e1cfe801865b06c9e0`).
No RNFoundry installation is needed. Run in Bash from the repository root.
Capture ordinary systems at zero current and (1.25, −0.625, −0.625) A,
then move the inner AGE from 0° to 5.25° mechanical at the same drive.
The rotor geometry is concentric. The benchmark clears the steel B-H curve
in memory. H1, H2, H3 and warm starts are off here.

```bash
set -eu
ctest --test-dir build --no-tests=error --output-on-failure -R '^native_local_schur$'

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p results/{packed,petsc}
python3 - <<'PY'
import json
from pathlib import Path
model = json.loads(Path("mfemm/testing/radial_machine/data/radial_machine_tiled.json").read_bytes())
model["problem"]["precision"] = 1e-12
Path("results/machine.json").write_text(json.dumps(model))
PY
for backend in packed petsc; do
  extra=()
  if [ "$backend" = packed ]; then
    export XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed
  else
    export XFEMM_SOLVER_BACKEND=petsc
    export PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_converged_reason"
    extra=(--multigrid)
  fi
  for extent in sector ring; do
    divisor=1
    if [ "$extent" = sector ]; then divisor=6; fi
    out=results/$backend/$extent
    /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
      cfemm/bin/instanced_solver_benchmark --method native --template-ordering "${extra[@]}" \
      --tiled results/machine.json --instance-divisor "$divisor" \
      --linear-experiment "$out" --verify-schur >"$out.log" 2>&1
    read -r seconds kib < "$out.time"
    test "$kib" -lt 5242880
    test "$(grep -c '^schur_check ' "$out.log")" -eq 6
  done
done
python3 - results >native-schur.csv <<'PY'
import csv
from pathlib import Path
import sys

rows = []
for backend in ("packed", "petsc"):
    for extent in ("sector", "ring"):
        prefix = Path(sys.argv[1]) / backend / extent
        lines = prefix.with_suffix(".log").read_text().splitlines()
        def records(tag):
            return [dict(item.split("=") for item in line.split()[1:])
                    for line in lines if line.startswith(tag + " ")]
        local, schur = records("local_check"), records("schur_check")
        assert len(local) == len(schur) == 6
        assert {(r["partition"], r["current_A"], r["inner_deg"]) for r in schur} == {
            (p, a, d) for p in ("tiles", "triples")
            for a, d in (("0", "0"), ("1.25", "0"), ("1.25", "5.25"))}
        for l, s in zip(local, schur):
            assert all(l[k] == s[k] for k in l.keys() & s.keys())
            s.update(l)
            rows.append(dict(backend=backend, extent=extent, **s))
writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), lineterminator="\n")
writer.writeheader()
writer.writerows(rows)
PY
```

To repeat the historical file checks, keep the L3 and sweep outputs
under separate roots and set `l3` and `sweep` to those directories.
Each contains `packed` and `petsc` subdirectories.

```bash
for b in packed petsc; do
  for e in sector ring; do
    for x in mesh owners zero loaded moved; do
      cmp "$l3/$b/$e.$x" "results/$b/$e.$x"
    done
    cmp "$sweep/$b/$e.step0" "results/$b/$e.loaded"
    cmp "$sweep/$b/$e.step2" "results/$b/$e.moved"
  done
done
```
