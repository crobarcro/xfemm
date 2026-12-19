# Native local assembly verification

[All machine comparisons](native-blocks.csv) · [Classifier](../instanced-mesh-condensation.md#l2-native-classification) · [I7 diagnostics](../instanced-mesh-identities.md#i7-session-diagnostics)

**All 24 comparisons passed.** Reassembling the blocks changed a matrix
entry by at most 8.89e-16 in solver units. Every constrained load matched
exactly. The ordinary direct-insertion captures also matched the earlier
[zero-current](linear-tiles.md) and [loaded and moved](linear-sweep.md)
captures byte for byte on both backends and both extents.

| Backend | Extent | Maximum ΔA (Wb/m) | Maximum relative residual | Process s | Peak KiB |
|---|---|---:|---:|---:|---:|
| Packed PCG | Ring | 4.54e-14 | 2.01e-12 | 137.14 | 332,508 |
| PETSc CG/GAMG | Ring | 9.48e-14 | 1.85e-12 | 241.46 | 624,048 |
| Packed PCG | Sector | 1.04e-13 | 1.61e-12 | 9.91 | 73,668 |
| PETSc CG/GAMG | Sector | 5.29e-13 | 1.06e-12 | 20.01 | 102,240 |

Each process ran three ordinary and six verification solves on the shared
Xeon Platinum 8573C VM while other jobs ran. Time and peak resident memory
include meshing, captures, matrix comparisons and output. These resource
checks give no estimate of the speedup from a reduced solve.

## What this checks

The [offline sweep](linear-sweep.md) takes an already assembled matrix.
L3 checks the earlier step, assembling individual triangle equations in
domain order and reconstructing the original full system **without
eliminating any rows**. The diagnostic uses the same native solver,
element evaluator, circuit integrals and constraints as direct insertion.

For each point solve normally, then repeat with stator triples and individual
tiles. Use the existing G5.2 matrix, load and residual comparator and G5.1
nodal comparison. Check every logical triangle entered one local block,
the expected retained count and use of a single ordering and view. Require
one assembly per solve and no expanded mesh. `max_K` is the largest absolute
difference in solver units after the standard numerical sparsity filter.
`max_rhs` compares the complete constrained loads. `max_A` uses Wb/m in
the original gauge. `residual` is the relative full-system residual after
the local scatter solve.

| Extent | Partition | Domains | Retained | Kii | Kib | Kbb |
|---|---|---:|---:|---:|---:|---:|
| Ring | Stator triples | 18 | 3,504 | 942,660 | 10,590 | 10,500 |
| Ring | Tiles | 42 | 6,120 | 926,892 | 21,078 | 21,036 |
| Sector | Stator triples | 3 | 762 | 157,110 | 1,765 | 1,750 |
| Sector | Tiles | 7 | 1,198 | 154,482 | 3,513 | 3,506 |

Kii and Kbb count structural upper entries, including diagonals. Kib counts
the whole rectangular coupling. These are sums over domains before global
constraints, including structural zeros and separate copies of shared
trace entries. They exclude global AGE terms. The partition changes which
rows are private, so the smaller retained system for triples comes with
more interior entries. Factor fill and recovery costs require separate
measurements.

## Reproduce

Use the [I1 Release build](i1.md#reproduce) on cfemm tree
`ee84500833148c7f42bed41caf37f05dc9308281` with the same pinned Tangle,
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
      --linear-experiment "$out" --verify-local >"$out.log" 2>&1
    read -r seconds kib < "$out.time"
    test "$kib" -lt 5242880
    test "$(grep -c '^local_check ' "$out.log")" -eq 6
  done
done
python3 - results >native-blocks.csv <<'PY'
import csv
from pathlib import Path
import sys

root = Path(sys.argv[1])
rows = []
for backend in ("packed", "petsc"):
    for extent in ("sector", "ring"):
        log = root / backend / (extent + ".log")
        cases = [dict(item.split("=") for item in line.split()[1:])
                 for line in log.read_text().splitlines() if line.startswith("local_check ")]
        assert len(cases) == 6
        assert {(case["partition"], case["current_A"], case["inner_deg"]) for case in cases} == {
            (part, current, angle) for part in ("tiles", "triples")
            for current, angle in (("0", "0"), ("1.25", "0"), ("1.25", "5.25"))}
        rows.extend(dict(backend=backend, extent=extent, **case) for case in cases)
writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), lineterminator="\n")
writer.writeheader()
writer.writerows(rows)
PY
```

The separate CTest `instanced_linear_scatter` uses the sector at fixture
precision with H1 and H2 enabled. The small `native_static2d` cases
also compare reconstructed systems and A/B/H with the independent
materialised solver. They cover all four H1/H2 settings, fixed nonzero A,
mixed boundary terms, signed pairs, explicit global ownership, an empty
interior and a welded current. These checks do not qualify a reduced solve
or recovered post-processing outputs.

## Ordinary regression controls

The Tangle Release build passed all 104 enabled ordinary CTests with
each runtime backend. Triangle with PETSc off passed all 102 enabled
tests. Each configuration had five disabled checks. The separate packed
G5.7 asymmetric ring passed in 324.40 s at 1,061,992 KiB peak RSS. Its
maximum B discrepancy was 1.11e-11 T and the native mesh stayed at
2,255,902 bytes. This nonlinear test uses ordinary insertion. The
independent G5.8 redraw and extended circuit runs belong to the earlier
[I1 controls](i1.md#reproduce) and were not repeated for L3.

```bash
for b in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$b ctest --test-dir build -j2 -LE extended-machine --output-on-failure
done
XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed \
  /usr/bin/time -f '%e %M' -o asym.time timeout --kill-after=30s 70m \
  ctest --test-dir build --no-tests=error -R '^native_machine_g5_7_full_asymmetry$' -V
read -r seconds kib < asym.time
test "$kib" -lt 5242880
```

Build Triangle in a separate checkout with
`-DXFEMM_MESHER_BACKEND=Triangle -DXFEMM_USE_PETSc=OFF` and the same
Tangle pin. Run the ordinary legacy command there. Separate checkouts
avoid overwriting the shared source-tree executables.
