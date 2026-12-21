# L5 | Native retained systems

[Measurements](native-retained.csv) · [Implementation](../instanced-mesh-condensation.md#l5-retained-solve) · [Local Schur checks](native-schur.md)

**All 40 retained solves passed.** Across 600 local eliminations the
largest difference from the direct native field on retained nodes was
9.71e-13 Wb/m. The maximum true retained residual was 2.26e-12. Grouping
stator tiles in threes reduced the global dimension and retained solve
time. Forming the larger local blocks cost more. Keep both partitions
for L6.

## Scope

The opt-in benchmark `--linear-experiment PREFIX --verify-retained` first
solves by direct insertion. For each partition it then assembles and solves
the retained equations alongside the L3 full scatter control. A full-system
capture supplies an independent comparison in template solver order.
No reference field, global matrix or fitted load enters the retained solve.
The session still publishes the ordinary full field. This test does not
recover private rows or qualify condensed post-processing.

* The checked-in radial machine uses 12 poles and 36 slots. Remove the steel
  B-H curve in memory, retaining the initial permeability, magnetisation
  and signed winding. Use cold solves with H1, H2 and H3 off. The separate
  `instanced_linear_retained` CTest uses H1 and H2 with tight precision.
* Use a 60° sector with periodic cuts, then test the same mesh with
  antiperiodic cuts and AGE. The latter exercises sign handling and
  endpoint support. It does not represent the physical periodicity of
  the 12-pole machine. Each sector has 40,329 field rows and 178 signed
  pairs. No ordinary periodic pair is present on the 240,906-row ring.
* At zero angle solve with zero current, then (1.25, −0.625, −0.625) A.
  Move the inner AGE to 5.25° mechanical at the same drive. Keep the
  outer angle at zero. In the ring, put both sides of slot 0 on a separate
  series circuit following phase 1. At the fourth point reverse only that
  current to −1.25 A without moving the AGE. Slot 6 stays on phase 1.
  The CSV `current_A` is phase 1 throughout.

## Acceptance

First run the exact [two-domain](../instanced-mesh-condensation.md#two-domain-regression)
and [constrained](../../cfemm/fsolver/test/native_retained_system_test.cpp)
examples. The latter gives endpoint values (1, 1) for a periodic pair and
(−0.4, 0.4) for an antiperiodic pair in ascending solver order. It exercises
a directly coupled pair with an adjacent prescribed value of 2. The small
native cases cover uncondensed triangles, mixed edges, a point source on
a weld and both signs on a sector with private DOFs.

For each machine comparison require convergence of the requested backend
and a true retained residual $\lVert K_r z-g_r\rVert_2 / \lVert g_r\rVert_2$
at most 1e-5. Use the absolute norm for zero load. Compare every retained
value in Wb/m against the direct control with the G5.1 absolute and relative
tolerances of 1e-7, using the maximum reference magnitude on the retained
set. The benchmark converts internal potentials by $4\pi\,10^{-5}$.
The reported `max_A` is the maximum absolute difference, without a gauge
offset. The `scatter_` columns cover the separate L3 full scatter checks.

| Model | Partition | Retained rows | Upper nonzeros, 0° → 5.25° | Max residual | Max ΔA (Wb/m) |
|---|---|---:|---:|---:|---:|
| Periodic | Triples | 762 | 127,723 → 128,100 | 1.92e-12 | 9.71e-13 |
| Periodic | Tiles | 1,198 | 211,013 → 211,390 | 2.00e-12 | 7.61e-13 |
| Antiperiodic | Triples | 762 | 127,723 → 128,100 | 1.29e-12 | 5.13e-14 |
| Antiperiodic | Tiles | 1,198 | 211,013 → 211,390 | 2.03e-12 | 5.09e-14 |
| Ring | Triples | 3,504 | 569,178 → 571,410 | 2.26e-12 | 3.71e-13 |
| Ring | Tiles | 6,120 | 978,666 → 980,898 | 1.95e-12 | 3.67e-13 |

Maxima include both backends and every drive. Reversing slot 0 changed
the direct potential by up to 8.47789e-4 Wb/m on both backends. The two
maxima agreed within 2.73e-14 Wb/m. Compare that response with the ring
errors above. No field symmetry tied the reversed winding to its peers.

The full scatter matched the direct constrained RHS exactly. The largest
matrix change was 8.88e-16 and the largest full-field difference was
5.29e-13 Wb/m. The periodic sector and ring direct captures for the three
common drives, mesh and ownership files matched [L4](native-schur.md)
byte for byte on both backends, including after separating slot 0.

### Why use tight precision?

At the original fixture precision of 1e-8 the first legacy sector CTest
with H1 and H2 failed the zero-current triples comparison. The discrepancy
was 1.77624e-6 Wb/m against an allowed 1.00928e-7 Wb/m. The true reduced
residual of 2.06e-8 alone did not detect this. Comparing the direct control
against the tight direct capture gave a maximum difference of 1.77622e-6
Wb/m. As in G5.7, the CTest now requests `--tight-precision` (1e-12)
and sets the PETSc relative tolerance to 1e-12. Neither the comparison
limits nor production defaults change. To reproduce the original failure
with the legacy backend, omit `--tight-precision` from the CTest command
and use the original checked-in fixture.

## Observed work

| Backend | Model | Partition | Iterations | Schur s | Assembly s | Solve s |
|---|---|---|---:|---:|---:|---:|
| Packed PCG | Periodic | Triples | 70 | 5.24 | 0.48 | 0.13 |
| Packed PCG | Periodic | Tiles | 80–81 | 3.01 | 0.42 | 0.27 |
| Packed PCG | Antiperiodic | Triples | 53–56 | 9.46 | 0.56 | 0.15 |
| Packed PCG | Antiperiodic | Tiles | 58–62 | 4.73 | 0.88 | 0.23 |
| Packed PCG | Ring | Triples | 172–173 | 31.08 | 1.05 | 1.13 |
| Packed PCG | Ring | Tiles | 195–196 | 15.62 | 1.84 | 2.48 |
| PETSc CG/GAMG | Periodic | Triples | 56–58 | 4.50 | 0.21 | 1.31 |
| PETSc CG/GAMG | Periodic | Tiles | 69–70 | 2.36 | 0.25 | 2.26 |
| PETSc CG/GAMG | Antiperiodic | Triples | 48 | 3.83 | 0.18 | 0.82 |
| PETSc CG/GAMG | Antiperiodic | Tiles | 60–61 | 3.03 | 0.34 | 2.57 |
| PETSc CG/GAMG | Ring | Triples | 173–179 | 28.60 | 0.31 | 14.03 |
| PETSc CG/GAMG | Ring | Tiles | 179–186 | 20.85 | 0.51 | 25.71 |

Times are medians over the three sector or four ring points for each
backend and partition. The CSV records every point. `upper_nnz` counts
nonzero upper entries after constraints, including the diagonal.
`iterations` counts retained Krylov iterations. Timers measure wall seconds.

* `schur_s` sums local factorisation, explicit Schur formation and insertion
  into retained rows. It excludes the element evaluation and L3 assembly.
* `assembly_s` covers final row coalescing, signed adjacency, backend
  allocation, insertion and constraints. The earlier collection of AGE,
  global elements and point data is outside this timer.
* `solve_s` covers the retained backend solve, including its setup work.
  Residual and reference comparisons are outside this timer.

| Backend | Model | Process s | Peak KiB |
|---|---|---:|---:|
| Packed PCG | Periodic | 77.99 | 81,056 |
| Packed PCG | Antiperiodic | 73.88 | 80,964 |
| Packed PCG | Ring | 561.67 | 343,708 |
| PETSc CG/GAMG | Periodic | 62.99 | 122,988 |
| PETSc CG/GAMG | Antiperiodic | 64.85 | 115,888 |
| PETSc CG/GAMG | Ring | 958.59 | 621,472 |

Times and peak RSS cover each complete diagnostic process including
meshing, three ordinary solves per drive (one direct, two scatter),
two retained solves per drive, captures and output. The CSV repeats
these process values on each corresponding row. The shared host ran
regressions and builds concurrently. These observations cannot establish
production speedup or a break-even point. The [offline sweep](linear-sweep.md)
used a different factorisation and reused local operators.

## Next check

Start recovery on the exact two-domain case and signed sectors, then
compare tiles and triples on the independent ring. For each point sum
the three measured stages before taking the median. On the ring, tiles
took 19.93 s versus 33.55 s for triples under packed PCG. With PETSc
they took 43.64 s versus 43.14 s for triples. The PETSc tile range alone
was 40.00–70.14 s, so the difference in medians is inconclusive. A
smaller retained system alone is a poor guide to cold cost.

Measure keeping the private factors and sparse coupling rows versus
rebuilding them for recovery. Include that memory and time in the next
comparison. The observed nonzero counts vary with displacement despite
a constant retained set. Reserve the union of AGE support before trying
to reuse an interface graph. Check recovered residuals, field units,
FPProc and circuit outputs before considering any speed recommendation.

## Reproduce

Use the [I1 Release build](i1.md#reproduce) with cfemm tree
`477de8fdfac9778523b79cccaed052666b1c2684`, GCC 14.2,
Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b` and complex PETSc
3.22.5 on one MPI rank. That tree produced the measurements with
the precision-adjusted JSON. The follow-up CTest change in `9120936`
adds the precision switch and a more detailed failure message. The shared Xeon Platinum 8573C VM has four CPUs
of quota and a 16 GiB limit. Use Bash from the repository root. Each
benchmark process has a 70-minute timeout and a 5 GiB peak RSS check.
No RNFoundry installation is required.

| Fixture | SHA-256 |
|---|---|
| Checked-in JSON | `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08` |
| Precision-adjusted JSON | `fe0d5a05117a71c838a5fb4cceb1693ae2473574530984e1cfe801865b06c9e0` |
| Antiperiodic sector JSON | `d6aeb740f3f77984c67dbcd44a59cd5cb8190dd43cbfbe761718a4ec79fd9af0` |

```bash
set -eu
ctest --test-dir build --no-tests=error --output-on-failure \
  -R '^native_(local_schur|retained_system|static2d)$'
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p results/{packed,petsc}
python3 - <<'PY'
from pathlib import Path
import json

m = json.loads(Path("mfemm/testing/radial_machine/data/radial_machine_tiled.json").read_bytes())
m["problem"]["precision"] = 1e-12
Path("results/machine.json").write_text(json.dumps(m))
for tile in m["tiles"]:
    tile["repeat"]["count"] //= 6
    tile["repeat"]["closure"] = "antiperiodic"
for override in m["overrides"]:
    count = next(t["repeat"]["count"] for t in m["tiles"] if t["name"] == override["tile"])
    for key in ("circuit", "turnScale", "magDir"):
        if key in override:
            override[key] = override[key][:count]
for bc in m["boundaries"]:
    if bc["format"] in (4, 6):
        bc["type"] = "antiperiodic" if bc["format"] == 4 else "age-antiperiodic"
        bc["format"] += 1
Path("results/anti.json").write_text(json.dumps(m))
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
  for extent in sector anti ring; do
    divisor=1
    model=results/machine.json
    if [ "$extent" = sector ]; then divisor=6; fi
    if [ "$extent" = anti ]; then model=results/anti.json; fi
    out=results/$backend/$extent
    /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
      cfemm/bin/instanced_solver_benchmark --method native --template-ordering "${extra[@]}" \
      --tiled "$model" --instance-divisor "$divisor" \
      --linear-experiment "$out" --verify-retained >"$out.log" 2>&1
    read -r seconds kib < "$out.time"
    test "$kib" -lt 5242880
  done
done
python3 - results >native-retained.csv <<'PY'
import csv
from pathlib import Path
import sys

rows = []
for backend in ("packed", "petsc"):
    for extent in ("sector", "anti", "ring"):
        root = Path(sys.argv[1]) / backend
        lines = (root / (extent + ".log")).read_text().splitlines()
        elapsed, peak = (root / (extent + ".time")).read_text().split()
        assert int(peak) < 5 * 1024**2
        def records(tag):
            return [dict(item.split("=") for item in line.split()[1:])
                    for line in lines if line.startswith(tag + " ")]
        local = records("local_check")
        reduced = records("retained_check")
        drives = ["zero", "loaded", "moved"]
        delta = ""
        if extent == "ring":
            drives.append("reversed")
            delta = records("slot_reversal")[0]["max_delta_A"]
            assert float(delta) > 1.e-7
        assert len(local) == len(reduced) == 2 * len(drives)
        assert [(r["drive"], r["partition"]) for r in reduced] == [
            (d, p) for d in drives for p in ("triples", "tiles")]
        for r, full in zip(reduced, local):
            for key in ("partition", "nodes", "retained", "domains", "current_A", "inner_deg"):
                assert r[key] == full[key]
            rows.append(dict(backend=backend, extent=extent, **r,
                             scatter_residual=full["residual"], scatter_max_A=full["max_A"],
                             scatter_max_K=full["max_K"], scatter_max_rhs=full["max_rhs"],
                             reversal_delta_A=delta if r["drive"] == "reversed" else "",
                             process_s=elapsed, peak_KiB=peak))
writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), lineterminator="\n")
writer.writeheader()
writer.writerows(rows)
PY
```


To compare against saved L4 output under `$l4`, run the following checks
on the same toolchain.

```bash
for b in packed petsc; do
  for e in sector ring; do
    for x in mesh owners zero loaded moved; do
      cmp "$l4/$b/$e.$x" "results/$b/$e.$x"
    done
  done
done
```
