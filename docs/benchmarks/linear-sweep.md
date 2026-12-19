# Rotor sweep and linear condensation break-even

[Full-ring measurements](linear-sweep-ring.csv) · [Sector measurements](linear-sweep-sector.csv) · [Analysis script](linear_sweep.py)

**On the full ring, stator triples repaid setup by the sixth position
(16°) in all three runs.** Individual tiles needed up to seven positions.
At 17 positions the median for triples was 9.86 s versus 18.74 s for full
sparse refactorisation, a 47% reduction in algebra time. Peak process
memory rose by 45%. This is an offline linear result. Production speedup
remains unmeasured.

## Measured costs

Times in seconds include setup or update and one complete solve. First
and total are medians of three trajectories. Later is the median of the
48 individual moves. Brackets give the observed range. RSS is the largest
peak of the three runs.

| Machine | Method | Retained | First | Later | Total for 17 | Peak KiB |
|---|---|---:|---:|---:|---:|---:|
| Ring | Full LU | 240,906 | 1.225 | 1.073 | 18.740 [18.438, 19.162] | 454,816 |
| Ring | Tiles | 6,120 | 4.301 | 0.444 | 11.734 [10.337, 12.428] | 763,908 |
| Ring | Stator triples | 3,504 | 4.348 | 0.334 | 9.863 [9.733, 9.931] | 661,340 |
| Sector | Full LU | 40,329 | 0.138 | 0.117 | 2.043 [1.993, 2.262] | 106,060 |
| Sector | Tiles | 1,198 | 0.614 | 0.054 | 1.491 [1.480, 1.608] | 135,428 |
| Sector | Stator triples | 762 | 0.826 | 0.037 | 1.437 [1.431, 1.479] | 167,812 |

Each entry below is the first length where the candidate stayed ahead
through position 17. Position one includes the initial solve at zero.
The last column takes the latest crossover across the three repetitions.
These counts depend on the angle sequence and factorisation library.

| Machine | Candidate vs control | Run 1 | Run 2 | Run 3 | All runs by |
|---|---|---:|---:|---:|---:|
| Ring | Tiles vs full | 4 | 7 | 6 | 7 |
| Ring | Triples vs full | 5 | 6 | 5 | 6 |
| Ring | Triples vs tiles | 12 | 1 | 1 | 12 |
| Sector | Tiles vs full | 8 | 9 | 9 | 9 |
| Sector | Triples vs full | 8 | 10 | 10 | 10 |
| Sector | Triples vs tiles | 8 | 13 | 13 | 13 |

**Decision for L2–L6.** Test triples first for longer ring sweeps and keep
individual tiles as a control. Triples beat both alternatives from position
12 in every ring run. The sector has a smaller advantage and higher memory
cost than tiles. In the ring the median update fell from 1.042 s for full
LU to 0.278 s for triples, while the median solve including recovery grew
from 0.032 to 0.056 s. Load-only sweeps can reuse the full factor and
avoid the expensive update. Retest if moving air or saturation changes
interior blocks. L9 still needs both production controls, eligible warm
starts, implicit application, actual assembly and physical output checks.
Keep the production defaults.

## Experiment

Use the [linear tile model](linear-tiles.md#what-is-measured), including
the constant permeability of 1,777, permanent magnets and the original
signed winding. Hold (1.25, −0.625, −0.625) A fixed. Advance the inner AGE
from 0° to 60° mechanical in 4° steps, inserting 5.25° for a fractional
offset. The outer angle stays at zero. This spans one rotor repeat.
The ring has six independent rotor tiles and 36 stator tiles. The sector
has one and six with periodic cuts. Geometry stays concentric. These are
AGE parameter updates, separate from I4 physical placement changes.

Each position has a cold native field from packed PCG and one from PETSc
CG/GAMG. Both use template ordering, H1/H2 off, no template file cache
and no warm seed. The exporter checks one assembly per solve, one ordering,
one view, no topology imports and no materialisations. Before timing, require
the mesh, ownership, angle sequence, full constrained matrix and RHS to
match across backends. Validate the sparse result against both fields with
the [existing residual and field limits](linear-tiles.md#what-is-measured).
Every recovered triangle contributes to the maximum vector B error.

**Timing boundary.** Start from an assembled logical-order CSR matrix and
RHS. Use single-threaded SciPy SuperLU with the same symmetric ordering
and pivot checks in all methods. Count the first full factorisation or
classification, independent interior factors, explicit Schur construction
and retained factorisation. On every move either refactor the whole sparse
system or verify every changed entry is retained, add the difference and
refactor the retained matrix. Include one solve per position, including
load reduction and sparse backsolves for every interior. Stop after the
complete field is available. Exclude data conversion from text, file I/O,
correctness checks and post-processing. Full LU at every angle in the first
repetition supplies the fixed independent direct reference.

Each method runs in a fresh Linux process. Rotate the order through three
repetitions. Compare cumulative time from position one within each paired
repetition. A tie or later loss cancels an earlier lead. Peak RSS is the
process high-water mark in KiB through that row including the verification
arrays. The two capture columns are single measurements of native
`session.solve()` with diagnostic assembly capture, repeated for context
in corresponding rows. They include assembly, ran alongside regression jobs
and are excluded from the algebra comparison. The published algebra runs
used CPU 4 with no competing regression jobs. A preliminary ring run
overlapped the end of G5.7 by a few seconds. We repeated all three ring
trajectories for each method and excluded that preliminary set.

## Reproduce

Use the [I1 Release configuration](i1.md#reproduce) with cfemm tree
`a5e318bf9f9f279727d10163c0051dc99877b062`. The host was a Xeon Platinum
8573C VM with four CPUs of quota and 16 GiB. GCC 14.2, Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`, PETSc 3.22.5 complex with
one MPI rank, Python 3.12.14, NumPy 2.5.5 and SciPy 1.18.1.
The [fixture](../../mfemm/testing/radial_machine/data/radial_machine_tiled.json)
has SHA-256 `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
Tighten only its reference precision as in the [initial experiment](linear-tiles.md#reference-precision).
Allow about 2 GiB for text captures and another 1 GiB for temporary arrays.
Use available CPU IDs on other machines.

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
python3 -B docs/benchmarks/test_l1.py
python3 -B docs/benchmarks/test_linear_tiles.py
for extent in ring sector; do
  divisor=1
  if [ "$extent" = sector ]; then divisor=6; fi
  common=(cfemm/bin/instanced_solver_benchmark --method native --template-ordering
          --tiled results/machine.json --instance-divisor "$divisor")
  XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed \
    taskset -c 3 "${common[@]}" --linear-sweep "results/packed/$extent"
  XFEMM_SOLVER_BACKEND=petsc PETSC_OPTIONS="-ksp_rtol 1e-12 -ksp_max_it 4000 -ksp_converged_reason" \
    taskset -c 2 "${common[@]}" --multigrid --linear-sweep "results/petsc/$extent"
done
for extent in ring sector; do
  taskset -c 4 python3 -B docs/benchmarks/linear_sweep.py \
    "results/packed/$extent" "results/petsc/$extent" --csv "linear-sweep-$extent.csv"
done
```

## Validation

Both backends produced matching matrices and loads at all 34 positions.
The two full-ring trajectories captured before the assembly refactor
matched the rebuilt executable byte for byte, including the fields. The
sector captures were repeated with the rebuilt executable. The exported
mesh SHA-256 values are
`7f3eb90a1a03ea337b96c42b8f0e6a12c3a3f2fe16ca6b4048b9a50de9893800`
for the ring and
`fd1a0a417c0760e5874e8d159b22e5267594621c3b53804b866d8206d77c221f`
for the sector. All 306 direct and condensed rows passed. The table gives
maximum absolute field differences and relative two-norm residuals.

| Extent | Full residual | A vs full LU (Wb/m) | A vs packed (Wb/m) | B vs packed (T) | A vs GAMG (Wb/m) | B vs GAMG (T) |
|---|---:|---:|---:|---:|---:|---:|
| Ring | 9.92e-14 | 6.26e-13 | 6.07e-13 | 4.39e-10 | 6.30e-13 | 3.48e-10 |
| Sector | 9.74e-14 | 6.72e-13 | 1.34e-12 | 2.38e-10 | 1.94e-12 | 1.19e-10 |

As a separate nonlinear control, the bounded
`native_machine_g5_7_full_asymmetry` test passed under packed PCG in
390.14 s with 976,600 KiB peak RSS. Reversing the independent winding
changed local B by up to 0.0511 T. The maximum materialised versus native
difference over both solves was 1.11e-11 T. The stored view remained
2,255,902 bytes for 240,906 nodes and 478,500 elements. Use the
[I1 extended command](i1.md#reproduce) with this test name,
`XFEMM_SOLVER_BACKEND=legacy XFEMM_LEGACY_PCG_STORAGE=packed`, a 70-minute
timeout and the 5 GiB RSS check. This control exercises ordinary assembly.
The offline results cannot qualify circuit, stress or torque recovery.
