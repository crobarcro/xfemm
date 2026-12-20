# M3 | Symbolic reuse under changing permeability

[Per-step results](native-symbolic.csv) · [Validator](native_symbolic.py) · [Cache contract](../instanced-mesh-condensation.md#m3-symbolic-factorisation) · [M2 control fields](native-tooth.csv)

Across 99 Newton solves, the local LDLᵀ factorisations needed **20 symbolic
builds and 473 hits**. Forced rebuilding needed 493 symbolic builds.
Both paths computed **493 numerical factors**. Every private domain
was refactored at every solve, including the eight correction solves.

| Backend | Partition | Solves | Forced builds | Cached builds | Hits | Numerical factors per path | Forced factor s | Cached factor s |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Packed PCG | Tiles | 25 | 175 | 7 | 168 | 175 | 47.10 | 5.76 |
| Packed PCG | Triples | 25 | 75 | 3 | 72 | 75 | 86.49 | 18.77 |
| PETSc GAMG | Tiles | 24 | 168 | 7 | 161 | 168 | 44.52 | 7.01 |
| PETSc GAMG | Triples | 25 | 75 | 3 | 72 | 75 | 108.67 | 12.35 |

## What changed on each solve

Use the [M2 winding reversal](native-tooth.md) on the 40,329-node
nonlinear 60° sector. Keep the magnets, zero phase currents, 5.25°
inner AGE angle, template ordering, H1 and H2. All fields start cold.

1. Install one rotor and six stator domains with 1,198 retained rows.
   Start at +5 A. All seven patterns are new.
2. Reverse to −5 A in the same session. The driven tooth's mean
   incremental relative permeability falls from 2,899 to 2.92.
   The first solve after reversal uses all seven patterns. The private
   graph remains stable even as the steel tangent changes.
3. In the same session install one rotor and two groups of three
   adjacent stator tiles with 762 retained rows. Repeat both drives.
   The first solve builds **all three** patterns. A stale cache could
   have reused the unchanged rotor. Subsequent steps hit all three.

Each row of the CSV pairs a forced solve and a cached solve from the
same executable and backend. Point 0 is +5 A and point 1 is −5 A.
`numeric_each` counts factors on each path. `nonlinear` is the residual
before the update. The final residual assembly needs no factorisation.
The validator requires full hits after the first solve of each partition
for this fixture. The solver handles graph changes by rebuilding.
The table and CSV cover tiles followed by triples. A second pass
starting with triples reproduced every non-timing column on both
backends, including seven new patterns on the switch back to tiles.

## Correctness and cost

The complete printed trajectories, steel checks and final field
diagnostics matched forced rebuilding exactly within each backend.
The forced runs also reproduced the [M2 steps](native-tooth-steps.csv)
and point diagnostics excluding process time and peak memory.
Across 3,316,599 steel evaluations per path the maximum scaled tangent
matrix error was 3.94e-12. The largest scaled discrepancy against a
full solve at the same iterate was 3.31e-8. The maximum final nonlinear
residual was 6.87e-14 against a limit of 1e-12. Compared with separately
converged ordinary solutions, maximum absolute differences were
1.83e-12 Wb/m in potential, 3.25e-11 Wb in flux linkage, zero in voltage
and 4.70e-12 N·m in torque.

The last two columns sum local wall times including key construction,
lookup, ordering on misses, pattern recording and numerical work as
applicable. They exclude Schur panels, assembly of the retained system,
trace solves and recovery. Single runs shared a four-CPU VM with other
tests. The measured reduction warrants keeping the option for M4.
These runs include independent verification solves and establish no
end-to-end speedup or break-even count.

The active symbolic payload was 7,300,416 bytes for tiles and 8,114,976
for triples. This counts private row IDs, graph edges, pivot order,
column offsets and filled row IDs. It excludes allocation overhead,
unused capacity, transient keys, staged replacements and numerical
workspace. The payload is additional to M1 storage. M3 covers cold
sector solves. Nonlinear warm starts and the full ring remain unqualified.

## Regression checks

The [sparse test](../../cfemm/fsolver/test/native_local_schur_test.cpp)
changes coefficients, input order, load and trace coupling. It also
changes private edges at fixed edge count, drops an edge to zero,
changes row identity and forces a singular pivot on a hit.
The [small nonlinear ring](../../cfemm/fsolver/test/native_static2d_test.cpp)
switches from four domains to three and back under 1 and 20 A, keeping
one domain unchanged. It checks that a failed attempt publishes no
pattern, the global ordering is built once and recovered fields match
forced rebuilding.

The log validator reproduced the historical M1 and M2 CSVs byte for
byte. It rejected eleven corrupted M3 logs, including a stale hit
after switching, a rebuild on reversal, missing counters, non-finite
timing, and changes to the trajectory or field diagnostics.

All enabled ordinary Release tests passed, with 117 on Tangle using
legacy, 117 on Tangle using PETSc and 115 on Triangle without PETSc.
Five existing disabled tests remained disabled in each configuration.
The extended packed-PCG test switched from triples to tiles and passed.
Other extended machine tests were excluded.

## Reproduce

Use the [M1 Release build](native-newton.md#reproduce) with extended
machine tests enabled. Measurements used cfemm tree
`197f62af51b5d30cc640c9434b2e597f7be01c7c`, GCC 14.2, complex PETSc
3.22.5 on one rank, Tangle `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`
and tiled JSON SHA-256
`5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
The Xeon Platinum 8573C VM had a four-CPU quota and 16 GiB of RAM.
Run from the repository root with Bash, GNU time, timeout and Python 3.
The validator checks each process against 70 minutes and 5 GiB peak RSS.

```bash
set -eu
mkdir -p results
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -LE extended-machine \
    --no-tests=error --output-on-failure -j2
done
ctest --test-dir build -R '^instanced_newton_symbolic$' --no-tests=error --output-on-failure
export XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS='-ksp_rtol 1e-12 -ksp_max_it 4000'
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  extra=()
  if [[ $backend == petsc ]]; then extra=(--multigrid); fi
  for run in tiles-symbolic tiles-tooth triples-tooth triples-symbolic; do
    out=results/$backend-$run
    /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
      cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
      --instance-divisor 6 --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
      --stiffness-cache on --batch-volume --verify-newton "${run%-*}" "${run#*-}" "${extra[@]}" \
      >"$out.log" 2>&1
  done
done
python3 -B docs/benchmarks/native_symbolic.py results results/native-symbolic.csv
python3 -B docs/benchmarks/native_symbolic.py results results/reverse.csv --first triples
```
