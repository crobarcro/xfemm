# Replaying xfemm before tiled meshing

The question is how long the same physical task would take with the older
solver if it also returned the correct winding outputs. The comparison
uses two ordinary builds on identical triangles, then two modern methods
on the matched tiled mesh. The [performance guide](../performance-guide.md)
gives the meshes, steel laws, currents, positions and regional counts.

## What changed in the historical control

The first parent of the #64 merge, `132515315c8e9491d2995bc8d17cc7107dbb7620`,
already has in-memory sessions, series-circuit expansion, the material
copy fix and the stress-tensor fix. It predates instancing. Both builds
of this revision use the current pinned Tangle library instead of the
old pin `a808c624ec0584569e43593662f54890b602c6af`. This holds the
triangulator constant. [prepare.py](prepare.py) disambiguates the existing
two-argument entry point. That is the only source adjustment for the
**raw** diagnostic.

The **baseline** adds these specific corrections in a detached worktree.

| Source | Scope and reason |
|---|---|
| `5233272` | Use the shared AGE positioning routine for materialised solves. Wrap over the stored ring, preserve antiperiodic signs and snap integral positions near the seam. The ordinary drawing already has a full virtual ring. The compact-sector closure code in InstancedMesh and later tiled antiperiodic fix `310e9f4` apply only to the modern tiled paths. |
| `a98202d` | Use original winding names and membership in FPProc, retaining solved currents, drive cases, voltage gradients and current densities from expanded solver circuits. The raw build exposes internal circuits. Skip linkage and voltage queries there and exclude those timings. |
| Linked PCG through `f67f34b` | Check homogeneous systems, initially converged residuals, signed preconditioned products and invalid denominators. Omit the optional iteration counter for the old ABI. The old solver still traverses linked rows and starts each operating point cold. |

These are planar static, prescribed-current series windings with nonempty
regions. Parallel, axisymmetric, AC, prescribed-gradient and empty-circuit
fixes do not govern these observables. The driver reads FPProc directly,
so binding-only changes to the reported trial linkage also do not enter.
Both drawings are stationary apart from AGE movement. No moving material
frame, deformation or change in conductor area is being timed.

The modern source is `e62faee29e4292369dc5f77df0a2f30f677680d2` (C++
unchanged since `654947d`). **Current** uses the same [client](conventional.cpp)
and the same untiled file as baseline, with packed PCG. Thus a speedup
here includes all intervening changes to that path. The separate
[storage replay](#isolating-pcg-storage) isolates the row layout.

## Checks and clocks

* Run baseline, current, warm native, condensed native, then repeat
  in reverse order, each in a fresh process. This balances early and
  late placement with two observations per method. It cannot eliminate
  shared-host variation. Use both orders, including slow runs.
* Preselect the methods using the previous matched study. Warm ordinary
  uses packed PCG for linear steel and GAMG for nonlinear steel. All
  native paths use template ordering, H1 and H2. Linear condensation uses
  cached explicit tiles on the full ring and warm implicit tiles in the
  sector. Nonlinear condensation uses warm exact tiles. The first solve
  always starts cold. Use the same [six drives](../performance-guide.md#reading-the-six-point-tables)
  and model precision 10⁻¹² in every process.
* Total seconds sum setup once and six point clocks. They include input,
  meshing, ordering, updates, solves, FPProc, torque, ring force and all
  three phase linkages and voltages. Process time also includes startup,
  diagnostics, validation exports and teardown. GNU time records the
  process peak in KiB. Field and triangle exports follow the point clock.
  The current and historical ordinary drivers also export AGE data.
* [report.py](report.py) checks node and element counts, exact untiled
  coordinates and fields, connectivity with region and material indices,
  and the complete text of the six AGE stencils including shifts, indices
  and weights. It requires identical exports across the two ordinary
  builds. The earlier untiled and expanded matched exports supply
  independent runs for checking outputs, without contributing times.
  Native fields are matched bijectively to expanded coordinates.
  [The existing checks](../native_qualification.py) cover A, torque, ring
  force, phase names, currents, linkage and voltage. The matched reader
  checks seed use, work counters and convergence. Distinct redraws only
  get signed torque and force differences and maximum absolute phase
  differences. These are diagnostics outside the same-mesh gates.
* Four raw linear series check the effect of the corrections. The raw
  differences combine all three backports. Stencil changes count rows
  differing in any index or weight, with fractional shifts tested separately.
  Sector force columns are unused zeros. No raw timing contributes to a ratio.

## Reproduction

Run from the checkout root with full Git history and clean, separate build
directories. Use the [matched environment](../performance-guide.md#reproduce),
including PETSc and MPI development packages on the compiler and pkg-config
paths, and a checkout of Tangle at `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`.
Measured on the same shared Xeon Platinum 8573C VM with GCC 14.2,
Release, GNU C++17, PETSc 3.22.5 complex, single rank and one thread.
Set `TIME_BIN` if GNU time is outside /usr/bin. All paths below are
relative to the same working directory on every invocation.

```bash
set -eu
h=docs/benchmarks/history
r=../history
mkdir -p "$r"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for k in raw baseline current; do
    src=.
    if [ "$k" != current ]; then
        src="$r/$k"
        git worktree add --detach "$src" 132515315c8e9491d2995bc8d17cc7107dbb7620
        if [ "$k" = baseline ]; then
            python3 -B "$h/prepare.py" "$src" --fixed
        else
            python3 -B "$h/prepare.py" "$src"
        fi
    fi
    b="$r/build-$k"
    cmake -G Ninja -S "$src/cfemm" -B "$b" -DCMAKE_BUILD_TYPE=Release \
        -DTANGLE_PROVIDER=local -DTANGLE_SOURCE_DIR="$TANGLE_SOURCE_DIR" \
        -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON
    cmake --build "$b" --target fpproc fmesher
    bash "$h/link.sh" "$src" "$b" "$r/$k-run"
done
cmake --build "$r/build-current" --target instanced_solver_benchmark
python3 -B "$h/test_history.py"
python3 -B docs/benchmarks/test_native_qualification.py
python3 -B "$h/replay.py" "$r"
# Reuse the original matched bank or generate just the two needed controls.
PYTHONPATH=docs/benchmarks python3 -B - <<'PY'
from pathlib import Path
import matched
for density, div, steel in matched.groups():
    for case in matched.series_cases(steel, div):
        if case[0] in ("expanded", "untiled"):
            matched.run_series(Path("../matched/results"), density, div, steel, case)
PY
python3 -B "$h/report.py" "$r" ../matched/results "$r"
```

Keep results in place to resume the same build. Use a new bank after
changing builds. The six-point native processes retain the matched
70-minute bound. Allow four hours per historical or current ordinary
process and enforce the same 5 GiB RSS check for all rows. The benchmark
uses no MATLAB, Octave or RNFoundry installation.

### Recheck the sector alone

The [60° sector results](../performance-guide.md#sector-over-six-points)
reuse the original six-point exports. To repeat just this subset, follow
the build commands above and add `--sector` to the replay and report
commands. In the reference generation loop select `div == 6`. If the
complete replay and reference banks already exist, only the report step
is needed. Keep the subset in a separate output directory.

```bash
python3 -B "$h/replay.py" "$r" --sector
mkdir -p "$r/sector-report"
python3 -B "$h/report.py" "$r" ../matched/results "$r/sector-report" --sector
```

For each execution order, compare `cumulative_s` in history.csv for
`implicit-seed` versus `seed` (linear) and `tiles-seed` versus
`gamg-seed` (nonlinear). Use the [sustained lead](../linear_sweep.py)
rule, counting from one and including setup at the first point.

## Isolating PCG storage

[PR #124](https://github.com/crobarcro/xfemm/pull/124) describes a temporary
5 A modification. The unmodified G5.7 `--excited --single` selects 1.25 A.
[storage.py](storage.py) selects the 5 A balanced state at 5°, sets only
the linear tolerance and iteration cap (10⁻¹² and 4,000), and times only
the native solve. It exits before the comparison solves. This checks
storage equivalence within an ordering, outside the physics qualification
suite. It retains fixture nonlinear precision and the original Triangle
build setting. The G5.7 harness explicitly meshes the tiles with Tangle.
Compare each linked/packed pair on the same binary and compare the
iteration sequence to the [original measurements](../packed-pcg.md).
The field hash is specific to an ordering.

```bash
git worktree add --detach "$r/storage" f0f97d7cf25818b20f0d81473ed08b9103a1a33f
python3 -B "$h/storage.py" "$r/storage" --prepare
cmake -G Ninja -S "$r/storage/cfemm" -B "$r/build-storage" \
    -DCMAKE_BUILD_TYPE=Release -DXFEMM_MESHER_BACKEND=Triangle \
    -DTANGLE_PROVIDER=local -DTANGLE_SOURCE_DIR="$TANGLE_SOURCE_DIR" \
    -DXFEMM_USE_PETSc=OFF
cmake --build "$r/build-storage" --target native_machine_g5_5_test
python3 -B "$h/storage.py" "$r/storage" --run "$r"
```

### Sector storage replay at 5 A

Build a fresh instrumented checkout with the steps above through
`cmake --build`. Use these commands for the 60° runs. They use the
same two resolutions as the six-point comparisons. The dense input
is the original fixture. The coarse one uses the matched 15° minimum
angle and 0.001265625 m size override. The mesh must have periodic
constraints and pass both the node and triangle count checks.

```bash
for mesh in dense coarse; do
    python3 -B "$h/storage.py" "$r/storage" --run "$r/sector-$mesh" --sector "$mesh"
done
```

Each resolution uses CM, reversed CM and template order. Reverse the
global CM permutation before constructing the inverse and computing
bandwidth. Each group runs linked, packed, packed, linked. Require
identical iteration sequences and byte-identical fields within a group.
Across orderings, match coordinates bijectively to CM within 10⁻¹² m
and check relative L2 potential error against 10⁻⁷. Dense rows also
record whether iterations and the field hash reproduce the
[earlier sector archive](../packed-pcg.csv). Coarse rows leave both
archive checks empty because there was no corresponding measurement.

## Regression checks

For the current build, build the test executables before running the
focused AGE, winding, PCG and native equivalence checks. The machine
packed-PCG test explicitly selects legacy in both runs.

```bash
cmake --build "$r/build-current"
tests='legacy_pcg|instanced_mesh_airgap|instanced_mesh_sector|femmcli_antiperiodicBC_AGE_TorqueBenchmark.lua'
tests="$tests|native_equivalence_harness|native_machine_packed_pcg|native_force_torque_equivalence"
tests="$tests|native_circuit_energy_equivalence|native_circuit_rejected_step|native_matrix_field_equivalence"
tests="$tests|tiled_model_airgap|native_age_relative_angles|native_static2d"
tests="$tests|fpproc_snapshot_age_parity|a3_3_age_differential|fpproc_inmemory_circuit"
for b in legacy petsc; do
    XFEMM_SOLVER_BACKEND=$b ctest --test-dir "$r/build-current" \
        --output-on-failure -R "^($tests)$"
done
```

## Six-point AMD follow-up

The archived [summary](amd-summary.csv) and [point records](amd.csv)
come from the two full-ring nonlinear cases only. Use the completed
history and matched banks from the reproduction steps above. Build
the current `instanced_solver_benchmark` with
`-DXFEMM_ENABLE_NEWTON_CHOLMOD=ON` and the same Release, pinned Tangle
and PETSc settings. See [AMD dependencies and licensing](../newton-amd.md#opt-in-from-c).
Use the same relative paths to the controls as when generating the banks.

```sh
export LD_LIBRARY_PATH=/usr/lib/x86_64-linux-gnu/openblas-pthread:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B docs/benchmarks/history/amd.py ../history ../matched/results ../history
```

The runner adds `--newton-amd` to the warm native tiles command. It
uses separate `tiles-amd` exports and checks both existing tiled
controls and the corrected untiled physical diagnostics. Use a fresh
output bank or remove only the four generated `tiles-amd.ok` markers
when retiming after changing the executable. Forward and reverse
denote the resolution order for the follow-up. Times from the earlier
builds are archived measurements.

The original AMD timings used solver revision
`df501e5db204d1aaf4a2035883fe3166e9903392` with a separate copy of
the benchmark client. That client called
`backend.setNativeNewtonCholesky(true)` after configuring exact tiles
and checked one direct factor per step and zero Krylov iterations.
The checked-in flag performs those same operations. The hardware and
BLAS configuration match the [live AMD study](../newton-amd.md).
The earlier control used the reference BLAS stack. The previous
packed and historical linked PCG kernels use their own sparse loops.
