# M4 | Condensing linear regions during a nonlinear solve

[Operating points](native-hybrid.csv) · [Newton steps](native-hybrid-steps.csv) · [Validator](native_hybrid.py) · [Ownership and reuse](../instanced-mesh-condensation.md#m4-hybrid-newton-condensation)

**All 20 three-way comparisons passed.** Hybrid condensation eliminated
10,723 of 40,329 field rows (26.59%). It reused 91.53% of the numerical
factors and local Schur updates within cold solves. The retained matrix
was larger and required more Krylov iterations than either full
condensation control. Keep this path as a correctness reference for M5.
The measurements give no reason to change the default solver.

## Results

Each row covers five cold drives. The ordinary session assembled 63
times on packed PCG and 67 times on GAMG. Each condensed trajectory
also has one final residual assembly per drive beyond the solves shown.

| Backend | Path | Retained rows | Upper nonzeros | Field + correction solves | Factor builds | Exact factor hits | Trace iterations |
|---|---|---:|---:|---:|---:|---:|---:|
| Packed PCG | Full tiles | 1,198 | 211,499 | 57 + 5 | 434 | 0 | 5,801 |
| Packed PCG | Full triples | 762 | 128,209 | 58 + 5 | 189 | 0 | 5,252 |
| Packed PCG | Hybrid | 29,606 | 923,763 | 53 + 5 | 70 | 742 | 28,075 |
| PETSc GAMG | Full tiles | 1,198 | 211,499 | 56 + 5 | 427 | 0 | 4,515 |
| PETSc GAMG | Full triples | 762 | 128,209 | 58 + 5 | 189 | 0 | 3,681 |
| PETSc GAMG | Hybrid | 29,606 | 923,763 | 55 + 5 | 70 | 770 | 6,449 |

The CSVs contain two independent hybrid runs per backend and drive,
one paired with each full partition. Their printed step records
matched within backend, so the table counts each hybrid series once.
Including both runs gives 236 hybrid solves, 280 builds, 3,024 exact
hits and 3,304 fresh load reductions. The first solve of each drive
built all 14 operators. No numerical factor crossed a drive boundary.
The full controls reused [M3 patterns](native-symbolic.md) and built
1,239 numerical factors in 249 solves.

| Maximum absolute difference | Nodal potential (Wb/m) | Flux linkage (Wb) | Voltage (V) | AGE torque (N·m) |
|---|---:|---:|---:|---:|
| Full condensation vs ordinary | 1.83e-12 | 3.25e-11 | 0 | 4.70e-12 |
| Hybrid vs ordinary | 1.72e-12 | 3.05e-11 | 0 | 4.55e-12 |
| Hybrid vs full condensation | 1.39e-12 | 2.10e-11 | 0 | 7.11e-12 |

The maximum final nonlinear residual was 7.65e-14 for ordinary,
7.60e-14 for full condensation and 7.55e-14 for hybrid. The largest
scaled raw or relaxed step errors were 3.52e-8 for full condensation
and 2.16e-8 for hybrid. The independent hybrid steel check covered
7,906,236 evaluations. Maximum scaled errors were 3.87e-12 for tangent
entries, 1.18e-11 for loads and 8.75e-12 for permeability.

The test winding reversal raised the driven tooth's area-weighted mean
flux density from 0.238 to 2.024 T and reduced its mean incremental
relative permeability from 2,899 to 2.92. The neighbouring means at
−5 A were 0.389 and 0.602 T. The number of deeply saturated triangles
rose from 195 to 1,514. Both full controls reproduced the [M2 step
records](native-tooth-steps.csv).

### Interpretation

The 14 domains save repeated local elimination work. Their dense
boundary updates still enter a much larger retained solve at every
step. Packed PCG needed about five times the trace iterations of full
condensation. The difference was smaller on GAMG. Iteration cost also
depends on matrix and preconditioner size. A factor count gives no
end-to-end break-even point. For M7, isolate each solver, time trace
assembly and preconditioner setup separately, and measure peak memory
on identical loads. This experiment retains the full tangent and
checks each solve. The processes shared a four-CPU Xeon Platinum 8573C
VM with 16 GiB of RAM. Neither process time nor memory isolates the
hybrid path. [M5](native-warm.md) adds warm-started sector solves.
Full-ring nonlinear qualification remains open.

## From the analytical system to the sector

1. In the [analytical test](../../cfemm/fsolver/test/native_retained_system_test.cpp)
   solve $2x-t=1$, $4t-x-y=4$, $3y+y^3-t=-5$. Full condensation
   eliminates $x$ and $y$. Hybrid condensation eliminates only $x$.
   At each iterate set $d=3+3y^2$, $f=-5+2y^3$ and compute
   $t'=(4.5+f/d)/(3.5-1/d)$, $x'=(1+t')/2$, $y'=(t'+f)/d$.
   Check both the full step and the increment against these values
   and the ordinary solve. The root is $(1,1,-1)$. The same linear
   operator takes a different load on a correction.
2. The [welded ring](../../cfemm/fsolver/test/native_static2d_test.cpp)
   has six linear and six nonlinear wedges. It retains 14 of 24 nodes
   with full condensation, 19 with all linear wedges selected and 21
   with two more wedges left global. Selecting only B-H wedges fails
   before the first tangent. Switching back to full condensation
   restores the original ownership with one global ordering.
3. The 60° machine uses the [M1 sector](native-newton.md), with one
   rotor and six stator tiles. Compare full tiles and groups of three
   adjacent stator tiles against the same hybrid selection. Keep all air
   and steel global and make each magnet and winding side a separate
   domain. This limits local dense updates and leaves changing air
   available for future experiments. It selects 25,934 triangles and
   leaves 53,816 global, including all 33,501 steel triangles.

| Workload | Point | Phase currents (A, B, C) in A | Test winding in A |
|---|---:|---|---:|
| Original, light | 0 | 0.125, −0.0625, −0.0625 | absent |
| Original, high | 1 | 5, −2.5, −2.5 | absent |
| Original, asymmetric | 2 | −1.25, 0.5, 0.25 | absent |
| Tooth control | 0 | 0, 0, 0 | +5 |
| Local saturation | 1 | 0, 0, 0 | −5 |

The original phase drives all had 196 triangles with flux density
above 1.9 T and incremental relative permeability below 10. Counting
these triangles alone would give no evidence that increasing phase
current drove a tooth into saturation. Use the separate [M2 winding
reversal](native-tooth.md) to establish the change. The winding exists
only in the benchmark. Both fixtures keep the magnets and the inner
and outer AGE angles at 5.25° and 0° respectively.

## Checks

For each point start an independent ordinary session with residual
checking and no prior seed. Run both recovered paths cold, using
template ordering, H1 and H2. At each iterate solve the same constrained
equation directly and check the recovered unknowns and relaxed update.
Keep the [M1 tolerances](native-newton.md#what-the-measurements-establish),
including the final full nonlinear residual limit of 1e-12. Independently
recompute every hybrid B-H triangle at every constitutive evaluation
and repeat the M2 tooth checks on both recovered paths. Compare nodal
potential, circuit quantities and AGE torque for all three pairs.

In the points file, unprefixed errors compare full condensation with
ordinary. The `hybrid_` errors compare hybrid with ordinary, and
`hybrid_paired_` errors compare hybrid with full condensation. Tooth
columns are blank for the original winding. The `B0`, `B1`, `B2` columns
are area-weighted flux densities in T at 10°, 20° and 30°. In the steps
file `control` identifies the full partition in the same process.
`builds` and `hits` count numerical factors. `trace_entries` counts
nonzero upper entries, including the diagonal. Process time and peak
KiB repeat for all points of the same invocation and include all three
sessions and extra verification solves.

## Regression coverage

All enabled ordinary Release tests passed with pinned Tangle on legacy
(117/117) and PETSc (117/117), and Triangle without PETSc (115/115).
Five previously disabled tests stayed disabled per configuration.
The two new extended packed-PCG tests passed. The M2 tooth test also
passed on rerun with the final executable. The final Triangle build
passed the four focused retained, native, sector and tooth tests.
Other extended machine tests were excluded.

The validator rejected 17 deliberately damaged logs, including
incorrect ownership, missed load reductions, invalid hits, lost
saturation contrast and incomplete trajectories. The earlier M1,
M2 and M3 validators reproduced their historical CSVs byte for byte.

## Reproduce

Use the [M1 Release build](native-newton.md#reproduce) with extended
tests enabled, GCC 14.2, complex PETSc 3.22.5 on one rank and Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`. The fixture SHA-256 is
`5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
The original phase series used cfemm tree
`b7760c8d47a4c6d3404229f94f0023f9d5e22f1a`. The winding reversal used
`a82d5807da8dee8a03e83248ada1d747a391d25d`, which adds the second
benchmark mode and its test with the same solver code. The following
commands cover both on the latter tree. Run at the repository root with
Bash, GNU time, timeout and Python 3. No RNFoundry checkout is needed.

```bash
set -eu
mkdir -p results
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build -LE extended-machine \
    -j2 --no-tests=error --output-on-failure
done
ctest --test-dir build -R '^instanced_newton_hybrid(-tooth)?$' \
  --no-tests=error --output-on-failure
export XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS='-ksp_rtol 1e-12 -ksp_max_it 4000'
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  extra=()
  if [[ $backend == petsc ]]; then extra=(--multigrid); fi
  for plan in tiles triples; do
    for mode in hybrid hybrid-tooth; do
      out=results/$backend-$plan-$mode
      /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
        cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
        --instance-divisor 6 --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
        --stiffness-cache on --batch-volume --verify-newton "$plan" "$mode" "${extra[@]}" \
        >"$out.log" 2>&1
    done
  done
done
python3 -B docs/benchmarks/native_hybrid.py results results
```
