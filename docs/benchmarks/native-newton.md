# M1 | Condensing the current Newton system

[Every update](native-newton-steps.csv) · [Converged fields](native-newton.csv) · [Log validation](native_newton.py) · [Implementation](../instanced-mesh-condensation.md#m1-constrained-newton-equations)

Both explicit partitions passed all five cold operating points with
packed PCG and PETSc CG/GAMG. Across 20 sector comparisons the solver
reconstructed **222 full fields and 20 corrections**. The largest
scaled discrepancy was **3.52 × 10⁻⁸**. Every converged field passed a
fresh assembly of the original nonlinear equations. No production
default changed.

| Backend | Partition | Retained / 40,329 | Field + correction solves | Factors built | Trace Krylov iterations |
|---|---|---:|---:|---:|---:|
| Packed PCG | Tiles | 1,198 | 55 + 5 | 420 | 5,660 |
| Packed PCG | Triples | 762 | 57 + 5 | 186 | 5,176 |
| PETSc GAMG | Tiles | 1,198 | 54 + 5 | 413 | 4,388 |
| PETSc GAMG | Triples | 762 | 56 + 5 | 183 | 3,619 |

The counts cover each five-point series. The largest residuals and
errors for each series follow. The step error column takes the maximum
over raw and relaxed comparisons.

| Backend and partition | Step error | Trace residual | Full equation residual | Private residual | Final nonlinear residual |
|---|---:|---:|---:|---:|---:|
| Packed tiles | 2.47e-8 | 2.14e-10 | 2.74e-10 | 2.60e-10 | 7.57e-14 |
| Packed triples | 3.52e-8 | 1.88e-10 | 2.35e-10 | 2.25e-10 | 7.54e-14 |
| GAMG tiles | 2.51e-8 | 2.40e-10 | 4.13e-10 | 3.90e-10 | 7.52e-14 |
| GAMG triples | 2.98e-8 | 9.44e-11 | 1.51e-10 | 1.49e-10 | 7.56e-14 |

Against separately converged ordinary solutions, the worst absolute
differences were 1.56e-12 Wb/m in nodal potential, 1.10e-14 Wb in flux
linkage and 6.91e-12 N·m in AGE torque. Voltage differences were zero.
Packed PCG engaged automatic relaxation at 0.50 and 0.55 for the
asymmetric tile case and the loaded triple case. Both damped updates
passed in each case. The other steps used unit relaxation. Triples
required fewer trace iterations in both series, but each private
factorisation is larger. No partition choice follows from those counts.

## Checks in development order

1. [Analytical system](../../cfemm/fsolver/test/native_retained_system_test.cpp).
   Use two independent private cubic equations coupled to a shared
   trace $t$ and a prescribed value $d=1.25$. Start at
   $(a,t,b,d)=(0.5,-0.25,0.25,0)$. The unconstrained private equations
   are $2a+a^3-t-d=0.75$ and $3b+b^3-t=-5$. The trace satisfies
   $4t-a-b=4$. With $p=2+3a^2$, $q=3+3b^2$, $r=2+2a^3$ and
   $s=-5+2b^3$, the next full Newton solution has
   $t'=(4+r/p+s/q)/(4-1/p-1/q)$, $a'=(r+t')/p$ and $b'=(s+t')/q$.
   Check the field and its difference from the old iterate against
   this formula and a full solve at each of ten iterations. The
   prescribed correction load is $2(1.25-d)$, initially nonzero.
   Half-weight the first two updates. Both formulations reach
   $(1,1,-1,1.25)$ within the existing absolute $10^{-11}$ limit.
   Reject incomplete ownership and a private edge between domains.
2. [Small nonlinear finite elements](../../cfemm/fsolver/test/native_static2d_test.cpp).
   Solve six wedges at 750 A with periodic and antiperiodic cuts.
   Compare both verification modes with separate ordinary solves.
   Two private domains use ten retained rows. Check recovery, update
   order, final equilibrium, rejected warm starts, incompatible linear
   qualification and restoration of ordinary assembly.
3. [Machine sector](../../cfemm/fsolver/test/instanced_solver_benchmark.cpp).
   Keep the nonlinear B-H data in the RNFoundry-derived fixture.
   The 60° sector has one rotor and six stator instances. Either keep
   seven separate domains or group each three neighbouring stator
   instances, giving three domains. Use the same compressed mesh,
   template ordering, H1 and H2 throughout. The sector has no separate
   slot-zero winding. Apply these phase currents in A, with the outer
   AGE angle fixed at 0°.

| Point | Inner angle | A | B | C |
|---|---:|---:|---:|---:|
| 0 | 5.25° | 0 | 0 | 0 |
| 1 | 5.25° | 1.25 | −0.625 | −0.625 |
| 2 | 5.25° | 5 | −2.5 | −2.5 |
| 3 | 5.25° | −1.25 | 0.5 | 0.25 |
| 4 | 8° | 1.25 | −0.625 | −0.625 |

## What the measurements establish

At each iterate, solve the ordinary current equation on the same
matrix and load. Compare the raw reconstructed unknown and the complete
updated field componentwise in internal solver units. The maximum of
$|x_i-x_i^{ref}|/(1+|x_i^{ref}|)$ must be at most $10^{-7}$.
For a correction, compare the increment before adding it to the old
field. Recompute the expected relaxed field from the ordinary solution.
Check trace and original equation residuals against $10^{-5}$ and the
private residual against $10^{-8}$. Divide by the corresponding RHS
2-norm, using the full RHS for the private subset and 1 for a zero norm.

Independently converge a fresh ordinary session at each point. Its first
solve enables the existing checked nonlinear stopping rule with no seed.
The two paths may require different numbers of assemblies. Each must
pass the reassembled nonlinear residual limit of $10^{-12}$. Compare
all nodal potentials using the G5 default absolute and relative tolerances
of $10^{-7}$ without gauge removal. Use the existing circuit name,
current, flux linkage and voltage checks, plus AGE torque error at most
$10^{-7}+10^{-3}|T_{ref}|$ N·m. No trial is accepted solely on trace
convergence. The diagnostic session builds one ordering and neither
session materialises the mesh.

**Precision trials.** On the loaded tile pilot, packed PCG failed the
raw equation comparison with a requested tolerance of $10^{-10}$.
At $10^{-12}$ a scaled row error of $1.303\times10^{-7}$ still exceeded
the $10^{-7}$ gate. M1 requests $10^{-14}$ or tighter for the trace and
same-iterate full solves. PETSc honours the explicit $10^{-12}$ KSP
override used here. The independent ordinary control retains the sector
precision of $10^{-12}$. The acceptance limits and ordinary solver
defaults did not change. The CSVs exclude the pilot attempts.

## Scope and next experiment

The candidate reconstructs the full field on every update. Full assembly
is intentional for checking the exact constrained equations. Each
private block is freshly factored, with no cross-iteration operator reuse
or warm starts. These measurements include an additional full solve
per update and a separate ordinary trajectory. Process seconds and
peak KiB in the points CSV refer to the entire five-point process,
repeated on each row. Runs shared CPUs with other tests. They cannot
establish speedup, isolated memory use or nonlinear break-even.

This is a same-mesh check. It cannot independently validate the winding,
geometry or constitutive law. The [L6 redraw](native-recovery.md) and
[L9 crossover](native-qualification.md) remain linear controls. No new
nonlinear full-ring qualification was attempted. For M2, drive one
repeated tooth harder, then compare its tangent and neighbouring
tangents at the same field with independent assembly. Keep fresh factors
until there is independent evidence for each proposed reuse condition.

## Regression coverage

The ordinary Release suites passed all 116 enabled tests on Tangle with
legacy and again with PETSc, and all 114 enabled tests on Triangle
without PETSc. Each suite had five previously disabled tests.
Coverage includes the new loaded sector, native equivalence, circuits,
warm starts, template ordering and the PETSc multigrid test where built.
The extended full-machine suite was excluded. The final benchmark runs
reproduced the pilot series after tightening the packed inner solves.
The [validator](native_newton.py) checks point order, iteration counts,
fresh factors, residual and update limits and resource bounds before
writing either CSV.

## Reproduce

Use the [L6 build environment](native-recovery.md#reproduce) with GCC
14.2, complex PETSc 3.22.5, one rank and Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`. The fixture SHA-256 is
`5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
No RNFoundry checkout is required. The measurements used a shared
Xeon Platinum 8573C VM with a four-CPU quota and 16 GiB RAM.
The cfemm tree is `679254830b4e752146025c6348c0b0530d78bd71`.

Run from the repository root with GNU time and timeout. The loaded
sector CTest exercises the default preconditioner for each backend.
The five-point PETSc runs explicitly request GAMG.

```bash
set -eu
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release \
  -DXFEMM_MESHER_BACKEND=Tangle -DXFEMM_USE_PETSc=ON \
  -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build -j2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  for test in native_retained_system native_static2d instanced_newton_sector; do
    ctest --test-dir build -R "^$test$" --output-on-failure --no-tests=error
  done
  ctest --test-dir build -LE extended-machine --output-on-failure --no-tests=error -j2
done
mkdir -p results
export XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS='-ksp_rtol 1e-12 -ksp_max_it 4000'
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  extra=()
  if [[ $backend == petsc ]]; then extra=(--multigrid); fi
  for plan in tiles triples; do
    out=results/$backend-$plan-series
    /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
      cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
      --instance-divisor 6 --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
      --stiffness-cache on --batch-volume --verify-newton "$plan" series "${extra[@]}" \
      >"$out.log" 2>&1
  done
done
python3 docs/benchmarks/native_newton.py results results
```

Build Triangle separately with `-DXFEMM_MESHER_BACKEND=Triangle` and
`-DXFEMM_USE_PETSc=OFF`. Run its ordinary CTests with
`XFEMM_SOLVER_BACKEND=legacy`. The tiled machine benchmark explicitly
uses the pinned Tangle template mesher in either build.
