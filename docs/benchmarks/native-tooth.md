# M2 | Local saturation in a repeated stator tooth

[Tooth and field results](native-tooth.csv) · [Newton steps](native-tooth-steps.csv) · [Constitutive state](../instanced-mesh-condensation.md#m2-constitutive-state-and-tangent-checks) · [Reference assembly](../../cfemm/fsolver/test/NativeTangentCheck.h)

Reversing the test winding increased the mean flux density magnitude
in the driven tooth from 0.238 T to 2.024 T. Its incremental relative
permeability fell from 2,899 to 2.92. Both neighbouring teeth stayed
below 0.61 T at the saturated point. The three teeth use the same
1117 steel curve and the same template geometry.

| Test winding | Tooth centre | Mean flux density magnitude (T) | Mean incremental relative permeability | Local tangent entry J₀₀ |
|---|---:|---:|---:|---:|
| +5 A | 10° | 1.360 | 519.10 | 9.5802e-4 |
| +5 A | 20° | 0.238 | 2,898.65 | 2.3386e-4 |
| +5 A | 30° | 1.284 | 728.40 | 7.6945e-4 |
| −5 A | 10° | 0.389 | 2,395.53 | 2.6259e-4 |
| −5 A | 20° | 2.024 | 2.92 | 1.3900e-1 |
| −5 A | 30° | 0.602 | 1,684.72 | 3.5961e-4 |

Each mean is area weighted over 375 steel triangles with centroids at
radii 63–75 mm on both sides of the seam. The last column is the first
diagonal in internal solver units of one matched triangle, local ID
5473. Select the nearest centroid to radius 69 mm, one degree past
each seam, and require identical local IDs. At −5 A the driven
diagonal exceeds both neighbours by a factor of at least 380.
Sharing a factor by template or B-H curve alone would be unsafe.

## Sector comparisons

All eight comparisons passed. Each row covers both current directions.
The maximum errors include every steel element at every B-H evaluation.

| Backend | Partition | Evaluations | Max matrix error | Max load error | Max permeability error | Max final residual |
|---|---|---:|---:|---:|---:|---:|
| Packed PCG | Tiles | 837,525 | 3.79e-12 | 8.78e-12 | 8.46e-12 | 6.79e-14 |
| Packed PCG | Triples | 837,525 | 3.94e-12 | 9.64e-12 | 8.65e-12 | 6.76e-14 |
| PETSc GAMG | Tiles | 804,024 | 3.94e-12 | 8.03e-12 | 8.65e-12 | 6.75e-14 |
| PETSc GAMG | Triples | 837,525 | 3.81e-12 | 9.75e-12 | 8.75e-12 | 6.87e-14 |

The 3,316,599 evaluations cover 91 full-field updates and eight
corrections, with 493 fresh private factors. As in M1, there are as
many B-H evaluations per triangle as solves. The first linearised
system precedes them and the final residual assembly follows the
last solve. The largest scaled error in a recovered step was 3.31e-8.
Maximum absolute differences from the separately converged ordinary
controls were 1.83e-12 Wb/m in nodal potential, 3.25e-11 Wb in flux
linkage and 4.70e-12 N·m in torque. Voltage differences were zero.

In the points CSV, suffixes 0, 1 and 2 refer to 10°, 20° and 30°.
`current` is the test winding current in A. The original phases
`A`, `B`, `C` stay at zero. In the steps CSV point 0 is the +5 A
control and point 1 the −5 A saturation case.

## Independent check at the current iterate

Start with the [small ring](../../cfemm/fsolver/test/native_static2d_test.cpp)
in `testOccurrenceTangents`. Energise wedge 4 of 12, each made from two
triangles with areas in ratio 2 to 1. Apply 1, 20 and 1 A in one session.
Check each element's secant permeability, six tangent entries and
three load entries. Compute the integrated source from one turn, the
area fractions and equal corner weights. Recover the low-load field
after saturation. Deliberately substituting the adjacent occurrence
or the previous saturated tangent must produce a detectable error.

For the machine, keep the [M1](native-newton.md) nonlinear sector with
one rotor and six stator tiles, 40,329 nodes, a 5.25° inner AGE angle
and zero outer angle. In the benchmark only, connect the +200 turn
side of slot 1 and the −200 turn side of slot 2 to a new series
circuit around the 20° tooth. Slot indices start at zero. Set the
three phase currents to zero and retain the magnets. The checked-in
JSON is unchanged. The control and saturated cases use +5 and −5 A
respectively. Each cold solve uses H1, H2 and template ordering.

The solver sends the current internal field and local equations to
the diagnostic immediately before scatter. Independently gather the
three field values from logical connectivity and the node permutation.
Recompute shape gradients $g_j$ using the welded coordinates in metres.
For internal nodal unknowns $u_j$, set $w=\sum_j u_j g_j$ and
$B=100\mu_0\lVert w\rVert$. Rotation of the potential gradient to flux
density preserves all dot products. Evaluate $H(B)$ and $dH/dB$ via the
prepared material's scalar interpolation routines. This shares the
input curve and interpolation data. It bypasses the solver's
`GetBHProps`, cached stiffness and tangent construction.

Write $v=H(B)/B$, $d=dH/dB-v$, $p_j=g_j\cdot w/\lVert w\rVert$
and $a$ for the physical triangle area. At zero field use the initial
slope for $v$ and zero projections. The independent local equations are

$$
J_{jk}=\mu_0 a\left(v\,g_j\cdot g_k + d\,p_j p_k\right),\qquad
b_j=f_j+\mu_0 a\,d\,p_j\lVert w\rVert.
$$

Here $f_j$ is zero on machine steel. Check the secant relative
permeability $1/(\mu_0 v)$ and report the incremental relative
permeability $1/(\mu_0\,dH/dB)$. Error columns are maxima of
$|x-x_{ref}|/(1+|x_{ref}|)$ across all B-H evaluations. The limits
are 1e-10 on the small ring and 1e-8 on the machine. The initial
cold assembly uses linear permeabilities. Every later assembly,
including final equilibrium, must visit every nonlinear triangle
exactly once. The machine has 33,501 such triangles. Linear elements
must generate no samples.

The unsaturated control requires a target mean below 1 T with mean
incremental relative permeability above 1,000. At −5 A require over
1.9 T and below 10, respectively. Require both neighbours below 1 T
and above 500, and at least tenfold diagonal contrast. These gates
are specific to this fixture. Retain all M1 correction, relaxation,
convergence, nodal field, circuit and AGE torque checks.

## Interpretation and limits

A 20 A pilot passed the independent assembly checks but pushed all
three teeth to approximately 1.9 T. Reversing polarity at lower
ampere-turns isolated the desired tooth. Exploratory runs varied turn
counts to find that range. One discarded probe set both stator coil
labels to zero turns while driving the test circuit at 20 A. The first
phase voltage was non-finite in both ordinary and recovered FPProc
results. The circuit gate rejected the run. The existing stranded-wire
[fill calculation](../../cfemm/fpproc/fpproc.cpp) divides by the fill
fraction, which vanishes in that probe. Handling zero turns is outside
M2. All reported points keep the original signed turn counts.

These measurements establish same-iterate consistency for the checked
isotropic B-H path. They do not independently validate the material
data or the machine design. Every Newton step rebuilds the numerical
factors. The process times and peak KiB in the CSV cover both drives
and all verification solves, repeated on each row. The processes
shared CPU time with other tests. No speed comparison is intended.
M3 should compare symbolic reuse with forced rebuilding, count
numerical refactorisations under this reversal and reject stale
symbolic information after switching partitions.

## Regression coverage

All ordinary Release tests passed, with 117 enabled on Tangle with
legacy, 117 on Tangle with PETSc and 115 on Triangle without PETSc.
Five previously disabled tests remained disabled in each build.
This includes the new tooth regression, M1 checks, native equivalence,
machine, circuit, warm-start, ordering and applicable multigrid tests.
The new regression also exercises the default PETSc ILU configuration.
Extended full-ring checks were excluded.

The [log validator](native_newton.py) reproduced the M1 files byte
for byte and rejected eight deliberately damaged tooth logs, including
missing coverage, wrong excitation, lost contrast and non-finite errors.

## Reproduce

Use the [M1 Release build](native-newton.md#reproduce), GCC 14.2,
one rank of complex PETSc 3.22.5 and pinned Tangle
`b5d51ad8639526a83576b42aee5ce1ef82d96e9b`. The cfemm tree was
`64ad7921c02bd60f2fb486fb11d1234346bf6d12`. The tiled fixture SHA-256
was `5981119be61e1aeed739d7749258e0f25c8e62c0ff7322876d03571919bc3f08`.
Run from the repository root with GNU time, timeout and Python 3.

```bash
set -eu
mkdir -p results
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  for test in native_static2d instanced_newton_tooth; do
    ctest --test-dir build -R "^$test$" --no-tests=error --output-on-failure
  done
done
export XFEMM_LEGACY_PCG_STORAGE=packed
export PETSC_OPTIONS='-ksp_rtol 1e-12 -ksp_max_it 4000'
for backend in legacy petsc; do
  export XFEMM_SOLVER_BACKEND=$backend
  extra=()
  if [[ $backend == petsc ]]; then extra=(--multigrid); fi
  for plan in tiles triples; do
    out=results/$backend-$plan-tooth
    /usr/bin/time -o "$out.time" -f '%e %M' timeout --kill-after=30s 70m \
      cfemm/bin/instanced_solver_benchmark --method native --template-ordering \
      --instance-divisor 6 --tiled mfemm/testing/radial_machine/data/radial_machine_tiled.json \
      --stiffness-cache on --batch-volume --verify-newton "$plan" tooth "${extra[@]}" \
      >"$out.log" 2>&1
  done
done
python3 docs/benchmarks/native_newton.py --tooth results results
```
