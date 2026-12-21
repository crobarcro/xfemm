# Full-ring electrical validation

The Full-ring circuits workflow runs daily at 02:37 UTC, on manual dispatch
and on PRs editing its workflow file. The routine PR suite keeps the smaller
sector and analytical tests. A full sweep uses three isolated Ubuntu jobs,
with at most two active concurrently. Each job runs one comparison at a time,
using one PETSc process and one BLAS thread.

| Case | CTest | Reference |
| --- | --- | --- |
| Electrical | circuit_full_electrical | Open-circuit samples at 0°, 5°, 10° and 60°, then a single phase and an unbalanced drive |
| Balanced | circuit_full_balanced | Zero, light, loaded and saturation states at 5°, then reversed excitation with a phase change at 12.5° |
| Independent | native_machine_g5_8_independent_full | Separately drawn and meshed full annulus, including independent slot reversal |

The electrical and balanced cases compare materialised and native solutions
on the same mesh. The native solver uses template ordering and GAMG.
The optimised tests request a PETSc relative tolerance of 1e-12 to resolve
near-zero resultant forces. They allow up to 4,000 Krylov iterations per
linear solve and report convergence reasons for diagnosis.
Both public postprocessors must reproduce the phase identity, applied current
and linkage, and agree on voltage. The independent comparison uses the
existing G5.8 mesh controls and tolerances, including coil integrals and
circuit linkage. Its CTest fixture prepares the reference automatically.

The original winding places opposite sides of each phase in the same slot.
Its open-circuit linkage is dominated by cancellation. Only the electrical
case applies a full-pitch test winding in memory. Both layers share the
same sign, alternating every slot, and the return is three slots away.
The balanced and independent cases retain the original winding.

The electrical case checks sign-reversed cyclic phase symmetry after one stator pitch and the 60° mechanical period of the six rotor tiles.
The reported open-circuit EMF per rad/s is a centred estimate of
−dλ/dθ at 5° mechanical, using the 0° and 10° samples. This is a regression
diagnostic. A harmonic spectrum requires finer sampling.

## Reproduce a job

Install complex PETSc and its MPI compiler wrapper, then run from the repository root.

```sh
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=mpicxx \
    -DXFEMM_USE_PETSc=ON -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build --target native_machine_g5_5_test -j2
export XFEMM_SOLVER_BACKEND=petsc OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/usr/bin/time -v ctest --test-dir build --no-tests=error -R '^circuit_full_electrical$' -V
```

Substitute any one test name from the table. The workflow limits each test
invocation to 70 minutes and the job including provisioning to 90 minutes.
It fails if peak resident memory reaches 5 GiB. GNU time measures the largest
process RSS, not aggregate runner memory. The test log and resource file
are retained for 14 days, including on failure.

## L6 linear recovery controls

The same extended build also registers `native_recovery_independent`,
`native_recovery_electrical` and `native_recovery_balanced`. Run them
individually under the limits above. They select packed legacy PCG and
use constant relative permeability 1777 for 1117 Steel on every path.
The native solution comes from one retained solve followed by private
back substitution. The materialised solve and the independent drawing
use their ordinary full equations.

These runs reuse the positions, current patterns, winding definitions,
mesh controls and physical comparison limits above. Only the nonlinear
steel response assertions are inapplicable. The independent test still
checks the local change in B, the AGE force response and the unchanged
witness slot excitation. Keep all three original nonlinear jobs as
separate controls. See [L6 results](benchmarks/native-recovery.md).

## Eccentric machine checks

**[J7 stationary comparison](benchmarks/static-offset.md) implemented.**
The extended `native_machine_static_offset` test checks a linear
balanced drive on the whole ring. It compares three phase currents,
linkages, signed winding integrals, fields, energies, force components
and torque without sliding elements. It reuses the independent G5.8
fixture and the applicable limits. The existing jobs above qualify
concentric machines.

**[K1–K4 and K6 rotating controls](benchmarks/eccentric-machine.md).**
Run `eccentric_machine` for the compact sweep and rotor-fixed modes.
With extended tests enabled, `eccentric_machine_loads` checks drives,
stress and coenergy derivatives on two independently generated meshes.
`native_machine_eccentric_ring` checks a balanced 12-pole machine against
the G5.8 drawing with the rotor moved and the gap filled before meshing.
These are ordinary full-field solves. For recovered fields see the
[N3 linear full-ring redraw](benchmarks/linear-motion.md) and
[N4 nonlinear compact redraw](benchmarks/nonlinear-motion.md).
[N6](benchmarks/motion-cost.md) compares all three circuits, both
forces, signed torque and nodal fields against both warm controls
on identical triangles. The nonlinear 12-pole steel extrapolates
beyond its table, so its timings establish no extra physical range.

| Check | Reference | Compare |
| --- | --- | --- |
| Geometry and state | Analytic positions and fresh session | Welds, markers, gap extrema, frame, ordering and invalidation counts |
| Algebra on the same mesh | Ordinary materialised and native assembly | Reassembled blocks before elimination, recovered full residual, nodal A in the same gauge, element B and H |
| Electrical outputs | Both public postprocessors on the recovered field | Original circuit IDs, current, voltage, signed linkage, energy and coenergy |
| Independent physics | Separately drawn and meshed 360° geometry with explicit gap air | Coil integrals, common physical field samples, resultant force components and torque about a named point |

Extend the [G5 comparison code](../cfemm/fsolver/test/NativeMatrixFieldEquivalence.cpp)
using the original constrained equations at the same iterate. For the
independent comparison generate the displaced boundaries from the physical
specification without the candidate mesh warp or its AGE stencil. Follow
the [fixture provenance](../mfemm/testing/radial_machine/FIXTURE_PROVENANCE.md)
practice. Record generator revisions, mesh sizes, units, probe frames and
convergence under separate air and solid refinements. Compare physical
observables across unrelated meshes. Do not pair their nodes by index.

Start with zero displacement and signed offsets along two axes. Add
static, dynamic and mixed sweeps, a rotor-fixed oval and a higher angular
mode. Record offset relative to nominal gap and minimum remaining clearance.
Include open circuit, reversed coil polarity, balanced load, saturation and
one independently driven slot. Use both a winding with measurable linkage
and a cancellation case. Reapply a pitch or period identity only when the
distorted geometry and excitation preserve it.

### Force and torque conventions

Resolve unbalanced magnetic pull as $(F_x,F_y)$ in the stator frame.
Compare weighted stress and, where applicable, AGE results with a refined
independent air-contour stress integral and fixed-current virtual work.
Vary contour location and refinement. Report the stress mask, smoothing
and origin. A single contour on a coarse mesh is insufficient.

For an origin $O$ and rotor centre $C$ in the same frame, translate moments
using $T_O=T_C+[(C-O)\times F]_z$. Check forces by centred differences of
coenergy with respect to independent translations at fixed orientation and
currents. Check $T_C$ by rotating about a fixed $C$ with currents held
constant. For a rigid rotor following an eccentric trajectory the total
coenergy derivative along the motion includes the translation term,

$$
\frac{dW'}{d\alpha}=T_C+F\cdot\frac{dC}{d\alpha}.
$$

Use radians and consistent depth and length units. Halve perturbation
steps and refine the mesh to establish a stable comparison. For a changing
shape, isolate rigid virtual motions before applying this identity.

### Acceptance and CI

Use exact assertions for ownership, counts and expected invalidations.
For field and integral comparisons declare absolute and relative limits
and units per fixture before accepting a run. Use absolute floors for
near-zero force components, cogging zeros and cancelling linkage. Retain
the existing G5 limits for unchanged cases. Require independent refinement
evidence for any new physical tolerance.

Keep small analytic, rejection, reconstruction and cache tests in the PR
suite. Run larger cases separately under the time and RSS limits above,
splitting jobs where needed. Archive diagnostics even on failure. An
unexpected fallback, a failed full residual or a silent geometry change
fails qualification regardless of timing.
