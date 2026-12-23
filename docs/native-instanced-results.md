# Results from a native instanced magnetic analysis

The C++ `AnalysisSession` can solve native compressed instanced meshes for
planar magnetostatics, including supported isotropic linear and nonlinear
materials, [linear anisotropic tensors](instanced-material-frames.md),
per-instance circuit and magnetisation overrides, functional
magnetisation, and sliding air-gap elements. Harmonic, axisymmetric,
incremental and frozen-permeability analysis remain outside native scope.
This does not change the scope of the conventional/materialized solvers.

`AnalysisSession::solve()` returns solver-ordered nodal coordinates and A
and the prescribed circuit currents. The `TrialSolution` circuit linkage
fields returned by `FSolverAnalysisBackend` remain placeholders, not
measured zero linkage. For physical output after a successful native
solve, choose the [scalar query](#scalar-machine-outputs) below or the
full C++ compatibility adapter.

```cpp
auto trial = session.solve();
FPProc post;
if (!post.OpenNativeDocument(session.model().problem(), *backend))
    throw std::runtime_error("could not open the native solution");
const CComplex linkage = post.GetFluxLinkage(0);
```

The caller must supply the problem corresponding to the backend's latest
completed native session solve. `FPProc` then provides the established
point B/H and A queries, circuit linkage, block energy/coenergy, weighted
stress and AGE force/torque integrals where applicable. Circuit properties
are restored to their original user-visible IDs, while the postprocessor
retains the current density and voltage-gradient metadata of each solver
label. The adapter uses the native fields and applied AGE positions. It
does not run a second solve or require a materialized reference solution.

## Scalar machine outputs

For a completed native planar DC session with series windings, link
`fpproc` and include `NativeMachineOutputs.h`. This experimental C++
query reads the latest completed backend solution. It does not accept
an arbitrary trial or retain pointers to solver data.

```cpp
auto trial = session.solve();
const auto values = femm::NativeMachineOutputs::evaluate(
    *backend, gapName, /*peak=*/true, /*windingForce=*/true);
const auto &phase = values.circuits.at(0);
double torque = values.torque;          // N m
double fx = values.fx, fy = values.fy;  // N, world axes
double coilFx = values.windingFx;        // N, modelled winding labels
double coilFy = values.windingFy;
double peak = values.peakSteel;         // T, elements with a B-H curve
double current = phase.current;         // A
double linkage = phase.linkage;         // Wb-turn
double voltage = phase.voltage;         // V
```

Pass a circular air-gap name for loads or omit it to skip the gap.
The optional third argument requests peak unsmoothed element B in
materials with B-H data. The fourth requests the Lorentz force on all
modelled winding labels together, equivalent to selecting those labels
for planar DC block integrals 11 and 12. The query accumulates the two
components of integrated B per label and applies the solved signed
current density and depth. Unrequested outputs and a peak over no
B-H elements are zero. `materialElements` counts logical triangles
by solver material index.

### Sector conventions

* `gapCopies` is zero without a gap, one for a full circle and six
  for a 60° gap. The arc must repeat an integer number of times and
  `antiperiodic` requires an even count so the field closes.
* FPProc harmonic torque already covers **the full repeated machine**.
  Divide by `gapCopies` for one equal share. For a sector `fx` and `fy`
  are zero by rotational symmetry. They cannot measure the local force
  on a rotor slice or predict unbalanced pull from a broken symmetry.
* `windingFx` and `windingFy` apply to the actual modelled coils, in
  world axes. To combine copies, rotate each vector before adding.
  Antiperiodicity reverses both current density and B, leaving their
  cross product unchanged in the rotated frame.
* Circuit values use the modelled labels in original circuit order.
  Only for equivalent copies connected in series do linkage and
  voltage add directly with unchanged current. No multiplier is applied
  automatically. Use a full ring for a local fault or unequal copies.

Use the query before the next solve replaces the backend field.
A pending geometry change or absent native solution raises an error.
Invalid gap requests and connected parallel winding labels are rejected. There is no automatic expansion.
For general post-processing continue to use `OpenNativeDocument`.
This query does not change the trial linkage placeholders or add
language bindings.

The query resolves each label through the solved instance, including
its signed turns and solver-specific subcircuit. It reads the already
normalised drive. At DC the label's current density is constant.
One pass sums area and the integral of A on the canonical welded
coordinates, including any displacement. For a driven winding the
linkage uses the integral of A times J divided by current, including
FPProc's local wire correction. At zero current it uses the signed
turns times mean A in each region, multiplied by depth. Voltage uses
the solved gradient for solid drive and the fill-adjusted resistivity
for stranded conductors. No quantity is inferred by dividing by zero.

The [full-ring](benchmarks/native-outputs.md) and [sector](benchmarks/sector-outputs.md)
studies give the numerical checks, timings, memory and reproduction commands.

## Memory and export

The scalar query uses the compressed view. Opening FPProc via
`OpenNativeDocument` **explicitly expands
post-processing geometry** in solver DOF order. The adapter uses
transient expanded geometry while opening FPProc. The final FPProc object
retains expanded nodes, elements and its caches. This memory is in addition
to the native solver's existing matrix, preconditioner and working state.
None of these expanded objects enter the session's topology cache. Do not
use process RSS measured after opening FPProc as a native-solve-only peak.

Native `.ans` export is rejected explicitly. The
[MATLAB and Octave session](../mfemm/+xfemm/femmsession.m) and
[Python session](../python/README.md) expose native solving and warm
starts. A post-processing request or a result query that computes physical
circuit linkage can open the expanded view. Account for this when comparing
memory across interfaces.

Both paths use the full recovered field from a
[subdomain solve](instanced-mesh-condensation.md) and the coordinates,
frames and air-gap positions for that same solution after
[geometry changes](instanced-mesh-distortion.md).
