# Distortion of instanced planar meshes

**Implemented through [J7](benchmarks/static-offset.md) for stationary positions.**
Use [rigid poses](#j1-rigid-motion-about-a-declared-centre) or
[displacements](#j2-cartesian-displacements) on a reference mesh.
The full-machine test moves a rigid rotor inside a conforming air mesh.
For rotation use [K1–K4](#k1-circular-interface) and the
[K6 load checks](benchmarks/eccentric-machine.md). The sliding interface
itself stays circular and concentric. For wider motion see the
[conforming session API](annular-motion.md), the
[mapped weak form](benchmarks/mapped-strip.md) and the
[full-ring validation](benchmarks/annular-sweep.md).

## What changes with the motion

| Case | Geometry update | Candidate for numerical reuse |
| --- | --- | --- |
| Concentric rotation with the current air-gap element (AGE) | Change relative ring positions | Unchanged linear volume blocks |
| Rigid offset with meshed air | Translate all rotor occurrences together and deform the air | Rigid rotor and fixed stator blocks if coefficients and frames agree |
| Rotor-fixed ovality | Deform the rotor in its own frame once and move it rigidly | Each distorted linear block across positions, even when adjacent tiles differ |
| Stator-fixed distortion of a moving body | Re-evaluate in stator coordinates at every position | Unaffected blocks and unchanged symbolic structure |
| General displacement varying with angle and radius | Recompute coordinates and geometry terms on the affected support | Connectivity, ownership and admissible ordering, even if every numeric block changes |

In every case each occurrence has its own field and material state. A
linear operator can be reusable with a changed load. A rigid displacement
can still change saturation and invalidate a nonlinear tangent. The
[condensation design](instanced-mesh-condensation.md#reuse-rules) specifies
the additional checks for reusing numerical factors.

## Coordinates and frames

Use metres for stored coordinates and displacements. Angles in the equations
are mechanical radians. Convert explicitly at APIs using degrees. Define
positive rotation as counterclockwise and test the mapping to each AGE
angle convention with a marked point and a signed torque.

Let $c$ be the nominal stator centre and $X$ the reference rotor point
relative to $c$, **after** placing its template at the zero-angle position.
Let $R_\alpha$ rotate through the mechanical angle. For stator-fixed offset
$d_s$ and rotor-fixed offset $d_d$, the physical centre displacement is

$$
d(\alpha)=d_s+R_\alpha d_d.
$$

For rotor-fixed shape displacement $u_R$ and a stator-frame displacement
$u_S$, evaluate the physical position in this order.

$$
y=c+d(\alpha)+R_\alpha[X+u_R(X)],\qquad x=y+u_S(y).
$$

| Test | Inputs | Geometric assertion with no additional shape change |
| --- | --- | --- |
| Static eccentricity | $d_d=0$ | The geometric centre is fixed in the stator frame as the rotor turns. |
| Dynamic eccentricity | $d_s=0$ | The offset rotates once per mechanical revolution. |
| Mixed eccentricity | Both nonzero | The centre follows a circle about $c+d_s$. |

Apply each term only to its declared motion group. For the stator use its
own reference frame and displacement. Keep the frame origin and the point
about which torque is reported explicit. A rigid eccentric circular rotor
and a centred noncircular rotor have different gap profiles.

Start with a deterministic Cartesian map. An affine stretch is a useful
analytic control. For a polar description about a declared origin use

$$
u(r,\theta)=u_r(r,\theta)e_r+u_t(r,\theta)e_\theta,\qquad
u_r=a(r)\cos(2(\theta-\phi)).
$$

Here $u_t$ is a tangential length. An angular twist instead rotates a point
by the specified angle. The two are only equivalent to first order when
$u_t=r\,\Delta\theta$. Extend the example to sine and cosine modes with
radial envelopes. Evaluate the angular phase across the **assembled** body,
so a two-lobed oval spans the full ring. Specify a continuous Cartesian
limit at the origin and agreement at the angular wrap. Reject undefined maps.

## Geometry update contract

1. Start each update from the reference templates and a complete parameter
   set. Compose placement, shape and pose in an immutable candidate snapshot.
   Never accumulate floating-point increments on the last deformed mesh.
2. Preserve declared seam connectivity. Check all proposed positions in
   each weld class before selecting one canonical coordinate. Resolve
   point conditions as in [#120](https://github.com/crobarcro/xfemm/pull/120).
   Reject contradictory markers or displacements. Never weld by proximity.
3. Apply compatible boundary displacements to the air layer. In a circular
   reference collar $a\le r\le b$, a first trial for moving the inner face
   by $d$ and holding the outer face fixed is $u=(b-r)d/(b-a)$.
   For irregular boundaries interpolate compatible traces or solve a mesh
   smoothing problem with those boundary values. Validate the resulting
   triangles in either case.
4. Check the complete candidate before publishing any changes. A successful
   change advances the revision checked by `acceptSolution`, invalidates
   affected operators, loads and expanded result views, and preserves a
   compatible topology. Exercise `setInstanceTransform` as well as the
   new group operation in [session tests](../cfemm/fsolver/test/analysis_session_instanced_test.cpp).
   A rejected change leaves the last good snapshot
   and trial status intact.
5. Use the same evaluator for `nodeCoordinates` and `allNodeCoordinates`
   in [LogicalMeshView](../cfemm/libfemm/mesh/LogicalMeshView.cpp), the
   [materialiser](../cfemm/libfemm/mesh/InstancedMesh.cpp) and result access.
   Refresh `LoadMesh` coordinates on the materialised side even when the
   graph is unchanged. In [backend synchronisation](../cfemm/fsolver/FSolverAnalysisBackend.cpp)
   separate ordering validity from view pointer equality. Count any dense
   displacement or coordinate buffers separately from compressed topology.

Keep the [reference template cache](meshed-template-cache.md) unchanged.
Scope a procedural map by immutable parameters and a versioned identity.
If a callback cannot promise repeatable coordinates, sample it once into a
validated snapshot or disable its reuse. Do not persist executable callbacks.

### I4 rigid assembly groups

In C++, capture the installed placements once and supply the complete pose
at each position. For the checked-in full ring the first six occurrences
are the rotor.

```cpp
const auto rotor = session.assemblyGroup({0, 1, 2, 3, 4, 5});
session.setGroupTransform(rotor, femm::mesh::RigidTransform2D::rotationAbout(0., 0., 5.25));
session.setGroupTransform(rotor, {}); // restore captured placements
```

A pose rotates each captured placement, including its translation, then
adds a world translation in metres. Existing local reflections survive.
The group accepts only proper motions and must preserve the declared centre
of any coupled AGE. The operation leaves AGE angle parameters alone. Use
`setAirGapAngle` for the existing sliding sweep. This placement check does
not qualify eccentric coupling, contact or clearance.

Groups store one transform per selected member. They expire on mesh
replacement or removal. Finish staged single edits before capturing or
moving a group. The session validates all members together, publishes one
revision on change and retains the previous field and trial on rejection.
[Machine tests](../cfemm/fsolver/test/analysis_session_machine_test.cpp)
exercise six-rotor solves on both paths and check the complete 42-tile
fixture without a full solve.

### J1 rigid motion about a declared centre

Use [`AnalysisSession::setGroupPose`](../cfemm/fsolver/AnalysisSession.h)
when the rotation centre and final translation are known separately.
For a captured world point $p$, centre $c$ and world displacement $d$,
the new point is $c + R_\alpha(p-c) + d$. The centre itself moves to
$c+d$. Positive angles are counterclockwise mechanical degrees. All
lengths are metres, including when the drawing uses different units.

```cpp
// Two welded occurrences on a mesh without a circular coupling.
const auto body = session.assemblyGroup({0, 1});
femm::AnalysisSession::GroupPose pose;
pose.centerXMetres = 0.012;
pose.centerYMetres = -0.004;
pose.rotationDegrees = 15.;
pose.translationXMetres = 0.0002;
pose.translationYMetres = -0.0001;
session.setGroupPose(body, pose);
session.setGroupPose(body, {});  // restore the capture
```

Capture once. Each call replaces the pose relative to that capture.
Use a zero angle for pure translation and zero displacement for rotation
about a fixed point. Negating all parameters would generally give the
wrong undo. Angles reduce to $(-180,180]$ before composing placements.
Whole turns with zero displacement restore the capture. Repeating an
unchanged placement preserves the current trial and eligible seed.

J1 converts the pose to one world transform and uses the I4 transaction.
It stores no additional coordinates. Translation preserves the orientation
bits, including signed zeros used in the identity hashes. Rotation also
moves constant magnet directions. Changed placements keep the ordering
when connectivity and parity are unchanged, refresh coordinates and
invalidate earlier trials and seeds. A nonfinite parameter, split weld or
motion displacing a coupled AGE centre is rejected before publication.
There is no air deformation or clearance check here.

#### Regression checks

* [`analysis_session_instanced`](../cfemm/fsolver/test/analysis_session_instanced_test.cpp)
  moves two welded, previously rotated squares, one reflected, beside a
  fixed square. A single explicit patch shares their connectivity and
  supplies independent coordinates and magnetic directions. Compare
  translation, a 90° turn about (1, 3) m, a clockwise turn with cosine
  0.8 and sine −0.6 followed by a shift, undo and replay. Both native
  and materialised paths check coordinates within $10^{-14}$ m and
  fields with the existing G5 nodal comparison. Also exercise the
  scalar and bulk coordinate readers, stale trials, warm seeds, rejected
  changes, ordering and mesh storage.
* [`analysis_session_machine` and `analysis_session_rotor_group`](../cfemm/fsolver/test/analysis_session_machine_test.cpp)
  check the circular AGE guard and the checked-in full ring. On pinned
  Tangle, rotating the six rotor tiles by 5.25° about the origin moved
  22,494 of 240,906 nodes. The maximum distance from rotating each
  original point directly was $3.69\times10^{-17}$ m. The stator stayed
  fixed and undo restored every coordinate exactly. This full-ring
  check covers geometry and partitions only. The separate
  [J7 test](benchmarks/static-offset.md) solves with conforming air
  and an independent redraw.

For a Release build with PETSc enabled, run from the checkout root.
For a legacy-only build use just the first backend.

```bash
for backend in legacy petsc; do
  XFEMM_SOLVER_BACKEND=$backend ctest --test-dir build \
    -R '^analysis_session_(instanced|machine|rotor_group)$' \
    --no-tests=error --output-on-failure -V
done
```

## Clearance and mesh acceptance

For circular solids of rotor radius $R_r$ and bore radius $R_s$, the exact
minimum clearance for rigid eccentricity is $g_{\min}=R_s-R_r-\|d\|$.
For arbitrary shapes check separation and intersections of actual surfaces
and mesh boundaries, including across seams. Check containment as well.
Bound sampling error for curved geometry. Positive clearance at sampled
nodes alone can miss contact between nodes.

Report absolute and relative minimum signed triangle area, a shape metric
such as minimum angle, worst element and displacement relative to local
air thickness. Check the discrete Jacobian after the existing H5 orientation
permutation. Reject nonfinite coordinates, inverted or degenerate elements,
overlap and breached fixture quality or clearance limits. A small displacement
relative to machine radius can consume most of a collar. Short-wavelength
modes can also invalidate triangles at small amplitudes.

Use a complete annulus unless the geometry, material frames, winding,
sources and explicit periodic or antiperiodic conditions all respect the
cut. Include a deliberately incompatible sector test. Report a need for
new meshing or a different interface when a map fails validation. Never
silently clamp the displacement, change symmetry or remesh.

## Two ways to model the gap

### J7 stationary reference

The [stationary test](benchmarks/static-offset.md) fills the full
gap with physical air. The original two traces are now interior edges.
Connect each to the bridge by a welded seam and remove the AGE coupling.
The independently drawn conventional case replaces the annular hole
with air before each remesh. Both solve the full 360° field.
The measured points cover the centre, ±0.10 mm in x and ±0.20 mm
in y. This result applies to the tested mesh and linear control.
Large rotations may require a fresh air mesh and are outside the
fixed-connectivity guarantee.

### K1–K4 rotating machine

The [ring builder](../cfemm/libfemm/mesh/InstancedMesh.cpp) orders nodes
about a common centre. The [native assembly](../cfemm/fsolver/native_static2d.cpp)
uses a single coefficient $2(r_o-r_i)/[\Delta\theta(r_o+r_i)]$ for the
annulus. Moving only one ring off centre violates this model even when the
two rings still have equal node counts.

Keep the AGE in a concentric, source-free circular band. Fill the space
between the moving solid and the inner AGE ring with ordinary deformable
air triangles. Use an outer collar where needed. The band and the meshed
air must cover the gap exactly once. For concentric band radii $r_i,r_o$
and circular solids, a sufficient geometric check for this layout is

$$
R_r+\|d\| < r_i < r_o < R_s.
$$

Allow additional margin for polygonal boundaries, required resolution and
element quality. For example, with all lengths in mm, $R_r=50$, $R_s=51$,
$r_i=50.3$ and $r_o=50.8$, an offset of 0.4 leaves 0.6 physical clearance
but crosses the inner ring by 0.1. Reject this band layout even though
the machine itself still has clearance.

Keep rotor coordinates in their drawn frame when the AGE supplies rotation.
For a stator-centred band with fixed outer angle, express the physical
offset on the rotor side as $R_{-\alpha}d_s+d_d$. Rotate the physical
field samples and forces into a common reporting frame for comparison.
Do not rotate the stored rotor through $\alpha$ and apply that same rotation
again at the AGE. A pure dynamic offset is constant in the drawn rotor
frame. Static eccentricity can therefore cost more collar updates than
dynamic eccentricity.

Validate both radii about the declared centre, angular ordering and spacing,
periodic endpoints, arc length, ring cardinalities and all quadrature
references. Keep the two traces algebraically distinct. Exercise fractional
steps, negative angles and wraparound. If no circular band fits, use a
validated meshed-air case or report the limitation. The [K5 strip study](benchmarks/mapped-strip.md)
derives a mapped weak form, integration weights and force recovery for
matching counts. A [conformal mapping](benchmarks/conformal-annulus.md)
provides a separate circular, source-free Fourier experiment. A general
nonmatching sliding interface remains open. Substituting a
local gap width into the circular coefficient is insufficient.

## Physics and verification

Preserve the [H4/H5 frame rules](instanced-material-frames.md). Translation
leaves a constant direction unchanged. For functional `MagDirFctn` preserve
existing centroid and coordinate semantics by default. To follow a displaced
radial magnet, explicitly evaluate about the moving magnetic centre in its
declared frame. For a nonrigid solid specify how axes move, for example by
the rotation in the local deformation gradient's polar decomposition.
Reject unsupported frame laws. A mesh deformation in air alone must leave
solid axes unchanged.

Check H1 eligibility against actual welded triangle geometry. Fall back to
ordinary element evaluation if its isotropic stiffness check fails. Rebuild
affected H2 matrix and load entries whenever geometry or physics changes.
Keep both optional and compare against ordinary assembly.

Recompute areas, boundary lengths, coordinate-dependent conditions and
circuit normalisation before local assembly. Compare prescribed total
current and signed turns as well as current density. A changed conductor
area can change the load on other members of the same circuit. Use the
[physical checks](circuit-verification.md#eccentric-machine-checks) and
[benchmark protocol](instanced-mesh-benchmark.md#extension-benchmarks)
to qualify a range of motion for each fixture.

## J2 Cartesian displacements

`AnalysisSession::setDisplacements` takes a complete sparse map from
occurrence index to a `mesh::Displacement2D`. Omitted occurrences have
no displacement. Pass an empty map to undo. The map is copied into the
coordinate snapshot. No field is evaluated on a previously displaced
point. Only the currently installed rigid transforms participate.
In `Frame::World` apply the displacement after rigid placement. In
`Frame::Template` apply it before reflection, rotation and translation.
This choice determines the axes of both the input and the vector.

For each Cartesian component specify coefficients of $1,X,Y,XY$ in
`dx` or `dy`. Subtract the specified origin from the reference point to
obtain $X,Y$. The coefficients have units m, 1, 1 and 1/m. Parameters
are values, with no persistent executable callbacks. The coordinate
snapshot accounts for the map payload separately from template nodes.
The geometric fingerprint includes the fields while the ordering keys
remain unchanged. Finish any staged placement edits first.

```cpp
femm::mesh::Displacement2D field;
field.frame = femm::mesh::Displacement2D::Frame::World;
field.dx[3] = 0.05;
session.setDisplacements({{0, field}, {1, field}});
session.setDisplacements({});
```

Run `ctest --test-dir build -R '^analysis_session_distortion$' -V`.
The four rotated squares share a central point and include the seam
from the last occurrence back to the first. The test checks both
frames, rejection of a split weld, scalar and bulk coordinate readers,
materialisation, immutable snapshots, replay, field equivalence and undo.

## J3 affine and harmonic maps

Set `dx[1] = 0.2` and `dy[2] = -0.1` to stretch x by 1.2 and y
by 0.9 about the declared origin. A polar term can be added at the
same reference point. With `Harmonic{n, p, R, phaseDegrees, a, b}`
it contributes

$$
(r/R)^p\cos(n(\theta-\phi))(a e_r + b e_\theta).
$$

The order is integral, the radius and integer power are positive and
the contribution at the origin is zero. Both amplitudes are in metres.
Use the world frame for a continuous oval across tiles. The regression
checks axis extrema and diagonal zeros for a two-lobed oval, then a
phase-shifted quadratic envelope with both components nonzero.

## J4 conforming air layer

Use a circular collar on an already triangulated mesh without an AGE.
The two radii bound the moving air in the reference mesh. Specify both
trace translations in world metres. The evaluator interpolates them
linearly with radius and extends each rigid translation through the
adjoining solid. This gives a matching trace at both ends without
separate edits. Use the same law on each affected occurrence. A fixed
outer body may be omitted if its trace translation is zero.

```cpp
femm::mesh::Displacement2D field;
field.collar = femm::mesh::Displacement2D::Collar{0.05, 0.052, 0.0001, 0.};
session.setDisplacements({{0, field}, {1, field}});
```

The collar admits only the [radial mode](#k4-rotor-fixed-shapes) below as an additional field. The
80-node test checks both solid layers, both traces and the mid-gap
interpolation on four welded tiles with different inner and outer shifts.

### J5 acceptance for displaced snapshots

Set `InstancedMesh::displacementLimits` before installation. The default
minimum signed area relative to the local triangle is $10^{-6}$ and
minimum angle is 0.0001°. These are degeneracy guards. Set stricter
limits for a particular fixture. The circular collar clearance must
strictly exceed `minimumClearanceMetres` (default zero). It is the
difference in radii less the norm of the relative trace translation.
This analytic clearance applies to the declared circles only.

The snapshot checks finite coordinates and every transitive weld
against the chosen representative, then checks signed areas after
reflection, area ratios and angles. A sweep over triangle bounding
boxes tests candidate intersections on the discrete mesh, including
within a tile. Contact requires shared node IDs. The check uses
floating-point predicates and the actual straight edges. It cannot
certify the distance between arbitrary curved surfaces. Displacement
of a periodic sector remains unsupported. [K2](#k2-stationary-sliding-band)
allows an inner collar behind a fixed full-circle interface.

Read `session.diagnostics().quality` for minima and logical element
indices, minimum collar clearance and maximum fraction of gap used.
Temporary validation arrays scale with expanded nodes and elements and
are released before solving. The sort and sweep can become quadratic
for widely overlapping boxes. Rejected updates report a reason and
leave the committed report, solver result and trial intact.

### J6 physics

See [displaced frames and winding area](instanced-material-frames.md#j6-displaced-frames-and-winding-area)
for the opt-in polar frame, moving expression origin and explicit
series conductor controls.

## K1 circular interface

A generated cross-template AGE must have two positive ordered radii,
finite centre and angles, and a span in (0, 360] degrees. The builder
checks every canonical node against its radius within the existing
one-micron weld tolerance. After sorting it verifies the original
trace edges form exactly one cycle, temporarily identifying the two
endpoints of a sector for this check alone. The FEM constraints and
distinct unknowns on the two traces remain intact. Pitch errors are
checked against one grid, allowing roundoff up to four times the
angular weld tolerance and at most 5% of a pitch. Unpositioned
quadrature must reference both neighbouring nodes of both rings,
including the wrap sample. Conventional file imports keep their own
mesh validation and positioning.

The AGE torque is about the declared ring centre. Use
`femm::PlanarLoad::about` to change the reference point in the same
Cartesian axes, with lengths in metres. A manufactured two-harmonic
field checks the harmonic integrals against direct integration of
Cartesian traction and moments about a nonzero centre and the origin.
The relative-angle fixture had drawn its inner arc backwards, putting
intermediate points on another circle. Its corrected arc runs
counterclockwise like the outer arc. The comparison thresholds are
unchanged.

Run `ctest --test-dir build -R 'instanced_mesh_(airgap|sector)|native_age_relative_angles|native_force_torque_equivalence'`.

## K2 stationary sliding band

Use one periodic 360° coupling. A derived span can round below one turn
by up to 1e-8° as in the existing ring builder. All seam and pitch checks
still apply. Apply a common world-frame collar to
every occurrence of its inner template and leave the stator unchanged.
The collar must share the declared centre, end at or inside the inner
AGE radius and hold its outer face fixed. Leave room for node rounding
when choosing the outer radius. Every trace node must remain exactly
fixed. The caller must provide current-free air in the collar and the
sliding band. Sector cuts, embedded local AGEs and multiple couplings
are outside this path. The signed triangle and overlap tests still
apply. A 40 mm rotor shifted by 11 mm clears a 60 mm stator but would
cross a 50 mm band. The session test rejects it without losing the
previous solution.

The `eccentric_machine` CTest uses eight independently excited quadrant
regions with 80 signed turns each, two series circuits, linear iron
and 80 mm depth. Each circuit has two positive and two negative sides.
A separate explicitly drawn disk uses a finer angular mesh and no AGE.
The reference must keep each coil side separate, even for equal signs,
to preserve the region-wise ampere-turns. Both solvers passed at an
offset of (0.6, −0.3) mm. Refinement changes the band width, angular
pitch and radial resolution together.

| AGE intervals | Band width (mm) | Redraw intervals | Band coenergy (J) | Redraw (J) | Relative error |
|---:|---:|---:|---:|---:|---:|
| 64 | 2 | 80 | 2.365184 | 2.370960 | 0.244% |
| 128 | 1 | 160 | 2.375689 | 2.377225 | 0.0646% |
| 192 | 0.667 | 240 | 2.377698 | 2.378398 | 0.0294% |

## K3 eccentric positions

Use `AnalysisSession::setEccentricPosition` once for **each** angle.
It replaces the complete displacement map, holds the outer angle at
zero and applies rotation once through the AGE. The lower-level
`setAirGapAngle` alone does not update the collar. Lengths are metres,
angles mechanical degrees. The fixed radius must lie at or inside the
inner AGE ring. The argument is an absolute position.

```cpp
femm::AnalysisSession::RotorMotion motion{.040, .041 - 1.e-12};
motion.staticX = .00025;
motion.dynamicY = -.00015;
session.setEccentricPosition(session.model().airGap("band"), motion, 13.125);
auto result = session.solve();
```

The compact machine sweeps 0°, 13.125°, 373.125°, −6.375°, −366.375°,
359.5°, 0°. The static and mixed cases each built five views. Pure
dynamic eccentricity kept one view across all seven positions.
All cases kept one ordering. The diagnostic linear warm option used
seeds only at unchanged drawn geometry. The largest nodal A difference
from fresh materialised solutions was 5.17e-14 Wb/m. At both signed
fractional angles, coenergy agreed within 0.28% of the independent
rotated drawing. A rejected position retained both the field and angle.

## K4 rotor-fixed shapes

Set `motion.radialAmplitude` (metres), `phaseDegrees` (mechanical) and
`order` (2 for ovality, 3 or higher for more lobes). The radial shift
at the rotor surface is amplitude times the cosine of order times
the angle from the specified rotor-fixed axis. It scales linearly with
radius inside the rotor and tapers linearly to zero at the fixed ring.
The translation and shape use the same undeformed reference coordinates.
This prescribes geometry only. Keep material directions explicit.

The clearance guard subtracts both the relative translation magnitude
and the absolute amplitude. It can reject an otherwise feasible position
if the largest lobe faces away from the offset. It also checks signed
areas and triangle quality. Resolve the chosen order on the actual mesh.

In the compact machine a 0.2 mm mode at 22.5° gave clearances of
3.8–4.2 mm for both orders 2 and 3. At +13.125° and −28.75° the
normalised RMS difference of smoothed Cartesian B from the independent
drawing was 0.69–0.81% over 64 points on each of the 40.75 and 43.25 mm
circles. Inner samples and vectors were rotated into stator axes.
Coenergy differed by at most 0.073%. Both packed PCG and PETSc passed.
