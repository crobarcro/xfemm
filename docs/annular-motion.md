# Full-ring force sweeps with conforming air

Use a complete planar magnetostatic drawing. Each physical rotor and
stator tile has its own magnetic unknowns, even when its geometry repeats.
No field periodicity is imposed across a sector. See the
[measurements and limits](benchmarks/annular-sweep.md) before using the
results for a bearing or stiffness calculation. The
[targeted gap study](benchmarks/targeted-gap.md) compares pitch, layers,
slot openings and regional limits at 100 µm clearance. Its explicit
Tangle sizing is a benchmark configuration. Loading its generated
JSON alone in a session does not select those mesher options.

## Choose the connection

* For small eccentricities with continuous spin, use the established
  [circular coupling](instanced-mesh-distortion.md#k3-eccentric-positions).
  The moving side must fit inside the fixed sliding surface at every pose.
* For a stationary displacement series, use **one conforming mesh**.
  A tiled drawing with meshed air and no coupling can go directly to
  `setAnnularDisplacement`. Alternatively, install a strip once using
  `makeConformingGap`. It replaces the coupling in memory and keeps the
  original file and any template cache unchanged. There is no sliding
  element, harmonic gap integral or separate air-gap angle after conversion.
  Converting the gap also identifies which body's angular magnetisation
  expressions should follow the shaft. On a mesh supplied with no coupling,
  translation alone does not attach a new origin to a world-frame
  expression. Explicit C++ origin points follow the displacement at
  the point. For a radial `theta` law in a tiled JSON model, use the
  conversion path so the origin follows the selected moving assembly,
  especially when the rotor is outside.
* For combined motion, the optional absolute angle re-pairs the two
  traces and rebuilds the narrow strip only. Treat this as experimental
  for force waveforms. Changing a whole-column pairing can change the
  discrete energy. Never differentiate across that switch without
  quantifying its effect. Use the ordinary or linear full-field method
  for changes of angle. In the coarse full machine the measured moment
  step reached 1.44 Nm. The [continuous mapping study](benchmarks/conformal-annulus.md)
  is a separate research calculation with no public solver option.
* For an unrelated smooth map use `setCartesianDisplacements(rows)`.
  Each row contains a one-based instance number followed by four
  coefficients for each of dx and dy in the world basis (1, x, y, xy)
  after rigid placement, in metres. Supply **all** fields at once.
  Omitted instances have zero displacement. An empty table clears the
  fields. Only compatible displacements at a weld are permitted. This
  low-level operation can strain solids. It gives no circular clearance
  guarantee and uses the standard cold geometry invalidation.

## MATLAB and Octave

Rebuild the session MEX after updating XFEMM. The compact example uses
`mfemm/testing/tiled_motion.json`, an eight-tile annular drawing in
metres with four field coils. The same calls work for a magnet rotor.
Supply one interior selection point per moving iron, coil and magnet
label. Keep these points clear of arcs, slots and material interfaces.

```matlab
s = xfemm.femmsession('mfemm/testing/tiled_motion.json');
cleanup = onCleanup(@() delete(s));
s.setNativeInstanced(true);
s.setTemplateOrdering(true);
s.setNativeWarmStart(true);
s.setCircuit('field','current',60);
s.setCircuit('armature','current',36);
s.setCircuit('slot','current',31);
outer = false;
s.makeConformingGap('band','air',2,outer);
theta = (0:3)*pi/2 + pi/4;
p = [0.0275; 0.0375] * exp(1i*theta);
for d = [0, 0.0003-0.0002i, 0]
    dx = real(d);
    dy = imag(d);
    s.setAnnularDisplacement(0.04001,0.04790,dx,dy,outer,true);
    geometry = s.instancedInfo();
    status = s.solve();
    s.clearblock();
    for q = p(:).' + d
        s.selectblock(real(q),imag(q));
    end
    Fx = real(s.blockintegral(18));
    Fy = real(s.blockintegral(19));
    TO = real(s.blockintegral(22));
    TC = TO - dx*Fy + dy*Fx;
    field = s.getcircuitprops('field');
    linkage = field(3);
end
```

The coordinates used by FPProc are in **drawing units**. Pose arguments
and moment arms are always metres. For a mechanical angle in degrees use
`s.setAnnularDisplacement(r1,r2,dx,dy,outer,true,degrees)` and select
the moving points at `p*exp(1i*degrees*pi/180) + d` in metres. Omit the
angle to keep the current one. To restore the as-drawn reference after
combined motion pass zero for both translations and the angle. To get
energy or coenergy select all regions once and use integral 2 or 17
respectively. Clear that selection before computing the weighted stress
mask for the moving body. Force components are in stator axes. Project
onto the unit offset and its counterclockwise normal to obtain radial and
transverse components. At zero offset report signed x and y values.

The [full-machine example](benchmarks/annular_session.m) and
[input preparation](benchmarks/annular-sweep.md#full-machine-language-example)
exercise the displacement sequence and restore zero in one session.
For the 12-pole fixture the corresponding names are `ID: 2 - gap` and
`Air`. The tested radii are 0.056501 and 0.058499 m. The physical pole
and tooth tips lie at 0.0565 and 0.0585 m. Use winding labels, materials,
currents, groups or interior selection points from the actual machine.
The small example's selection points and its radii are specific to that
drawing. For an external rotor pass true for the moving side at both
installation and every displacement and select the outer body. The inner
body stays fixed. The compact regression exercises both directions of
motion. A real outer-rotor PM force reference is still needed.

## Python and C++

```python
from xfemm import FemmSession

with FemmSession("mfemm/testing/tiled_motion.json") as s:
    s.setNativeInstanced(True)
    s.setNativeWarmStart(True)
    s.setCircuit("field", "current", 60.)
    s.makeConformingGap("band", "air", 2)
    s.setAnnularDisplacement(.04001, .04790, .0003, -.0002, seed=True)
    status = s.solve()
    print(s.instancedInfo(), status)
```

The C++ methods on `AnalysisSession` use the same argument order with
typed IDs from `model().airGap(name)` and `model().material(name)`.
The [language tests](../python/tests/test_native_motion.py) include
force selection and rejection checks. Use `setNativeSolver("linear")`
after installing the strip for checked linear warm starts. For a
nonlinear problem the ordinary native method supports checked warm
starts. Keep the production defaults unless opting in.

## Contract and failure handling

1. Start with a zero-angle, origin-centred periodic circular gap, two
   closed assemblies and equal, uniform angular node counts. The bridge
   uses 1 to 256 radial layers of current-free isotropic air. Install
   before selecting a specialised solver. Keep the strip material fixed.
   Material edits to its shared air record and overrides on the generated
   strip are rejected. Use a fresh session to switch
   back to the circular formulation. The operation is opt-in.
2. Choose positive increasing radii r1 and r2 in air. Inside r1 and
   outside r2 the two translations are constant. In between they vary
   linearly with **reference** radius. Allow for polygon chord sag and
   for nodes inserted on material edges. The session rejects a collar
   cutting a non-air element. Constant magnet angles follow the tile.
   Expression origins on the moving side travel with it. Expression axes
   remain world-parallel, so a general orientation law still needs to be
   checked for covariance under rotation.
3. Check actual physical clearance in the caller from the true profiles.
   For two circular surfaces this is g minus the offset magnitude.
   `minimumClearanceMetres` in `instancedInfo` reports the remaining
   **collar** width. It excludes the margins between the collar and
   the solids. Either quantity can be small despite positive signed area.
   At installation a final vector after the initial angle sets minimum
   area ratio, angle in degrees and collar clearance in metres. The
   permissive numerical defaults are [1e-6, 1e-4, 0]. A passing edit
   does not certify accuracy.
4. On rejection catch the exception and log its message. The previous
   trial, postprocessor and geometry remain valid. Quality statistics
   describe that last geometry. Check `movementRejected` and decide
   explicitly whether to remesh. A successful edit invalidates stale
   fields. A later **solve** failure does not undo an accepted geometry.
5. For successive translations enable native warm starts **and** pass
   the seed flag. Only the preceding converged nodal field can be used
   as an initial guess, with matching ordering, backend and compatible
   state. Check `warmStartUsed`, `coldRetry`, `iterations` and
   `assemblies`. Do not call `accept` to request this. A fresh angle,
   material change or unrelated geometry change requires a cold solve.
   Orderings can survive translations. Circuit areas, coordinates,
   loads and numerical operators are refreshed. Weighted stress still
   opens an expanded FPProc snapshot lazily, even with a compressed solver.

## Suggested integration checks

* For a fixed shaft angle use one full-ring session per independent
  machine. Build body selection points from the reference labels, pass
  absolute displacements and retain the returned pose diagnostics.
  The [12-pole example](benchmarks/annular_session.m) visits all four
  application positions and returns to the original pose.
* Check the physical surfaces first. Catch an edit exception separately
  from a failed solve. Make an explicit fresh redraw when the geometry
  fails or the requested load accuracy lies outside a validated range.
  Preserve that distinction in the sweep output.
* At least once per geometry and excitation, include a cold control,
  a return to zero, a local mesh refinement and two displacement steps.
  Check both transverse and radial force and the sign and reference
  point of each moment. At large offsets resolve the **remaining**
  clearance. A global node target alone is insufficient.
* Treat 95% as a demonstrated placement on the benchmark machine.
  The [last 100 µm](benchmarks/annular-sweep.md#resolving-the-last-100-µm-of-motion)
  show why load gradients and small components need separate checks.
  No full-ring angular motion law is qualified at this offset.
