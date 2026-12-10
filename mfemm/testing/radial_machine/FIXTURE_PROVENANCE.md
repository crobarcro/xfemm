# Radial-machine fixture provenance

This file records how the checked-in `data/` fixtures were generated. It is the
reference for milestone F (RNFoundry machine validation) of the instanced-mesh
plan.

## Generator and revision

- Generator: `generate_radial_machine_fixtures.m` (this directory).
- RNFoundry revision: `f4d428055cc1b9f4e121a0c2761c819c8dd5fe7f`
  (`crobarcro/rnfoundry`). This deliberately updates the reconnaissance pin
  `9585b26767175dc53a7451acb12c38068d45b256` recorded in the implementation
  plan; the older fixtures did not reproduce the current design and produced
  non-finite circuit flux linkage in the redraw case.
- Machine model: RNFoundry `slottedfemmprob_radial`, 12-pole / 36-slot design,
  from `radial_machine_static_case.m` with `SolveMethod = xfemm_legacy` and
  `RotationMethod = MagnetRedraw`.
- Design/options: `NWindingLayers = design.CoilLayers`,
  `SplitSlot = (CoilLayers == 2) && (yd == 1)`, `CoilCurrent = zeros(Phases,1)`,
  and the `MagFEASim` region mesh sizes passed by the generator.

## Generated files

- `data/radial_machine_redraw_01.fem` .. `_10.fem` — independently drawn and
  meshed (MagnetRedraw) at `positions = linspace(0, 1, 10)` pole pitches.
- `data/radial_machine_sliding.fem` — one AGE/sliding-mesh machine at position 0.
- `data/radial_machine_tiled.json` — the tiled-magnetic model used by the
  instanced-mesh comparison (see below).
- `data/positions.txt` — the ten pole-pitch fractions.

## Tiled-machine fixture

`generate_tiled_machine_fixture.m` (this directory) decomposes the same
12-pole / 36-slot design into one 60-degree pole-pair rotor tile repeated six
times and one 10-degree slot tile repeated 36 times, coupled only through the
air-gap element. The air gap is split at one third and two thirds of the gap,
matching the AGE arc radii of the full-sector sliding model, so each tile
carries one smooth AGE arc. The rotor tile naturally contains the N/S pair, so
no per-instance magnet override is needed; the stator tile's two coil layers
are connected to the other slots' phases by per-instance circuit and turn-scale
overrides embedded in the JSON.

The generator adds the required materials and boundary properties per tile,
merges the collinear radial seam segments into one straight segment per edge
(Tangle splits it at the retained vertices), and marks the gap-facing arcs as
the AGE boundary. `meshTiledModel` applies the JSON's per-instance overrides
when it places the instances. The rotor tile uses `MagArrangement = 'NN'`, the
same default the redraw/sliding fixtures use; `'NS'` produces the same N/S pair
with the opposite polarity assignment and flips the vector potential.

`Test_radial_machine_tiled_methods.m` compares the tiled model with the redraw
and sliding fixtures:

- Winding flux linkage is a small difference of large cancelling
  `Turns * intA / area` terms; the tiled full-machine sums cancel by another
  order of magnitude relative to the sector, so the comparison uses an absolute
  tolerance of `2e-6` (above the documented `~1.3e-6` residual).
- Coil flux density is compared relatively (3%) and matches to a few percent.
- Cogging torque is the weighted-stress-tensor torque over the rotor regions
  (`blockintegral(22)`), normalised as in `feasim_RADIAL_SLOTTED`. It is
  mesh-sensitive, so the tiled-versus-sliding comparison uses a 35% relative
  tolerance.
- Vector potential is sampled at a fixed set of points in the two meshed
  air-gap halves (`radial_machine_sample_points.m`); the comparison removes the
  gauge-dependent mean of each sample set and uses a 5% relative tolerance.

The legacy redraw's detailed vector potential and torque do not reproduce the
sliding session at non-zero rotor positions (they agree exactly at position 0),
so torque and vector potential are compared against the sliding session, which
shares the tiled model's AGE mechanism. The redraw comparison keeps the winding
flux linkage and coil flux density checks.

## Sliding-versus-redraw field comparison

`Test_radial_machine_sliding_vs_redraw.m` compares the air-gap-element
(`SlidingMesh`) and full-redraw (`MagnetRedraw`) methods at several rotor
positions. These are different rotor-motion models and are not expected to agree
field-for-field:

- the AGE keeps the rotor and stator meshes fixed and applies the **relative**
  angle (`InnerAngle - OuterAngle`) at the air gap, so the solution is expressed
  with the rotor in its drawn frame;
- the redraw physically redraws the rotor magnet regions and re-meshes.

Sampling A on circles at 13.33 degrees shows this directly: the AGE's rotor iron
(`R = 0.040`), magnet (`R = 0.050`), and rotor-side gap (`R = 0.0568`) match the
redraw at 0 degrees (`corr >= 0.9998`), while its stator-side gap (`R = 0.0582`)
matches the redraw at 13.33 degrees (`corr = 1.000`). The stator-side observables
(winding flux linkage, coil flux density, stator-side vector potential) therefore
match; those are what the F4/F5 comparisons use. The mean-removed correlation of
the fixed air-gap samples compared directly at the same global angles is about
`1.0` at `0 deg`, `0.79` at `10 deg`, `-0.21` at `20 deg`, and `-0.05` at
`30 deg`, which is the expected rotor-frame difference rather than a defect.

The redraw is validated for the redrawn geometry: a fresh `NPolePairs = 2`
(120-degree) `MagnetRotation` model agrees with the checked-in 60-degree redraw
fixture to `corr = 0.999999` at position 5. The AGE assembly (`static2d.cpp`),
the AGE ring construction (`writepoly.cpp`), and the Tangle converter match the
original FEMM source (`fkn/prob1big.cpp`) term for term.

Two follow-ups remain: confirm the relative-angle invariance directly, and settle
whether torque is comparable across the two models (see the task tracker).

## Result schema and recorded quantities

`radial_machine_fixture_case.m` and `radial_machine_tiled_case.m` write
`schemaVersion = 4` with:

- `positions`, `fluxLinkage` (gauge-invariant winding flux linkage from
  opposing coil sides), `circuitFluxLinkage` (direct FEMM circuit flux
  linkage), `coilFluxDensity` (flux-density magnitude at the coil sample
  points), `torque` (weighted-stress-tensor cogging torque), `airgapTorque`
  (shared-contour air-gap torque), and `randomA` (vector potential at the fixed
  air-gap sample points).

Tolerances are justified from the redraw-versus-sliding comparison and are
stored beside the fixture comparison helpers.

## Torque integrals

Two torque integrals are available and they are not interchangeable:

- `torque` (`blockintegral(22)`) is the Henrotte weighted-stress-tensor torque.
  It solves a mesh-size-weighted Laplace mask over the selected rotor regions
  plus the surrounding air, then integrates `B` against the mask gradient over
  the selected elements only. It is strongly mesh-dependent: at position 0 the
  redraw and sliding have the same field (`corr = 1.0`) but give `0.429` and
  `0.113` respectively.
- `airgapTorque` is a shared-contour Maxwell-stress torque. For the sliding and
  tiled models it is the AGE's own mid-gap integral (`gapintegral`), evaluated
  at `R = (ri + ro)/2 = 0.0575 m`; for the redraw it is the sampled Maxwell
  integral on a circle at the same radius, scaled by the six tiles. The tiled
  and sliding models agree to about 10% (`-0.866` vs `-0.788` at position 5).
  The redraw differs (`-0.303` at position 5), but the redraw's sampled contour
  is itself mesh-sensitive, so the shared-contour comparison does not yet
  settle whether the AGE or the redraw torque is correct. The redraw cannot
  expose an AGE gap integral, and its air-gap is not split at `0.0575 m`.

`Test_radial_machine_sliding_vs_redraw.m` reports both the field correlation and
the shared-contour air-gap torque relative error without asserting them, so the
model difference is visible without hiding the flux/density signal.

## Regeneration

RNFoundry is a fixture-generation dependency only; ordinary CI consumes the
checked-in fixtures and never needs RNFoundry. To regenerate:

```matlab
addpath('/path/to/xfemm/mfemm');
addpath('/path/to/xfemm/mfemm/testing/radial_machine');
generate_radial_machine_fixtures('/path/to/rnfoundry', ...
                                 '/path/to/xfemm/mfemm/testing/radial_machine/data');
generate_tiled_machine_fixture('/path/to/rnfoundry', ...
                               '/path/to/xfemm/mfemm/testing/radial_machine/data/radial_machine_tiled.json');
```

The generator records no external revision in its output; update the RNFoundry
revision above whenever it is rerun.

## Known blockers

- The tiled-machine comparison is a single-position smoke test
  (`Test_radial_machine_tiled_methods`, default position 5). The tiled case
  accepts multiple position indices, but a full ten-position sweep costs about
  an hour because the tiled model is the full 360-degree machine.

## Investigation log (redraw versus sliding)

Two post-processing bugs were found and fixed while establishing this
comparison:

1. The in-memory post-processor used the solver's post-expansion series
   circuits, so a zero-current series circuit had no member labels and
   `fpproc::GetFluxLinkage` returned NaN. Fixed in
   `cfemm/fpproc/InMemorySolution.cpp`.
2. `loadfemmsolution` kept the surrounding quotes that `textscan` returns for
   `MagDirFctn`, so a `loadfemmfile`/`writefemmfile` round-trip wrote
   `""theta""`. The legacy redraw solve then evaluated a malformed
   magnetization-direction expression and produced a field roughly 2x wrong,
   which the winding-flux-linkage cancellation amplified to ~1000x. Fixed in
   `mfemm/loadfemmsolution.m`.

After both fixes the legacy redraw, the session redraw (Triangle and Tangle),
and the sliding session agree on the magnet, air-gap, and stator flux density
to within a few percent, and the `coil-region flux density` comparison passes.

The `coil flux linkage` comparison still exceeds its tolerance
(`max |delta| ~ 9.5e-7` against a `~1.5e-7` limit). The quantity is a small
difference of large cancelling `Turns * intA / area` terms (~2e-6 against
~0.14 terms), so it amplifies the remaining `MagnetRedraw`-versus-`SlidingMesh`
modelling difference. Running both sides through the same session/Tangle
backend still leaves a `~5e-7` difference, so the residual is the modelling
difference rather than the mesher or the post-processor.

Tolerance decision: the winding flux linkage is treated as a cancellation-
dominated observable and compared with an absolute tolerance of `2e-6`, which
covers the documented redraw-versus-sliding residual (`~9.5e-7`) and the
tiled-versus-reference residual (`~1.6e-6`). Coil flux density remains the
primary field observable and is compared relatively (3%). A more robust
winding-flux-linkage metric (for example a coil line integral rather than the
difference of block averages) is deferred to a future change.

## G5.5: periodic air-gap ring corrections

The compact 60-degree ring previously included both distinct, periodically
constrained seam nodes in its quadrature. It therefore used 121 elements for a
120-interval ring, and the rotation path also wrapped its stored samples at
360 degrees. The compact quadrature now uses one representative of the seam
pair while retaining the FEM periodic constraint. Both solver paths position
the ring over the period represented by the stored topology.

With the pinned fixtures and legacy solver, the 5-degree discrepancy fell
from 0.44225 to 0.03430 N m (conventional +0.01647, tiled -0.01783 N m).
That is still above the unchanged 0.00601 N m limit. At 0 degrees the
conventional/tiled difference remains 0.02549 N m (limit 0.00551 N m).
Matching only the AGE angular mesh controls in temporary copies did not
meet the zero-angle limit either.

The G5.5 CTest now uses an independently refined conventional input,
`data/radial_machine_sliding_g5_5.fem`. Regenerate it with
`python3 mfemm/testing/radial_machine/refine_g5_5_fixture.py`. The checked-in
source .fem and tiled JSON are unchanged. Both solve paths use the same
0.125-degree arc cap near the air gap, including the coupling arcs, and a
0.75 mm diameter-equivalent area cap on the adjacent region labels. The
mesher subdivides the conventional arcs slightly further (500 intervals
versus 480 for the tiled ring). This changes mesh controls only, not the
geometry, currents, materials, or acceptance limits.

The 0°, 5° and 15° checks are close to zero torque by symmetry. A 2.5° point
now also tests a nonzero physical signal. Separate diagnostic runs with
0.4 mm and 0.3 mm region caps also passed the three original symmetry points;
the residual is not monotone across every refinement, so these are numerical
checks rather than a claim of exact mesh convergence. PETSc keeps its default
solver configuration and is tested independently by CI.


## Issue #81: preserved coarse PETSc convergence reproducer

`data/radial_machine_tiled_issue81_coarse.json` is a byte-for-byte copy of
`radial_machine_tiled.json` at pre-refinement commit
`e5130a11079941b4910bb1e7fca94d0e29745caf` (also present at the PR #80 base
`9a80b040b445e8e0297aa672b5dacf021aba0a49`). Git blob:
`3bbb431f0b202faf9fe1b28250cbb663dec32197`. Do not regenerate or refine it.
This preserves the original mesh *inputs*, not a serialized Tangle mesh.
The CI Tangle revision remains pinned by the existing workflow.

The dedicated CTests use the original 1-degree AGE arc caps, original area
and minimum-angle controls, Tangle, the original 60-degree sector and
zero phase currents. They bypass both `refineCoggingTileMesh` and the
independently meshed sliding-model comparison. They retain the same
native/materialized matrix, RHS, residual, field, flux, energy and torque
checks as G5.5. The sweep is 0 -> 5 -> 15 degrees on reused sessions; the
cold control starts at 5 degrees in a fresh process. Independent materialized-only and native-only sweep CTests also record
solve completion and nonlinear assembly counts without running equivalence
or post-processing assertions, so one path cannot hide the other's failure.
The 60/61-interval
guard permits the historical seam off-by-one only to allow an A/B diagnostic.

Run both on a PETSc-enabled build (unset any diagnostic KSP/PC overrides):

```sh
ctest --test-dir build -R native_machine_issue81_coarse -V
XFEMM_SOLVER_BACKEND=petsc ctest --test-dir build -R native_machine_issue81_coarse -V
```

No KSP override, fallback, expected-failure flag or relaxed physical
tolerance is used. The CI PETSc job executes both tests with default PETSc
and also with legacy. A failing coarse solve is a real failure even if the
refined G5.5 test succeeds.

### Controlled AGE A/B experiment (completed)

The original zero-current PETSc failure at 5 degrees is documented in
[issue #81](https://github.com/crobarcro/xfemm/issues/81) and
[run 45246168188](https://github.com/crobarcro/xfemm/actions/runs/45246168188).
The AGE correction is commit
`5233272ff68cbc7d2b30dfd92c7fe88d44f53ace`. It removes the duplicate
periodic endpoint from the quadrature and wraps the compact ring over its
stored sector instead of 360 degrees.

First run the coarse tests on this corrected revision and record the
mesh counts, per-angle outcomes, KSP convergence reasons/iterations where
available, residuals and torque. To isolate causation, repeat on a
disposable worktree with only the five production-file changes from that
commit reversed (do not reverse the regression tests or alter the fixture).
For example, with the historical commit available locally:

```sh
fix=5233272ff68cbc7d2b30dfd92c7fe88d44f53ace
git diff "$fix^" "$fix" -- \
  cfemm/libfemm/mesh/InstancedMesh.cpp \
  cfemm/libfemm/CAirGapElement.cpp cfemm/libfemm/CAirGapElement.h \
  cfemm/fsolver/FSolverAnalysisBackend.cpp cfemm/fsolver/native_static2d.cpp \
  | git apply --reverse --check
# Only in the disposable worktree, if the check succeeds:
git diff "$fix^" "$fix" -- \
  cfemm/libfemm/mesh/InstancedMesh.cpp \
  cfemm/libfemm/CAirGapElement.cpp cfemm/libfemm/CAirGapElement.h \
  cfemm/fsolver/FSolverAnalysisBackend.cpp cfemm/fsolver/native_static2d.cpp \
  | git apply --reverse
```

Build only the machine test target on the control worktree with the
same toolchain, PETSc build and Tangle pin; run the same CTests. Do not
merge or ship the reverted solver. If reverse application conflicts, use
the immediate parent and corrected commit with the same test harness
backported, or explicitly resolve the production-only inverse change.
Verify all other inputs match. A corrected pass plus a reproduced
pre-fix KSP failure is the causal evidence; green refined CI alone is not.
The original CG+ILU suitability question is separate from this particular
reproducer. Do not close #81 until the results are recorded.


## G5.7a balanced excitation

The same pinned windings are used without changing any circuit assignment:
the two sides in each slot have signed turns +200 and −200, and the phasing
per three slots is 1, 3, 2 in both layers. Zero sum of the three phase
currents and zero net signed turns in each phase are checked independently.
These are instantaneous phase currents in amperes, not RMS currents.
The opposite sides and three-slot repetition also mean the fixture's
loaded excitation should not be labelled as fundamental d/q current for
the six-pole-pair rotor. The test uses two well-defined phase-vector angles
instead, retaining the actual pinned winding.

At 5° the fixed-angle sequence is zero, 0.125 A peak, 1.25 A peak, and 5 A
peak, with phase vector `(I, -I/2, -I/2)`. The effective peak ampere-turns
per driven side are 25, 250, and 1000 A·turn. At 12.5° mechanical, a
reversed, quadrature phase vector changes which winding carries the
current. A conventional Triangle mesh of the checked-in sector gives
coil-side areas of about 52 mm². The three drives are thus approximately
0.48, 4.8, and 19 A/mm² spread over each coil pack, or about 0.8, 8,
and 32 A/mm² at the design's 0.6 copper fill factor. The middle case is a
representative instantaneous load, not a verified continuous rating, and
the highest current is a magnetic stress case, not a thermal operating
recommendation. The 36 AWG material is the fixture's FEMM conductor model,
not a source for a thermal rating.

[Hosted run 48620140317](https://github.com/crobarcro/xfemm/actions/runs/48620140317)
passed the standard driven point and all five full-ring states with legacy
and default complex PETSc 3.19.6. Across the 201,006 nonlinear steel
elements, the 5 A response was 0.211 T RMS and the departure from linear
extrapolation was 10.14 mT RMS with either backend. The worst same-mesh B
differences over the full-ring sweep were 3.50e-11 T (legacy) and
1.81e-9 T (PETSc). The largest force/torque differences were
4.46e-11 N / 3.37e-12 N·m (legacy) and 2.08e-9 N / 1.89e-10 N·m (PETSc).
Both reused the topology and ordering through the fixed-angle current
changes. The full run, including diagnostics, took 16m58s and 12m44s
respectively on the hosted runner (about 0.86 and 1.41 GiB peak process RSS).
These are same-mesh passes, not independent physical agreement.

The high-current check compares the steel B response at fixed angle with
the linear extrapolation from the middle current. The weighted-stress
rotor and Lorentz winding loads are evaluated on separate selections
using the same two independent solves. Neither loaded mode reads the
zero-current sector `.fem`; a matched independent model is G5.8.

```sh
data=mfemm/testing/radial_machine/data
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_tiled.json" --excited
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_tiled.json" --excited --single
ctest --test-dir build-g56 -R '^native_machine_g5_7_full_balanced$' -V
```

The first command drives a five-point sector sweep. The second drives a
single loaded point in standard CI. The opt-in CTest uses the complete
360° machine. Set `XFEMM_SOLVER_BACKEND=petsc` on a PETSc-enabled build
to repeat with default PETSc. The older `--excited` diagnostic (0°, driven
5°, driven 15°) also converged locally on the corrected master with
PETSc 3.15.5, without a solver override. It skipped the independent
physical comparison and did not qualify a loaded 360° machine.


## G5.7b independent slot excitation

The full-ring test gives both signed sides of stator slot 0 their own
series circuit, leaving the opposite turns (+200 and −200), slot
geometry, magnetization, and all other circuit assignments unchanged.
At 5° the baseline is electrically equivalent to balanced operation
with phase 1 at +1.25 A. The second solve reverses only the slot-0
current to −1.25 A, a change of 500 A·turn on each side, with opposite
signs. Compare changes in B in that slot with the unchanged slot one
pole-pair away, in addition to the full same-mesh comparisons. The
explicit circuit metadata and the distinct logical node IDs are
checked, and the ring has no periodic field constraints.

The [full-ring sweep](https://github.com/crobarcro/xfemm/actions/runs/48621623177)
passed the strict same-mesh gates under legacy and default PETSc.
The [nonlinear local-state repeat](https://github.com/crobarcro/xfemm/actions/runs/48625936024)
also passed on both. The maximum B-vector change in the changed slot
was 51.08 mT versus 2.52–2.53 µT at the undriven witness. The RMS
change in element secant relative permeability in the driven slot's
nonlinear steel was about 143.8, versus 2.26 at the witness. These
measurements demonstrate separate field and nonlinear material states
on geometrically identical templates. The two paths still matched on
the same mesh, topology and order were reused, and the native solver
did not materialize geometry.

The standard compact test does not require a second checked-in
fixture. It uses the existing test's rotatable annular templates with
two sides of an auxiliary series winding in opposite stator instances.
Increasing its current from 0 to 4 A produced a 10.3 mT local B change
versus 0.049 mT at an undriven witness in the legacy test. The strict
same-mesh A, matrix/RHS, independently calculated residual, and
element B/H checks also run with default PETSc. No remeshing or
reordering occurs when the auxiliary current changes.

```sh
ctest --test-dir build -R '^native_machine_g5_7_compact_asymmetry$' -V
ctest --test-dir build-g56 -R '^native_machine_g5_7_full_asymmetry$' -V
```


## R1 relative-angle invariance

The synthetic periodic and closed-ring test gives both rings nonuniform
current drive so that AGE coupling has a nontrivial torque signal. The
meshes remain in their respective drawn coordinate frames. With
Δ = 3.7°, compare (Δ, 0), (2Δ, Δ), (0, −Δ) and (Δ+360°, 0).
Check materialized/native matrix and B/H parity at each state, and
compare gauge-aligned A, energy/coenergy, and AGE torque against the
original angle specification separately on each path.

A common fractional shift moves both rings relative to the discrete
annular interpolation grid. The results need not be bit-identical
between different fractional stencils. The measured maximum A change
is 4.21e-9 Wb/m (about 3.2e-6 of scale) and the largest torque change
is under 0.3% on the tested ring. A whole 360° wrap leaves the grid
unchanged and is checked at a roundoff-scale tolerance (observed maximum
1.2e-14 Wb/m). Both legacy and default PETSc passed locally and in
[hosted run 48626706537](https://github.com/crobarcro/xfemm/actions/runs/48626706537). The test
does not apply a common rigid rotation to the mesh coordinates when
comparing the values in their respective drawn frames.

## R2 virtual work and redraw contour

Run the zero-current materialized-sector diagnostics using the standard
solver settings:

```sh
data=mfemm/testing/radial_machine/data
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_tiled.json" --virtual-work
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_tiled.json" --virtual-work --refined
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_redraw_05.fem" --redraw-contour
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_redraw_05.fem" --redraw-contour --refined
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_redraw_05.fem" --redraw-contour --finest
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_tiled.json" --virtual-work --refined 13.333333333333333
```

For a fixed zero winding current, use the negative angle derivative
of stored magnetic energy, including the PM's coercivity offset and
the annular AGE energy. This uses the nonlinear steel B-H law rather
than differentiating `BlockIntegral(17)` alone, which is not the PM
fixed-current virtual-work functional. Convert angle steps from
degrees to radians before differentiation. Sector block energy and
weighted-stress torque are multiplied by six; the AGE harmonic
integrals already give full-ring values.

At 2.5°, default PETSc on the as-authored 60° tiled sector gave AGE
torque −1.33852 N·m and weighted stress −1.40485 N·m. The G5.5-refined
near-gap mesh gave −1.26056 and −1.24952 N·m. Central differences gave:

| Half step | As-authored −dW/dθ (N·m) | Refined −dW/dθ (N·m) |
| --- | ---: | ---: |
| 0.25° | −1.35682 | −1.28825 |
| 0.125° | −1.36663 | −1.28922 |
| 0.0625° | −1.37331 | −1.28951 |

The refined step study is stable, and its virtual-work result is
within about 2.3% of direct AGE Maxwell stress at this point. The
remaining difference includes discretization and the harmonic
mid-gap approximation for energy. The change between meshes exceeds
the refined step-size effect. This is evidence for AGE torque on
that model, not a full nonlinear PM torque convergence proof.

For the independent redraw at 13.333°, the same solved field gave very
different Maxwell-stress torques on circles within the air gap. At
57.5 mm and 3840 points, the unsmoothed field gave −1.44 N·m and the
smoothed field +2.21 N·m. Across the five sampled radii the unsmoothed
estimate ranged from −6.99 to +2.47 N·m; weighted stress was −0.984 N·m.
Increasing angular samples did not resolve the radial spread.

At the same 13⅓° mechanical angle, the two independently refined
redraw meshes (33,867 and 51,138 nodes) gave weighted stress
−0.78935 and −0.79014 N·m. Their near-gap arc/diameter caps were
0.05°/0.25 mm and 0.025°/0.175 mm. In contrast, the unsmoothed
mid-gap contour changed from −0.84683 to −1.34538 N·m and the
smoothed contour from −0.97511 to −0.82753 N·m. On the G5.5-refined
AGE sector, the fixed-current virtual-work value was −0.78642 N·m
(0.125° half step) versus −0.77045 N·m AGE stress and −0.75518 N·m
weighted stress. The as-authored AGE gave −0.87024 N·m virtual work
versus −0.83686 N·m AGE stress at the same position.

The independently refined redraw weighted-stress values agree with
the refined AGE virtual-work estimate to within 0.5%. Direct AGE
stress differs from its virtual-work estimate by about 2%. This
explains the original pinned redraw-contrast discrepancy: the
sampled contour is not a converged reference, while two physically
different torque evaluations give consistent results. Keep the
redraw contour diagnostic, but do not use it as a torque gate.
This disposition is specific to R2's original sector discrepancy;
it does not settle full-ring weighted-stress or near-zero torque
comparisons in G5.8.
