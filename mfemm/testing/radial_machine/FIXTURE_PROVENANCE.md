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

The checked-in v1 JSON preserves the original area limits and benchmark
mesh. The current generator writes v2 with the MFEMM block diameters.
Use a separate output file for new runs. See the [mesh-size migration
notes](../../../docs/native-session-options.md#block-mesh-size).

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
                               fullfile(tempdir(), 'radial_machine_tiled_v2.json'));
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

This is the independent sector torque comparison tracked by
[#82](https://github.com/crobarcro/xfemm/issues/82) and qualified by
the refined G5.5 regression in [PR #80](https://github.com/crobarcro/xfemm/pull/80).
It is distinct from both the coarse convergence reproducer (#81)
and the independent full-ring qualification (G5.8).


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
reproducer. The [recorded closure](https://github.com/crobarcro/xfemm/issues/81)
used the unchanged 1° fixture and default PETSc settings. The corrected
build converged at all three angles with 60 AGE intervals. Reverting just
the production corrections gave 61 intervals and `DIVERGED_ITS` at
5° and 1,000 iterations. [Coarse regression CI](https://github.com/crobarcro/xfemm/actions/runs/47655053215/job/146099461868)
also passed the two independent convergence runs, parity sweep and cold
5° control. This closes the original sector reproducer only.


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


## G5.8 conventional 360° sliding reference

`data/radial_machine_sliding_full.fem` is drawn directly by the pinned
RNFoundry `slottedfemmprob_radial` at `NPolePairs = 6`, `Position = 0`,
and `DrawingType = 'SlidingMesh'`. It does not copy or materialize any
tiled mesh. It uses the same two-slot layers, signed ±200 turns and
circuit order, 1117 steel curve and NdFeB magnet, 88.9 mm depth, and
radii 57.1667 and 57.8333 mm. The generator requests the full drawn
geometry, not a periodic 60° sector. The one unused format-4 boundary
property is not attached to any segment or arc; the meshed reference
has zero periodic node constraints.

The full redraw routine leaves a `<No Mesh>` label in the bore. The
XFEMM writer omitted that label's record but included it in the label
header count, producing a malformed input. This generator relocates
it to the FEM hole list and supplies the missing seed for the closed
AGE annulus. The annulus seed comes first because pinned Tangle left
1,100 unassigned triangles in the annulus when the two seeds were
reversed. With the documented order Tangle gives 101,773 nodes,
201,717 elements, 550 AGE intervals and zero unassigned elements.
This was a fixture/meshing failure, not a KSP failure. No hole is
introduced in an iron, magnet, coil or modeled air region.

From XFEMM's root, with the check package `matlab-octave-input-checking`
and pinned RNFoundry MEX winding dependency available:

```matlab
addpath('/path/to/matlab-octave-input-checking');
addpath(genpath(fullfile(pwd, 'mfemm')));
addpath(genpath('/path/to/rnfoundry'), '-end');
rnfoundry.em.test.ensureLegacyWindingLayout();
generate_radial_machine_fixtures('/path/to/rnfoundry', ...
    fullfile(pwd, 'mfemm', 'testing', 'radial_machine', 'data'), true);
```

The ordinary sector generator path and original coarse reproducer
are unchanged. The full-ring geometry uses RNG seed 0 for group IDs.
Octave 10.1.0 regenerated the checked-in fixture byte for byte
(SHA-256 `8e1b9ace13d38c3600ec1527cc5eaafd96c123af7dc399a19fa4c986118c1cd3`).
The independent comparison is an opt-in CTest, not part of ordinary
CI. The qualification CTest applies the validated rotor and stator
size caps to the checked-in drawing with Python only. The unrefined
comparison is retained as a separate opt-in mesh study. At runtime both signed
sides of slot 0 are assigned to
the same auxiliary circuit in all models; it carries the phase-1
current until deliberately reversed in the last state. This changes
only the drive and not the geometry. Compare the actual independent
fields and physical observables, including coil-area RMS B, not raw
mesh indices. The provisional full-ring checks require validation
and refinement before closing G5.8.

```sh
cmake -S cfemm -B build-g58 -DCMAKE_BUILD_TYPE=Release -DXFEMM_ENABLE_EXTENDED_MACHINE_TESTS=ON
cmake --build build-g58 --target native_machine_g5_5_test
ctest --test-dir build-g58 -R '^native_machine_g5_8_independent_full$' -V
# To reproduce the as-authored sensitivity failure, configure with
# -DXFEMM_ENABLE_G58_AS_AUTHORED_STUDY=ON and select
# '^native_machine_g5_8_independent_as_authored$' instead.
```


### Initial independent comparisons and refinement

The corrected conventional mesh converged under local default complex
PETSc 3.15.5 at 2.5°, giving AGE torque −1.35307 N·m. At 0° the
three-path comparison gave +0.01188 N·m conventional and +0.01097
N·m tiled, but **did not pass** the provisional physical gates.
With either tiled solver path, the largest point-sampled gap B
difference was 0.137 T (0.0156 T RMS) versus a 0.0547 T peak cap.
Rotor weighted-stress torque differed by 0.118 N·m and resultant
force components by up to 0.145 N. The strict native/materialized
physics comparison passed. This separates the cross-mesh differences
from a compressed-solver error at the same operating point.

The coil-area RMS B comparison at 0° differed by at most 0.170 mT
with an 8.28 mT peak scale, satisfying the 3% test with the existing
0.1 mT absolute floor. On the G5.5 refined sector at 5°, the fixed
point comparison differed by 0.218 mT on a 3.64 mT scale, while
coil-area RMS B differed by only 0.0912 mT on an 8.56 mT scale.
The latter passes 3% even without the floor. The area integral is
not sensitive to the triangle edge or point interpolation at the
coil sample. This comparison does not remove the existing 12%
point-B gate. It provides a separately measured field observable
under a justified 3% gate.

Run the matched near-gap refinement with:

```sh
data=mfemm/testing/radial_machine/data
python3 "$data/../refine_g5_5_fixture.py" "$data/radial_machine_sliding_full.fem" \
  /tmp/radial_machine_sliding_full_refined.fem --arc-degrees 0.25
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_tiled.json" \
  --independent-full /tmp/radial_machine_sliding_full_refined.fem 0.25 0.00075
```

Both paths use the same caps but still draw and mesh independently.
The matched variants follow G5.5 and set the tiled minimum triangle
angle to the conventional value (15° rather than the pinned tiled
30°). This controls quality across the two paths at that level but
does not isolate the effect of the tighter near-gap mesh. The finer
`--cogging-only --keep-tiled-min-angle` run retains the original
quality setting of each mesh while changing the arc and area caps.
The harness checks the actual AGE interval counts rather than
assuming that matched caps produce identical discretization. None
of the above evidence warrants relaxing a failing physical tolerance.


[Run 48624162936](https://github.com/crobarcro/xfemm/actions/runs/48624162936)
completed all four states under both backends with converged independent
solves and passing same-mesh comparisons, but the independent physical
acceptance failed on both. The full-ring nonzero 2.5° cogging point
gave −1.35307 N·m conventional and −1.33852 N·m tiled in default PETSc.
At loaded 5°, however, the independent AGE torques differed by about
0.0358 N·m, with opposite signs near zero. The independent slot change
was measurable on both meshes: 3.309 mT conventional versus 3.249 mT
tiled in the change of coil-region RMS B. This is a different observable
from the peak vector change reported in G5.7b.

The 0.25°/0.75 mm refinement matched the AGE rings at 1,440 intervals
([run 48625409546](https://github.com/crobarcro/xfemm/actions/runs/48625409546)).
For default PETSc it removed the loaded 5° AGE torque failure and
reduced the worst gap B error from 0.139 to 0.115 T, and the worst RMS
gap B error from 0.0160 to 0.0113 T. It did not meet the peak B/H
limits. Weighted-stress force/torque disagreement did not converge
monotonically and the zero-current coil RMS B comparison exceeded
3% on this mesh level. The maximum independent per-material area
difference was 5.27e-5 relative on the as-authored meshes and 3.97e-6
after refinement, split by rotor and stator. There is no missing
air, coil, magnet or steel volume of the size needed to explain the
differences. The material curves, gap radii, depth and applied
currents are checked directly.

These data rule out a default-PETSc convergence failure as the
cause of the missed physics gates, and they show that matching the
AGE angle cap alone is insufficient. Disagreement in gap B/H is
localized (RMS is an order of magnitude lower than the peak).
These comparisons do not yet isolate the weighted-stress error
near cancellation or justify a larger tolerance. G5.8 remains open.


At 0.125°/0.4 mm with the 15° matched minimum angle
([run 48628671497](https://github.com/crobarcro/xfemm/actions/runs/48628671497)),
the two cogging points converged under both backends. The conventional
mesh had 133,497 nodes and 3,000 AGE intervals versus 2,880 tiled
intervals. Coil-area RMS B returned below 3% at both angles. At 2.5°,
default PETSc gave −1.2730/−1.3024 N·m conventional/tiled AGE torque
and −1.2885/−1.2774 N·m weighted-stress torque. Both torque checks
also met their limits at 0°. The 2.5° maximum rotor-force error
was still 0.269 N, against a 0.140 N limit. The largest B component
difference was still 0.0786 T, against a 0.0518 T limit at 2.5°.
It was the same `By` sample (r = 58.15 mm, 283.75° in the stator's
drawn coordinates) at both angles and with legacy or PETSc. The
pattern is localized to a repeatable physical sampling point, not
to a nonlinear or linear convergence event. This finer cogging
study did not rerun loaded points.

The final 0.125°/0.4 mm control held the tiled minimum triangle angle
at its original 30° and left the conventional mesh unchanged
([run 48629658163](https://github.com/crobarcro/xfemm/actions/runs/48629658163)).
Both backends converged and passed the strict same-mesh checks.
Peak near-gap B and H, coil RMS B, and both torques met their
independent limits at 0° and 2.5°. At 2.5°, the PETSc peak B error
fell to 0.05152 T against its unchanged 0.05185 T limit (0.00985 T
RMS), and the largest component error in the reconstructed AGE
mid-gap field was 0.00452 T. Keeping the original triangle-quality
setting matters even at the same angle cap and AGE interval count.

Rotor weighted-stress force still failed on both backends at both
angles. At 2.5° its maximum component error was 0.269 N against a
0.140 N limit. On the same PETSc solution, the direct AGE force was
approximately (+0.02579, −0.02234) N conventional versus (−0.44,
−1.02) µN tiled. At zero current the physical repeat of the geometry
and magnetization predicts zero net rotor force, without imposing
periodic field constraints on either mesh. The direct AGE result
shows nonzero conventional-mesh force imbalance and substantially
less sensitivity than weighted stress. It does not establish that
the entire weighted-stress discrepancy is a post-processing error.

The earlier four-state tests supply a second force diagnostic. At
5°, subtracting the balanced reference on the same mesh from the
slot-reversed case gives a weighted-stress X-force change of
−0.1480/−0.1438 N (conventional/tiled) as authored and
−0.1479/−0.1437 N after 0.25° refinement, even though their
absolute force comparisons failed. This is evidence of a
mesh-dependent baseline imbalance, not grounds for replacing the
absolute gate with a difference. A follow-up should vary the
conventional mesh realization and stress integration on the same
solutions, then rerun the four-state suite. The fine control only
covered cogging. G5.8 and Stage 5 remain open.

### Separating field error from stress integration

The opt-in `--probe-full-force` command solves only the independent
conventional model, then compares force estimators on that one field.
It does not change the main four-state pass/fail checks. The reconstructed
AGE field is integrated directly over a full circle using explicit
Cartesian Maxwell traction, independently of the harmonic force formula.
The same solve also supplies circular contours in the meshed rotor and
stator air and the default and two continuous FEMM weighting masks.
The [FEMM weighted-stress derivation](https://femm.info/doku/doku.php?id=weightedstresstensor)
explains why the default rounded mask integrates across a narrow row of
mesh elements instead of averaging the full air region.

```sh
data=mfemm/testing/radial_machine/data
python3 "$data/../refine_g5_5_fixture.py" "$data/radial_machine_sliding_full.fem" \
  /tmp/radial_machine_full_fine.fem --arc-degrees 0.125 --diameter-m 0.0004
XFEMM_SOLVER_BACKEND=petsc cfemm/bin/native_machine_g5_5_test \
  "$data/radial_machine_tiled.json" --probe-full-force /tmp/radial_machine_full_fine.fem 2.5 0
# Add --triangle to independently change the conventional triangulator.
```

For the 133,497-node fine conventional model at 2.5°, default complex
PETSc 3.15.5 converged. Direct integration and the harmonic API agreed
to better than 1e-10 N in both force components, at (+0.02579, −0.02234) N.
An unsmoothed meshed-air circle at r = 57.05 mm gave (+0.02627, −0.02318) N.
At r = 56.90 mm the same procedure gave (+0.2164, −0.2974) N. The
default mask gave (−0.2689, +0.2153) N while the continuous Laplace mask
gave (−0.1600, −0.0568) N. None of these post-processing choices changes
the nonlinear solution. The small harmonic/quadrature difference
rules out a force-harmonic sign or scale error for this operating point.

Keeping the 3,000 conventional AGE intervals and refining only the
rotor-side air labels from 0.40 to 0.25 mm increased the mesh to 142,056
nodes. The default weighted-stress force became (+0.13393, −0.03789) N.
It still misses the original 0.12009 N maximum-component limit at
2.5° relative to a near-zero resultant. Direct AGE and the unsmoothed
57.05 mm circle stayed much closer to zero, at (+0.04949, −0.02762)
and (+0.04744, −0.03486) N respectively. The independently changed
Triangle mesh (172,118 nodes) gave (+0.2927, −0.3147) N by the default
mask and (−0.01692, +0.05708) N from AGE. It only produced 550 AGE
intervals and is not a controlled alternative at the same gap
resolution. These data isolate important mesh and contour effects.
They do not justify replacing the default force gate.

Further 2.5° zero-current controls under default complex PETSc used
the same AGE angles and 3,000 conventional intervals:

| Conventional mesh control | Nodes | Default mask Fx, Fy (N) | Harmonic AGE Fx, Fy (N) |
| --- | ---: | ---: | ---: |
| Fine, 15° minimum | 133,497 | −0.269, +0.215 | +0.0258, −0.0223 |
| Rotor air 0.25 mm | 142,056 | +0.134, −0.038 | +0.0495, −0.0276 |
| Rotor air 0.20 mm | 149,993 | +0.087, −0.297 | +0.0301, −0.0296 |
| Two unmarked concentric air-mesh guides | 137,661 | +0.041, +0.258 | +0.0593, −0.0373 |
| Fine, 30° minimum | 334,027 | −0.112, +0.071 | +0.0157, −0.0236 |
| Graded outer rotor-air band, 50 µm | 167,683 | +0.02285, −0.00006 | +0.03639, −0.01844 |

Changing the default mask's support changes even the sign of the
cancellation residual. The finer rotor-air size is not monotonically
better. The 30° conventional minimum meets the existing component
limit at this one location (0.112 N versus 0.117 N) using the **default**
mask. Its independent four-state run is the qualification, not this
single reference solve.

The graded mesh adds two ordinary, unmarked circular mesh edges inside
the conventional rotor-side air and leaves Air on both sides of each
edge. There are no new boundary conditions, field constraints, circuit
labels, or magnetic materials. Its outer guide radius is 56.99 mm and the
outer band's mesh diameter is 50 µm. The default rounded mask uses
element weights proportional to the square root of the local prescribed
area. The smaller outer-band weight increases the mask gradient there,
placing its 0.5 level in the smooth, densely meshed part of the rotor air
near the coupling ring. This changes the mesh, not the default force
formula. The first local control met the original force gate by a wide
margin. The full-ring suite still checks the very same default mask
and does not substitute the AGE force or a continuous mask.
On the combined mesh generated below, local default PETSc at 2.5°
gave (+0.03510, +0.02680) N with default weighted stress and
(+0.04347, +0.00823) N with AGE. The outermost element centroid with a
nonconstant default mask moved from 56.879 mm to 57.090 mm. These
results verify that the grading moves the stress support rather than
merely changing the reported force or its threshold.
An independent local PETSc robustness control changed the guide phase
from 0.7° to 1.9° and tightened the outer band from 50 to 40 µm. Its
203,343-node mesh gave (+0.05552, −0.04209) N with the default mask
and (+0.05665, −0.04161) N with AGE at 2.5°. The default mask support
extended to 57.127 mm. Both graded meshes meet the unchanged one-point
force limit. The exact combined 50 µm fixture also preserved the
asymmetric 5°/1.25 A force locally, with default weighted stress
(−0.10094, +0.01257) N and direct AGE stress (−0.09119, −0.01500) N.
These single-reference solves do not replace the complete comparisons.

The [first fine four-state run](https://github.com/crobarcro/xfemm/actions/runs/48634089524)
passed all same-mesh gates and all independent torque, linkage and energy
gates under legacy and default PETSc. At loaded 5° the independently
sampled stator-air error was 0.05394 T against a 0.05024 T limit in
both balanced and slot-reversed states. The sample was the Y component
of B at r = 58.15 mm and 293.75°.
The default weighted-stress force still missed its absolute gate, but
the asymmetric direct AGE force was (−0.1293, −0.0340) N conventional
versus (−0.1432, −0.0125) N tiled. This distinguishes the loaded stator-side
point-field error from the much larger rotor-force integration error.
There is no change to the sampling points or tolerances in the follow-up.
The [ungraded-guide PETSc control](https://github.com/crobarcro/xfemm/actions/runs/48635084014)
met the existing B/H gates at all four points (worst loaded B error
0.04776 T against a 0.04982 T limit), while the default force still
missed at all four. An independent remesh can change triangles on
both sides even when only the rotor geometry is given mesh guides.
That result is not evidence that a rotor refinement alone controls
the stator-side field interpolation.
The [100 µm rotor-only refinement](https://github.com/crobarcro/xfemm/actions/runs/48638023894)
passed all four default rotor-force comparisons under both backends
without any mesh guides.
Tightening only the rotor air reduced its maximum force error to below
0.084 N. The loaded B error remained 0.05385 T against a 0.05023 T limit,
at the same stator sample. This isolates the outstanding loaded B/H
error from rotor-side force discretization. The control with both
smaller air collars tests the simpler geometry without mesh guides.

The [matched 30° quality control](https://github.com/crobarcro/xfemm/actions/runs/48637559347)
met every independent gate except the default 0° force under both
backends. At 0° the force error was 0.1266 N against 0.1190 N.
The worst point B error over the four operating points fell to
0.01785 T. At the independently loaded 5° point it was 0.01706 T
against 0.04891 T. Increasing triangle quality can fix the sampled
fields without settling the weighted-stress cancellation error.
The matched stator refinement tightens the air labels within 57.8–60 mm
to 125 µm on both independent meshes and leaves the AGE angle cap at
0.125°. The [matched-stator PETSc control](https://github.com/crobarcro/xfemm/actions/runs/48639484856)
with both minimum triangle angles at 30° lowered the loaded peak B
error to 0.01134 T against a 0.04871 T limit. B/H and both torques
met their limits at all four points. The default rotor force still
missed at the first three states, for example 0.13490 N against
0.12024 N at balanced 5°. The rotor-only and stator controls therefore
address different quantifiable errors.

```sh
data=mfemm/testing/radial_machine/data
python3 "$data/../refine_g5_5_fixture.py" "$data/radial_machine_sliding_full.fem" \
  /tmp/radial_machine_full_graded.fem --arc-degrees 0.125 --diameter-m 0.0004 \
  --rotor-air-guide-phase 0.7 --outer-rotor-air-diameter-m 0.00005 \
  --stator-air-diameter-m 0.000125
cfemm/bin/native_machine_g5_5_test "$data/radial_machine_tiled.json" --independent-full \
  /tmp/radial_machine_full_graded.fem 0.125 0.0004 --keep-tiled-min-angle \
  --stator-air-diameter-m 0.000125
```

The [graded four-state run](https://github.com/crobarcro/xfemm/actions/runs/48639694900)
passed the unchanged same-mesh checks and every independent physical
gate at 0°, 2.5°, balanced loaded 5°, and slot-reversed loaded 5° with
both legacy and default PETSc. The
independent mesh had 185,602 nodes and 364,475 elements, and the two
tiled paths had 304,968 nodes, 602,304 elements and 42 instances.
At 2.5° the independent/tiled AGE torques were −1.24515/−1.23955 N·m
and the weighted-stress torques were −1.26223/−1.25418 N·m. Across the
four points the largest B error was 0.01929 T (0.00284 T RMS at that
point), and the largest weighted-stress force component error was
0.08240 N. The independent and tiled slot-field changes were 3.3183
and 3.2486 mT. The largest direct AGE force component error was
0.06292 N, and reversing the slot changed the force by about 0.148 N
on the independent mesh, versus 0.144 N on both tiled paths. This
run used default complex PETSc 3.19.6 with convergence logging only.
All 128 reported linear solves (including stress masks) returned
`CONVERGED_RTOL`, with a maximum of 715 iterations.
The 1,830 s and 2.01 GiB peak RSS were for the entire three-path test
with comparison and post-processing, not the native solve alone.
The [repeat with strengthened checks](https://github.com/crobarcro/xfemm/actions/runs/48641428968)
passed in default PETSc as well. It explicitly measured the
0.06291 N direct AGE force error against a 0.10944 N limit and the
0.0697 mT asymmetric field-response error against a 0.1995 mT limit.
The local setup regenerated the exact 50 µm study fixture (SHA-256
`462521e32244251e06ba2b4c9e57e281ed5af5e638a3743b8ea62d4d3fb447ac`).
The [registered graded legacy rerun](https://github.com/crobarcro/xfemm/actions/runs/48646424201)
passed the stronger checks. Its largest AGE and default weighted-stress
force errors were 0.06291 and 0.08240 N. The nominal and registered
legacy runs took 3,664 s and 1,595 s on different hosted runners
despite reproducing the same numerical result. These are not controlled
performance comparisons.

The [second graded four-state run](https://github.com/crobarcro/xfemm/actions/runs/48642203081)
passed both legacy and default PETSc, with an independently remeshed
40 µm outer rotor-air band and a 1.9° guide phase. Its maximum B error
was 0.01883 T. The maximum
weighted-stress and direct AGE force component errors were 0.06302 and
0.06200 N. The independent versus tiled slot-field response differed
by 0.0696 mT against a 0.1995 mT limit. The AGE force changed by
0.1480 N conventional and 0.1438 N tiled when the slot was reversed.
These checks confirm that the passing force and field results did not
depend on the original guide position or on a vanishing loaded signal.
The complete test took 3,679 s with legacy and 1,429 s with PETSc.
Peak RSS was 1.28 and 2.09 GiB respectively on the two hosted runners.

The [combined size-only control](https://github.com/crobarcro/xfemm/actions/runs/48643613868)
added no mesh guide edges. It tightened the conventional rotor-side
air size to 100 µm and both stator-side air sizes to 125 µm. The full
four-state check passed under both legacy and default PETSc on 249,405
conventional nodes and 492,081 elements. Peak point B, weighted-stress
force and direct AGE force errors were 0.01646 T, 0.08598 N and
0.04526 N. At 2.5° the conventional/tiled AGE torques were
−1.24671/−1.23955 N·m and their weighted-stress torques were
−1.26541/−1.25418 N·m. The differential slot-field error was 0.0697 mT,
and the induced AGE force change was 0.1481 N conventional versus
0.1438 N tiled. The three-path test took 2,078 s and 1,507 s with
legacy and PETSc and used 1.35 and 2.14 GiB peak RSS respectively.
This confirms the comparison without guide interfaces, so the
registered release CTest uses this size-only reference rather than
the two more compact graded study meshes.
The generated local release input has SHA-256
`fec45974bfa8e5ddbecf49d4384f912df051eaf07fbae25c434feccfa9f97b15`.
All 128 reported PETSc linear solves, including stress masks,
returned `CONVERGED_RTOL`, with a maximum of 742 iterations.

The following are the largest independent-reference errors across
the four size-only operating points and both backends. RMS is the
largest per-state RMS across the samples or components. For scalar
observables the one-entry RMS is the absolute error. The materialized
and native columns in the logs agree to much tighter same-mesh limits.

| Quantity | Maximum absolute error | Largest per-state RMS | Largest fraction of gate |
| --- | ---: | ---: | ---: |
| Gauge-aligned A (Wb/m) | 4.13e-6 | 1.48e-6 | 0.9% |
| Meshed-air B (T) | 0.01646 | 0.00280 | 32.6% |
| Meshed-air H (A/m) | 13,101 | 2,225 | 32.6% |
| Coil-area RMS B (T) | 8.42e-5 | 4.43e-5 | 24.4% |
| Circuit and winding linkage (Wb·turn) | 1.01e-5 | 7.05e-6 | 61.1% |
| Magnetic energy (J) | 0.00244 | 0.00244 | 0.5% |
| Magnetic coenergy (J) | 0.00243 | 0.00243 | 0.1% |
| AGE torque (N·m) | 0.00716 | 0.00716 | 8.5% |
| Weighted-stress torque (N·m) | 0.01123 | 0.01123 | 14.2% |
| AGE force (N) | 0.04526 | 0.04358 | 42.4% |
| Weighted-stress force (N) | 0.08598 | 0.06676 | 76.2% |

The [registered size-only release run](https://github.com/crobarcro/xfemm/actions/runs/48650982691)
regenerated the fixture with Python 3.12 and passed the complete
four-state CTest under legacy and default PETSc. It reproduced the
mesh counts and physical results above, with 96 independent physical
gate evaluations per backend plus the differential slot checks and
strict same-mesh comparisons. On the 42-instance tiled mesh, native
stored topology was 4,035,814 bytes versus 48,736,528 bytes expanded
equivalent. Native solving did not materialize the mesh or rebuild
topology or ordering between operating points. Each nonlinear solve
started fresh.

The complete registered qualification took 1,895 s (legacy) and 967 s
(PETSc). Peak process RSS was 1.36 and 2.15 GiB respectively, including
the expanded test oracles and post-processing. All 128 reported PETSc
linear solves returned `CONVERGED_RTOL`, at no more than 742 iterations.
These timings are qualification measurements, not an isolated solver
benchmark. The initial and refined failing sensitivity controls remain
reproducible and do not acquire expected-failure or fallback behavior.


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
