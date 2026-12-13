# Instanced mesh task breakdown

This is the working checklist for the
[instanced mesh implementation plan](instanced-mesh-implementation-plan.md).
Tasks are ordered by dependency, not merely grouped by topic. Complete a task only
when its deliverables and checks are in the same reviewed change; do not mark an
epic complete until all of its exit checks pass.

## Current delivery status

**Delivered in PR #64:** Milestones **A–F** and tasks **G1–G4 and G6**.
All tasks in A–F are checked complete below; the compressed native path's
logical view, ordering/adjacency, native planar magnetostatic assembly,
AGE/per-instance source integration, and compressed-memory scaling have their
respective focused checks.

**G5 validation:** G5.1–G5.4 and the G5.5 sector regression are merged.
The G5.6 and G5.7 review branches passed the 360° zero-current sweep and
fresh 5° control, as well as balanced and asymmetric excitation, under
legacy and default PETSc. Reused sessions restart the nonlinear solve.
G5.8's independent physical gates and the registered release CTest
passed under both backends on the size-only reference. G6 memory scaling
is verified. The validation stack meets the exit criteria and is ready
for maintainer review. Milestone H has started with an opt-in H1
implementation and [benchmark](instanced-mesh-benchmark.md#h1-isotropic-stiffness-cache).
H2 also has opt-in volume batching and mixed-material reuse under review.
H3–H6 remain open.

## Tracker conventions

- Status uses Markdown checkboxes: `[ ]` ready/not started, `[x]` complete.
- A task ID is stable and should appear in its branch name, commit/PR description,
  and new test names where practical.
- “Depends on” names hard prerequisites. Tasks at the same dependency level may
  proceed in parallel once their shared prerequisites are merged.
- Triangle is the differential/compatibility backend. New instancing behavior is
  implemented against Tangle unless a task explicitly says otherwise.
- Every behavior change needs a test that fails before the change and passes after
  it. Generated fixtures must record their generator inputs and external revision.

## Milestone A — A real Tangle backend

Milestone result: `TangleMesherBackend` executes pinned Tangle code in memory,
returns a validated `SolverMesh`, and is trustworthy enough to become the default.

### A1 — Define and pin the Tangle dependency

- [x] **A1.1: Choose the upstream integration contract.**
  - Depends on: none.
  - Determine from `dcm3c/tangle` whether xfemm can consume a CMake target directly
    or must temporarily provide a thin target around the pinned upstream sources.
  - Require a callable library entry point with no CLI `main`, no global process
    exit, and no mesh-file round trip.
  - Deliverable: a short decision record in the implementation PR explaining the
    selected target/API and the rejected alternatives.
- [x] **A1.2: Add reproducible CMake dependency resolution.**
  - Depends on: A1.1.
  - Add a pinned Tangle revision and support both a configured local source path
    (offline/development) and retrieval of that exact revision.
  - Do not silently fall back to a different Tangle revision or to Triangle when
    Tangle was explicitly requested.
  - Checks: clean online configure, clean offline/local-source configure, and a
    diagnostic for an unavailable explicitly requested provider.
- [x] **A1.3: Install and document Tangle licensing.**
  - Depends on: A1.2.
  - Include the pinned MIT license in source/binary packaging and identify Tangle
    in dependency documentation.
  - Check the generated install/package manifest contains the license.

### A2 — Convert real Tangle output

- [x] **A2.1: Add a pure Tangle-to-`SolverMesh` converter.**
  - Depends on: A1.2.
  - Convert nodes, triangle connectivity/region attributes, edges/markers, PBC
    pairs, and AGE definitions without accessing `FemmProblem` or the filesystem.
  - Validate signed/unsigned and zero-/one-based conversions at the boundary.
  - Checks: focused unit tests for ordinary, periodic-only, and AGE-bearing
    synthetic Tangle meshes, including invalid indices.
- [x] **A2.2: Execute Tangle from `TangleMesherBackend`.**
  - Depends on: A2.1 and the required upstream in-memory input API from A1.1.
  - Remove the current call to `TriangleMesherBackend` and invoke the real engine.
  - Map Tangle status values to `MeshStatus` and preserve actionable diagnostics.
  - Checks: an injected engine counter proves Tangle executed once; a scratch
    directory remains empty; diagnostics name `Tangle` only when Tangle ran.
- [x] **A2.3: Exercise backend options.**
  - Depends on: A2.2.
  - Map all supported `MeshingOptions` explicitly. Reject or diagnose unsupported
    options rather than ignoring them.
  - Checks: minimum angle, area/size controls, boundary Steiner suppression,
    unused-vertex suppression, verbosity, and invalid values.

### A3 — Establish differential confidence

- [x] **A3.1: Build a backend-neutral mesh invariant checker.**
  - Depends on: A2.1.
  - Check finite coordinates, valid connectivity, positive element area,
    boundary-edge ownership, PBC indices/types, and every AGE node reference.
  - Reuse it for both Tangle and Triangle tests.
- [x] **A3.2: Add ordinary and periodic differential fixtures.**
  - Depends on: A2.2 and A3.1.
  - Run both engines on checked-in non-periodic, periodic, and antiperiodic FEMM
    problems. Do not require identical node/element ordering or triangulation.
  - Compare exact invariants where applicable and solver fields/energies within
    fixture-specific tolerances.
- [x] **A3.3: Add AGE differential fixtures.**
  - Depends on: A3.2.
  - Compare AGE ring sizes, radii, centers, periodicity, valid quadrature, and a
    small angle sweep through the existing solver/session path.
  - Include a periodic `.pbc` fixture with zero AGE records to prevent conflation.
- [x] **A3.4: Make Tangle the default backend.**
  - Depends on: A2.3, A3.2, and A3.3.
  - Change `AnalysisSession` default construction to `TangleMesherBackend` while
    preserving explicit Triangle injection.
  - Checks: default-selection test, explicit-backend tests, and full C++/CLI/MATLAB
    regression suites. Record any platform-specific extended suite separately.

**Milestone A exit check:** no Tangle-labeled path executes Triangle; Tangle is the
tested default; Triangle remains explicitly usable; neither backend creates files
through the in-memory backend API.

## Milestone B — Boundary matching as topology, not physics

Milestone result: callers can ask Tangle for matching ordered boundary chains
without implicitly imposing periodic or antiperiodic field constraints.

- [x] **B1: Add `MeshingRequest` and compatibility adapter.**
  - Depends on: A3.4.
  - Add request options, boundary matches, and an explicit “emit field constraint”
    choice. Keep the old `(problem, periodic, options)` entry point as an adapter.
  - Checks: old and new calls produce equivalent `SolverMesh` results.
- [x] **B2: Specify stable geometry references.**
  - Depends on: B1.
  - Select stable identifiers for matched source segments/arcs and reject stale,
    mixed line/arc, duplicated, or missing references before invoking Tangle.
  - Checks: geometry mutation and invalid-reference cases produce diagnostics.
- [x] **B3: Expose Tangle topology-only paired refinement.**
  - Depends on: B1 and B2; expected upstream Tangle change.
  - Synchronize splitting and return ordered chain correspondence independently
    of PBC output semantics.
  - Checks: straight and arc chains, forward and reverse order, refinement caused
    from either side, and unequal-chain rejection.
- [x] **B4: Convert matches to backend-neutral seam data.**
  - Depends on: B3.
  - Return ordered node references and orientation without adding them to
    `SolverMesh::periodicConstraints` unless explicitly requested.
  - Checks: the same matched geometry once with and once without field constraints.
- [x] **B5: Characterize Triangle compatibility.**
  - Depends on: B4.
  - Keep legacy Triangle periodic behavior intact. If topology-only matching is
    unsupported there, return a clear capability diagnostic rather than emulating
    it with periodic physics.

**Milestone B exit check:** a Tangle mesh can contain two conforming matched chains
and zero periodic constraints; requesting periodic or antiperiodic physics emits
the expected typed node pairs.

## Milestone C — Instanced value model and materializer

Milestone result: hand-authored templates can be expanded deterministically into
an ordinary solver-compatible mesh without invoking a mesher.

- [x] **C1: Add transform and template value types.**
  - Depends on: none; merge after B1 to avoid competing mesh API changes.
  - Add `RigidTransform2D`, `TemplateSeam`, `MeshTemplate`, `SeamConnection`,
    `MeshInstance`, and `InstancedMesh` under `cfemm/libfemm/mesh`.
  - Initially reject reflections and non-finite transforms.
- [x] **C2: Validate template-local topology.**
  - Depends on: C1.
  - Validate local node/edge/element indices, unique seam nodes, ordered connected
    chains, transform orientation, and compatible seam cardinality.
  - Checks: one failure test per invariant with stable diagnostic categories.
- [x] **C3: Build deterministic node provenance and seam welding.**
  - Depends on: C2.
  - Map `(template, instance, local node)` to global nodes. Weld only declared
    seam pairs; use transformed coordinates only to validate a declaration.
  - Checks: translated pair, reversed seam, closed annular ring, and close but
    undeclared nodes that must remain distinct.
- [x] **C4: Materialize elements and edges.**
  - Depends on: C3.
  - Remap connectivity, reject degenerate/reversed elements, canonicalize duplicate
    internal seam edges, and define marker-conflict behavior.
  - Checks: exact counts and positive signed areas for repeated wedges.
- [x] **C5: Remap periodic and AGE topology.**
  - Depends on: C3.
  - Remap PBC pairs, AGE rings, quadrature nodes, and AGE node-index lists through
    the checked provenance table while preserving periodicity and weights.
  - Checks: synthetic PBC-only and AGE templates plus invalid local references.
- [x] **C6: Add reverse provenance and deterministic hashing.**
  - Depends on: C4 and C5.
  - Provide global-to-template/instance maps and stable topology/layout identities.
  - Checks: repeat runs hash identically; transform or seam changes alter the
    appropriate identity; physics-only metadata does not alter topology identity.
- [x] **C7: Add sanitizer test configuration.**
  - Depends on: C2–C6.
  - Run the materializer unit suite with address and undefined-behavior sanitizers
    on a supported CI platform.

**Milestone C exit check:** a hand-authored annular wedge materializes to a closed,
valid `SolverMesh` with deterministic forward/reverse maps and correctly remapped
PBC/AGE data.

## Milestone D — Tangle-generated rotational templates

Milestone result: xfemm meshes one selected tile with Tangle, repeats it, and
solves the materialized mesh through the unchanged `FSolver`.

- [x] **D1: Define `TemplateRequest`.**
  - Depends on: B4 and C1.
  - Identify source geometry, center of rotation, instance transforms, named seam
    chains, and supported region policy. Validate complete rotational coverage.
  - Note: the initial implementation treats the loaded problem as the tile, so
    "source geometry" is the problem's own PSLG. Selecting a tile out of a larger
    model is deferred until an upstream in-memory PSLG API exists (decision 0003).
- [x] **D2: Extract one tile PSLG for Tangle.**
  - Depends on: D1.
  - Preserve source markers, block-region attributes, holes, mesh controls, units,
    and stable mappings back to source entities.
  - Checks: isolated tile PSLG matches expected geometry and region seeds.
  - Note: satisfied by handing the loaded problem's PSLG to Tangle unchanged;
    per-entity source mappings await the in-memory PSLG API.
- [x] **D3: Capture Tangle seam nodes and construct `MeshTemplate`.**
  - Depends on: D2 and B4.
  - Convert ordered boundary matches into template seams and prove Tangle is called
    exactly once per template.
- [x] **D4: Materialize through `MeshResult`.**
  - Depends on: D3 and C6.
  - Construct instances, weld declared neighbor seams, materialize, and return the
    ordinary mesh plus additive provenance without breaking existing consumers.
- [x] **D5: Add input diagnostics.**
  - Depends on: D4.
  - Cover incomplete rotations, overlap, seam mismatch, conflicting markers,
    anisotropic materials, reflections, and AGE topology inside a template.
- [x] **D6: Solve a repeated-ring control.**
  - Depends on: D4 and D5.
  - Check exact topology invariants and compare sampled field, energy, and force
    values with a conventionally generated full ring at documented tolerances.

**Milestone D exit check:** a rotational template is triangulated once, expanded
deterministically, and solved by the unmodified solver with control-model agreement.

## Milestone E — Session and per-instance physics

Milestone result: an analysis session owns the instanced representation and can
change sources or AGE position without remeshing/materializing topology.

- [x] **E1: Cache canonical instanced and materialized meshes.**
  - Depends on: D4.
  - Add separate template-topology, instance-layout, and materialized-topology
    identities to `AnalysisSession`.
- [x] **E2: Implement cache invalidation rules.**
  - Depends on: E1.
  - Test geometry, transform, seam, material, circuit/current, initial state, and
    AGE-angle changes against meshing/materialization/topology-import counters.
- [x] **E3: Resolve instance region overrides.**
  - Depends on: E1 and C6.
  - Apply circuit assignment, turns/current scale, and magnetization rotation while
    building prepared analysis; never mutate the shared template.
  - Note: overrides become a per-instance solver label list, so each instance
    has independent degrees of freedom; physics changes never re-materialise.
- [x] **E4: Test independent field DOFs and physics.**
  - Depends on: E3.
  - Compare opposite coil sides and alternating magnet directions with explicitly
    drawn controls. Confirm instancing alone introduces no periodic constraint.
  - Note: the session test checks independent labels, opposite turns, rotated
    magnetisation, no periodic constraint, and finite non-trivial fields.
- [x] **E5: Add C++ authoring/query API.**
  - Depends on: E2–E4.
  - Expose template creation, instance transforms/overrides, provenance queries,
    and capability diagnostics with API documentation.
- [x] **E6: Extend post-processing provenance.**
  - Depends on: E5.
  - Allow selection and result attribution by template/instance while the legacy
    post-processor continues to consume global elements.
- [x] **E7: Add MATLAB/MEX bindings.**
  - Depends on: E5 and E6.
  - Preserve all existing entry points and add one documented instanced smoke case.

**Milestone E exit check:** current and AGE angle sweeps reuse topology; transform
changes invalidate only required caches; instance-specific sources and results are
observable through C++ and MATLAB.

## Milestone F — RNFoundry machine validation

Milestone result: independent stator and rotor templates reproduce the existing
RNFoundry-derived machine results while reusing mesh topology across positions.

**Status: complete.** See `mfemm/testing/radial_machine/FIXTURE_PROVENANCE.md`.
The RNFoundry revision was rechecked and deliberately updated to `f4d42805`, the
checked-in fixtures were regenerated, and two post-processing bugs were fixed
(the in-memory series-circuit NaN and the `MagDirFctn` round-trip
double-quoting). The multi-template AGE coupling is implemented and tested, and
`generate_tiled_machine_fixture.m` now produces the checked-in
`data/radial_machine_tiled.json`: a 60-degree pole-pair rotor tile (6 instances)
and a 10-degree slot tile (36 instances) coupled only through the AGE.
`Test_radial_machine_tiled_methods.m` compares its winding flux linkage, coil
flux density, cogging torque, air-gap torque, and vector-potential samples with
the redraw and sliding fixtures; a three-position sweep passes. The
winding-flux-linkage tolerance decision is recorded: it is a cancellation-
dominated quantity compared with an absolute tolerance of `2e-6`.

The AGE and redraw paths are different rotor-motion models and are not expected
to agree field-for-field. The AGE keeps the rotor and stator meshes fixed and
applies the **relative** angle (`InnerAngle - OuterAngle`) at the air gap, so the
solution is expressed with the rotor in its drawn frame; the redraw physically
redraws the rotor magnet regions. Measurements confirm this: at 13.33 degrees the
AGE's rotor iron, magnet, and rotor-side gap match the redraw at 0 degrees, while
its stator-side gap matches the redraw at 13.33 degrees. The stator-side
observables (winding flux linkage, coil flux density, stator-side vector
potential) therefore match, which is what F4/F5 compare. `Test_radial_machine_sliding_vs_redraw.m`
guards both methods in CI and reports the field correlation and shared-contour
air-gap torque relative error. Two follow-ups remain (see "AGE follow-up"
below): confirm the relative-angle invariance directly, and settle whether the
torque should be compared across the two models at all.

- [x] **F1: Freeze generator provenance and tolerances.**
  - Depends on: E5.
  - Record the RNFoundry commit, design/options, xfemm commit, generated files,
    result schema, and justified tolerances.
  - Note: `FIXTURE_PROVENANCE.md` records the RNFoundry revision, the tiled
    fixture generator and its design, and the winding-flux-linkage tolerance
    decision (absolute `2e-6` for a cancellation-dominated quantity).
- [x] **F2: Generate comparable machine cases.**
  - Depends on: F1.
  - Produce conventional redraw, existing AGE/sliding, and instanced variants of
    the checked-in 12-pole, 36-slot design.
  - Note: `generate_tiled_machine_fixture.m` produces
    `data/radial_machine_tiled.json`; the redraw and sliding `.fem` fixtures
    were regenerated earlier.
- [x] **F3: Build independent stator and rotor templates.**
  - Depends on: F2.
  - Use a stator slot template and rotor pole/pole-pair template with independent
    counts; connect the domains only through AGE rings.
  - Note: `InstancedMesh::airGapCouplings` now assembles one global AGE from two
    templates' air-gap seams while keeping their unknowns independent. Verified
    with hand-authored rotor-pole (4 instances) and stator-slot (8 instances)
    templates; applying it to the checked-in machine geometry is F4.
- [x] **F4: Add one-position CI smoke comparison.**
  - Depends on: F3.
  - Compare winding flux linkage, coil flux-density magnitude, torque, topology
    invariants, number of Tangle calls, and solver topology imports.
  - Note: `Test_radial_machine_tiled_methods.m` solves the checked-in
    `radial_machine_tiled.json` (one 60-degree rotor tile repeated six times and
    one 10-degree slot tile repeated 36 times, coupled through one AGE) and
    compares the winding flux linkage and coil flux density with the redraw and
    sliding fixtures. `meshTiledModel` now applies the JSON's per-instance
    circuit/turn/magnetisation overrides; the C++ `analysis_session_machine`
    test still covers independent counts and topology reuse. The comparison now
    also covers cogging torque (weighted stress tensor, 35% relative tolerance),
    a shared-contour air-gap torque (15% relative tolerance), and vector-
    potential samples in the meshed air-gap halves (5% relative tolerance after
    removing the gauge-dependent mean) against the sliding session.
    `Test_radial_machine_sliding_vs_redraw.m` is the CI guard for the two
    rotor-motion methods. The redraw and sliding are different rotor-motion
    models (redrawn rotor geometry versus a fixed mesh with the relative angle
    applied at the gap), so their rotor-region fields are not expected to agree;
    the redraw comparison reports those observables without asserting, and the
    sliding session is used for the torque and vector-potential checks.
- [x] **F5: Add extended rotor-position sweep.**
  - Depends on: F4.
  - Compare redraw, sliding, and instanced results over all fixture positions;
    record solve time, meshing calls, node/element counts, and peak memory.
  - Note: the tiled case accepts any `PositionIndices` list and reuses the
    materialised topology across the sweep; a three-position sweep (1, 5, 9)
    passes the redraw and sliding comparisons. The default CI smoke test uses
    one position because the tiled model is the full 360-degree machine
    (~480k elements, ~4 minutes per nonlinear solve). The AGE-angle sweep in
    `analysis_session_machine` continues to verify that positions neither
    remesh the templates nor reimport solver topology.
- [x] **F6: Make fixture regeneration reproducible but optional.**
  - Depends on: F5.
  - Normal CI consumes checked-in fixtures without RNFoundry. Document the explicit
    maintenance command that regenerates and compares them.

**Milestone F exit check:** independent stator/rotor instance counts work, machine
observables meet tolerances, and position sweeps neither remesh templates nor
reimport solver topology.

## AGE follow-up

The AGE and redraw are different rotor-motion models: the AGE keeps the rotor and
stator meshes fixed and applies the relative angle at the air gap, while the
redraw physically redraws the rotor magnet regions. Their rotor-region fields are
therefore not expected to agree. The measured behaviour is consistent with the
AGE design: at 13.33 degrees the AGE's rotor iron, magnet, and rotor-side gap
match the redraw at 0 degrees, while its stator-side gap matches the redraw at
13.33 degrees. The stator-side observables compared by F4/F5 are unaffected.
Details and the two torque-integral constructions are in
`FIXTURE_PROVENANCE.md`.

- [x] **R1: Relative-angle invariance.** Periodic-sector and closed-ring
  regressions passed under legacy and default PETSc for fractional
  repartitioning of the same relative angle, negative angles and full
  wraparound. A common fractional shift changes the discrete stencil;
  the observed field and torque deviations are documented and small.
- [x] **R2: Diagnose the original redraw-versus-AGE torque discrepancy.**
  At the pinned 13⅓° point the two refined redraw weighted-stress
  torques agree with refined AGE virtual work to within 0.5%; direct
  AGE stress is about 2% from virtual work. The sampled redraw contour
  is mesh-, radius-, and smoothing-sensitive and is not a valid
  independent torque gate. See the reproducible diagnostics in
  `FIXTURE_PROVENANCE.md`. This does not close the independent
  full-ring weighted-stress comparisons in G5.8.

## Milestone G — Native compressed solver path

Milestone result: the solver consumes logical instances without storing a fully
expanded mesh, with the materialized path retained as an oracle.

- [x] **G1: Add a logical global-index/DOF view.**
  - Depends on: F4.
  - Map instance-local nodes to DOFs, honor welded seams, and keep unconnected
    instance unknowns independent.
  - Note: `cfemm/libfemm/mesh/LogicalMeshView.h/.cpp` stores template geometry
    once plus compact per-instance metadata and welded-seam maps; logical element
    connectivity and coordinates are computed on demand. Global node numbering is
    identical to `InstancedMesh::materialize()`, verified by
    `logical_mesh_view_test`. The shared weld plan was factored into
    `InstancedMeshDetail.h` so the view and the materializer cannot diverge.
- [x] **G2: Build adjacency and ordering from logical instances.**
  - Depends on: G1.
  - Compare matrix dimensions, adjacency, and bandwidth/profile with materialized
    topology; handle disconnected components and explicit PBCs.
  - Note: `LogicalMeshView::buildAdjacency()` builds a CSR graph from logical
    element connectivity; the adjacency is checked node-for-node against the
    materialized mesh and `cuthillMcKeeOrdering()` is checked not to increase
    bandwidth or profile. The native assembly currently assembles in global node
    order, so applying the ordering during assembly remains a follow-up.
- [x] **G3: Assemble elements through the logical view.**
  - Depends on: G2.
  - Support the Stage D/E isotropic magnetostatic scope first and retain a runtime
    materialized debug path.
  - Note: `FSolver::Static2DNative` (`cfemm/fsolver/native_static2d.cpp`)
    assembles and solves planar magnetostatics by iterating the view, including
    circuits, point currents, line boundary conditions, PBC, linear and nonlinear
    isotropic materials (the Newton-Raphson loop and per-logical-element
    permeability state are ported from `Static2D`), and constant or functional
    (`MagDirFctn`) magnetisation. `FSolverAnalysisBackend::solveNative` is the
    opt-in entry point; `AnalysisSession` exposes `instanceLabelBases()` for
    per-instance labels and `setNativeInstanced(true)` for a session mode that
    builds the view instead of materialising. The existing `solve()` path is the
    retained materialized oracle. Non-planar coordinates, harmonic problems, and
    incremental previous solutions are rejected so the caller can fall back.
- [x] **G4: Integrate AGE coupling and per-instance sources.**
  - Depends on: G3.
  - Confirm AGE positioning updates coupling without rebuilding stored topology.
  - Note: the native path builds AGE quadrature from the view's remapped
    `airGaps()` and applies requested inner/outer angles through
    `applyAirGapPositions` (mirroring `positionAirGaps`) without touching stored
    topology. `tiled_model_airgap_test` solves the two-tile coupled AGE
    materialized and natively at the default and at a 15-degree relative rotor
    position; the fields agree and the materialization count is unchanged.
- [x] **G5: Run full native/materialized equivalence suite.**
  - Depends on: G4 and F5.
  - Compare sparsity, residual, nodal solution modulo gauge, circuit quantities,
    fields, energy, forces, and torque for every earlier fixture.
  - [x] **G5.1–G5.4: focused equivalence checks** (PRs #75, #77, #78, #79).
    Cover nodal A modulo gauge, sparse matrix/RHS/residual, B/H, circuit linkage,
    energy/coenergy, Lorentz and weighted-stress loads, and analytical references.
  - [x] **G5.5 sector: integrated zero-current RNFoundry regression** (PR #80).
    The 60° sector CTest covers 0°, 2.5°, 5°, and 15° with nonlinear steel,
    Lua-driven magnetisation and sliding AGE. It compares native and
    materialized solutions on the same mesh and separately checks coil B,
    gauge-aligned air-gap A, and AGE torque against the independently meshed
    sliding `.fem`. The [final CI run](https://github.com/crobarcro/xfemm/actions/runs/47595530209)
    passed, including default PETSc, with no solver fallback or tolerance relaxation.
  - [x] **G5.5 full ring: zero-current, legacy solver.** The opt-in `--full`
    sweep passed at 0°, 5°, and 15° over 42 instances and 478,500 elements.
    Maximum native/materialized differences were 2.66e-12 N·m in torque and
    5.83e-12 T in B. See the [run details and scope](instanced-mesh-implementation-plan.md#g55-validation-evidence-2026-12-08).
    This is same-mesh equivalence, not full-ring agreement with the independent
    `.fem` reference. Keep the full sweep out of every-build CI due to runtime.
  - [x] **G5.5 full ring: default PETSc, zero-current 0° to 5° sweep.**
    Passed locally after #85 fixed preallocation and batched magnetic mask
    assembly. Maximum native/materialized differences were 1.96e-12 N·m in
    torque and 3.20e-10 T in B. See the
    [PETSc run details](instanced-mesh-implementation-plan.md#default-petsc-full-ring-check-2026-12-09-0-to-5-passed).
    That run did not cover 15° or a fresh 5° start. G5.6 below covers both.
    The coarse-sector convergence issue [#81](https://github.com/crobarcro/xfemm/issues/81)
    was closed separately after #83.
  - [x] **G5.6: full-ring zero-current qualification.** Both backends
    passed 0° → 5° → 15° with one ordering per path and a separate fresh
    5° solve. The gauge-aligned nodal fields and measured flux linkage,
    energy, coenergy, force and torques were identical between fresh and
    reused at 5° in each path. See the [recorded run](instanced-mesh-benchmark.md#g56-hosted-results-2026-12-10).
  - [x] **G5.7a: balanced nonzero current.** The sector smoke and the
    [full-ring five-state sweep](https://github.com/crobarcro/xfemm/actions/runs/48620140317)
    passed under legacy and default PETSc, including fixed-angle load
    changes and a measurable nonlinear response in the steel.
  - [x] **G5.7b: asymmetric per-instance excitation.** Compact and full-ring
    cases passed under legacy and default PETSc. Independently driving one
    slot changed its B and nonlinear steel permeability far more than
    the witness slot, without new topology, ordering or periodic constraints.
    [Full-ring results](https://github.com/crobarcro/xfemm/actions/runs/48625936024).
  - [x] **G5.8: independent full-ring comparison.** The independently drawn
    360° reference now meshes and converges at zero, balanced and asymmetric
    excitation. Strict native/materialized comparisons pass, but the
    [independent physical gates](https://github.com/crobarcro/xfemm/pull/89)
    initially did not pass. A graded rotor air collar and matched stator
    air caps passed all four states on two independently graded meshes
    under both backends without changing the original gates. The size-only
    control without guide edges passed under both legacy and default PETSc.
    It is the release reference, and the [registered release CTest](https://github.com/crobarcro/xfemm/actions/runs/48650982691)
    passed both backends from fixture generation through the four solves.
    See fixture provenance for the successful and unsuccessful controls.
- [x] **G6: Verify compressed-memory scaling.**
  - Depends on: G1–G4 for the compressed view and native path. Memory scaling
    is verified independently of the full G5 equivalence suite.
  - Demonstrate stored mesh memory scales with template size plus instance metadata
    rather than logical element count. Keep materialization available for at least
    one release cycle.
  - Note: `LogicalMeshView::storedByteCount()` counts template geometry plus
    instance metadata; `expandedByteCount()` counts the equivalent `SolverMesh`.
    `logical_mesh_view_test` verifies the stored view is smaller and grows more
    slowly than the expanded mesh as instances are added. Materialization remains
    the default session path and the test oracle.

**Milestone G exit check:** strict native/materialized
equivalence, independent full-ring physical agreement, and demonstrated
compressed stored-mesh memory scaling are separate requirements. All three
passed under the validated configuration. The registered release run, both
AGE follow-ups and [combined ordinary CI](https://github.com/crobarcro/xfemm/actions/runs/48651071453)
are recorded with the draft changes.

**Status: numerical close-out complete on the validation stack.**
Maintainer review and landing remain separate. The native path
covers tested planar magnetostatic cases, including nonlinear materials,
functional magnetisation, per-instance sources and AGE coupling. Merged G5.1–G5.4 cover nodal A, matrix/residual, element B/H, circuit
linkage, energy/coenergy and force/torque. G5.5 adds machine-wide integrated
coverage. G5.6 and G5.7 extend this coverage to the tested full-ring tiled
operating points. G5.8 verifies the independent full ring at zero current,
nontrivial cogging, balanced load and asymmetric load.
Axisymmetric and harmonic cases continue to use the materialized path,
not the native path.

**Performance harness.** `cfemm/fsolver/test/instanced_solver_benchmark.cpp`
(built as `instanced_solver_benchmark`) solves the checked-in RNFoundry radial
machine fixture three ways — `conventional` (redraw `.fem`), `materialized`
(instanced, expanded), and `native` (compressed `LogicalMeshView`) — and reports
topology counts, stored/expanded mesh bytes, meshing/view/solve time, bandwidth,
a field checksum, and process peak RSS. `test/rmbench/benchmark_instanced.sh`
runs each method in its own process for uncontaminated memory numbers and
defaults to a 60-degree sector (`--instance-divisor 6`) for quick runs. On that
sector the native path matches the materialized field checksum exactly, solves at
comparable speed, and uses roughly a quarter of the stored mesh memory; see
`docs/instanced-mesh-benchmark.md` for sample numbers.

## Milestone H — Optional optimisation and extension backlog

These tasks begin only after Milestone G. Each requires its own benchmark and an
equivalence test against the unoptimised native path.

- [ ] **H1:** cache rigidly rotated isotropic element contributions.
  - Opt-in native implementation and equivalence tests available. Review
    the benchmark results before enabling it by default.
- [ ] **H2:** batch assembly by template and physics-override class.
- [ ] **H3:** design a versioned persistence format if user workflows require it.
- [ ] **H4:** transform anisotropic tensors correctly.
- [ ] **H5:** specify and implement reflection semantics.
- [ ] **H6:** add higher-level mfemm and RNFoundry authoring helpers.

## Recommended first work sequence

Start with this strictly ordered slice; it establishes the real default backend
before any instancing types depend on it:

1. A1.1 — agree the upstream Tangle library/input contract.
2. A1.2 and A1.3 — pin/build/package Tangle reproducibly.
3. A2.1 — implement and unit-test the value converter.
4. A2.2 and A2.3 — execute real Tangle and map options/diagnostics.
5. A3.1 — centralize mesh invariant checks.
6. A3.2 and A3.3 — establish ordinary, PBC, and AGE differential confidence.
7. A3.4 — make Tangle the default.
8. B1 — land `MeshingRequest` before developing topology-only seam matching.

Do not start by changing `AnalysisSession`'s default or writing `InstancedMesh`:
until A2/A3 prove the real engine and conversion path, those changes would build
new behavior on the current Triangle-delegating Tangle facade.
