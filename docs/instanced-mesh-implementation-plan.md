# Instanced mesh implementation plan

**Stage 7 shared contracts implemented. Linear condensation qualified through L9. Nonlinear sector qualification through M7.**
Stages 0–5 and the scoped Stage 6 implementations have merged. The earlier
contracts and dated experiments below record how the feature was developed.
For the next work, start with the [extension roadmap](#extension-roadmap) and
[task checklist](instanced-mesh-task-breakdown.md#next-work). Stationary
distortion is implemented through [J7](benchmarks/static-offset.md).
[Eccentric motion](benchmarks/eccentric-machine.md) uses ordinary planar
solves with one fixed circular band. [Stage 10](#stage-10-combined-acceptance)
qualifies selected combinations of motion and condensation. See the
[N6 measured costs and limits](benchmarks/motion-cost.md).
Solver defaults are unchanged.

## Purpose

Mesh a small stator or rotor tile once, repeat its topology and give
each occurrence independent field degrees of freedom. Periodicity and
antiperiodicity are separate, explicit field constraints.

The design discussion that motivated the work is preserved in the
[shared ChatGPT conversation](https://chatgpt.com/share/6a7f0e14-117c-83eb-b8a4-3318d91d9154).
The initial implementation materialised an ordinary `SolverMesh` for the
existing magnetic solver. The native path now consumes compressed topology.
New instancing work uses [Tangle](https://github.com/dcm3c/tangle), a C++17
constrained Delaunay mesher with native FEMM, synchronised periodic-boundary,
arc and air-gap element (AGE) support. Triangle remains available for
compatibility and differential testing.

The [radial-machine fixture record](../mfemm/testing/radial_machine/FIXTURE_PROVENANCE.md)
identifies the RNFoundry revision and generator inputs for the checked-in
tests. RNFoundry is needed only for regeneration. Keep each benchmark's
recipe with its own results.

## Outcomes and non-goals

### Required outcomes

1. A template mesh can be repeated by rotation (and, in the data model, by any
   orientation-preserving rigid transform).
2. Adjacent instances have one conforming seam: coincident seam nodes are welded,
   while non-seam nodes and their unknowns remain independent.
3. Element regions, boundary markers, ordinary periodic constraints, and AGE
   ring references survive materialisation with zero-based indices.
4. Different stator and rotor templates can meet through the existing AGE
   coupling without requiring equal instance counts or conforming air-gap meshes.
5. Per-instance circuits, current signs, and magnetisation rotations can differ
   even when instances share mesh topology.
6. A conventionally meshed machine and a materialised instanced machine agree on
   topology invariants and selected magnetic results within stated tolerances.

### Deferred work in the original scope

- Do not remove Triangle while introducing Tangle; retain it as a fallback and
  independent comparison backend through native-instancing validation.
- Do not require the legacy `FSolver` to consume compressed templates initially.
- Do not identify fields across instance seams as a consequence of instancing.
  Conventional periodic constraints remain an explicit, separate choice.
- Do not add an instancing extension to the `.fem`, `.node`, `.ele`, `.edge`, or
  `.pbc` formats until the in-memory API and semantics are stable.
- The initial scope excluded reflections. H5 subsequently defined
  [planar reflection semantics](instanced-material-frames.md#h5-planar-reflections).

## Existing seams to preserve and exploit

The current pipeline already has an appropriate compatibility boundary:

```text
FemmProblem
  -> MesherBackend::mesh(...)
  -> TangleMesherBackend (default)
  -> Tangle in-memory meshing API
  -> SolverMesh
  -> AnalysisSession cache
  -> FSolverAnalysisBackend::synchronize()
  -> FSolver::LoadMesh()
```

`SolverMesh` is a value-only transfer object with zero-based connectivity.  It
holds nodes, elements, edges, ordinary periodic node pairs, and AGE topology.
`FSolverAnalysisBackend` imports that object only when the session topology
identity changes.  These properties make materialisation immediately upstream of
`SolverMesh` the least disruptive first insertion point.

Tangle's synchronized periodic-boundary splitting is the primary starting point
for template seams: paired chains are refined together and retain ordered
node-to-node correspondence.  The xfemm integration must generalise that facility
so a boundary match can request identical discretisation without automatically
creating a periodic field constraint.  The legacy periodic Triangle workflow,
which discovers boundary subdivisions through a trial mesh and then reconciles
paired segment/arc spacing, remains the behavioural reference for existing
models, not the implementation base for new instancing work.

The AGE data must remain a coupling boundary rather than be treated as evidence
of instancing.  Ordinary periodic pairs occupy the primary `.pbc` section and AGE
records are only an optional extension; both must be remapped independently when
a mesh is materialised.

### Tangle dependency and backend policy

The canonical Tangle project is housed at
[`dcm3c/tangle`](https://github.com/dcm3c/tangle).  Integration work must record an
exact upstream commit and its MIT license in xfemm's dependency metadata.  Prefer
a normal CMake library dependency fetched or supplied at configure time over
copying untracked snapshots of `tangle.cpp` into xfemm.  Release and offline builds
must have a documented way to use a pinned vendored source archive, and installed
license material must include Tangle's license.

Stage 0 replaced the Triangle delegation with the in-memory Tangle API.
Use [the build configuration](../cfemm/fmesher/CMakeLists.txt) for the
actual source pin and provider options. The default
[analysis session](../cfemm/fsolver/AnalysisSession.cpp) constructs a Tangle
backend. The CMake mesher selector defaults to Triangle for consumers of
that selector. Record the engine actually used in each comparison.

## Proposed contracts

The sketches below describe the original ownership boundaries. See
[InstancedMesh.h](../cfemm/libfemm/mesh/InstancedMesh.h) and
[TiledModel.h](../cfemm/libfemm/TiledModel.h) for the current types.

### Mesh representation (`cfemm/libfemm/mesh`)

```cpp
struct RigidTransform2D {
    double rotationDegrees;
    double translationXMetres;
    double translationYMetres;
};

struct TemplateSeam {
    std::string name;
    std::vector<MeshIndex> orderedNodes;
};

struct MeshTemplate {
    SolverMesh localMesh;
    std::vector<TemplateSeam> seams;
};

struct MeshInstance {
    std::size_t templateIndex;
    RigidTransform2D transform;
    // A seam on this instance is welded to a seam on another instance.
    std::vector<SeamConnection> seamConnections;
};

struct InstancedMesh {
    std::vector<MeshTemplate> templates;
    std::vector<MeshInstance> instances;
};
```

`InstancedMesh::materialize()` returns a `SolverMesh` plus provenance maps:

- `(template, local node, instance) -> global node`;
- `(template, local element, instance) -> global element`;
- global node/element -> template and instance, for diagnostics and post-processing.

Seam connections state orientation explicitly (`Forward` or `Reverse`) and are
validated before materialisation.  Welding uses those ordered index lists, not a
global coordinate-tolerance search.  Coordinates are checked within a documented
metre-scale tolerance only to reject a bad connection.  This avoids accidentally
welding close but physically distinct geometry.

During materialisation:

- connected seam nodes map to the same global node;
- interior and unconnected boundary nodes receive distinct global indices;
- degenerate and orientation-reversed elements are rejected;
- duplicate seam edges are canonicalised, while physical boundary markers are
  rejected if the two sides disagree;
- all periodic and AGE indices are remapped through the node provenance table;
- markers and mesher region attributes remain unchanged at this layer.

### Meshing request (`cfemm/libfemm/mesh/Meshing.h`)

Replace the ambiguous `bool periodic` parameter, compatibly and in a separate
change, with a request object:

```cpp
struct MeshingRequest {
    MeshingOptions options;
    bool createPeriodicFieldConstraints;
    std::vector<BoundaryMatch> boundaryMatches;
    std::vector<TemplateRequest> templates;
};
```

`BoundaryMatch` means “produce the same ordered boundary discretisation.”  A flag
on the match separately says whether to emit a periodic/antiperiodic field
constraint.  `TemplateRequest` identifies source geometry by stable entity/group
identifiers and declares its seams and transforms.  During migration, the old
`mesh(problem, bool, options)` overload constructs a `MeshingRequest`, so CLI and
MATLAB callers do not change.

Do not encode a template match by inventing a magnetic `BdryFormat`: electrostatic
and heat-flow formats differ, and matching mesh topology is not a physical
boundary condition.

### Physics metadata

Keep physics overrides out of `MeshTemplate`.  Add model-side metadata such as:

```cpp
struct InstanceRegionOverride {
    std::size_t sourceBlockLabel;
    std::optional<std::size_t> circuit;
    std::optional<double> magnetisationRotationDegrees;
    std::optional<double> currentScale;
};
```

This contract uses `std::optional`, consistent with xfemm's required C++17
language level and the optional-value conventions already used by
`AnalysisSession`.

Material identity, circuit assignment, turns/current sign, and magnetisation
direction are resolved while building `PreparedAnalysis`, using element
provenance.  A rigid transform rotates directional quantities; it must not mutate
the shared template.  Isotropic material support is the initial acceptance case.
H4 subsequently added [linear anisotropic material frames](instanced-material-frames.md).

## Staged delivery

Every stage ends with a usable, tested state.  Later stages must not be started by
silently weakening an earlier stage's equivalence checks.
The issue-sized implementation order, dependencies, and completion checklist are
maintained in the companion
[instanced mesh task breakdown](instanced-mesh-task-breakdown.md).

### Stage 0 — Integrate Tangle and characterise boundary matching

**Goal:** make the real Tangle engine the tested default and expose its synchronized
boundary refinement independently of field periodicity before adding a new mesh
representation.

Work:

1. Pin and integrate `dcm3c/tangle` as a CMake library dependency, install its
   license, and replace the compatibility delegation in `TangleMesherBackend` with
   checked conversion between Tangle and `SolverMesh` value types.
2. Add focused tests for ordered segment and arc matches in both forward and
   reverse orientation, including unequal geometry rejection.
3. Add characterization tests proving that an ordinary periodic model produces
   node pairs but no AGE, and that the machine fixture produces AGE topology.
4. Extend Tangle's paired-chain refinement API with a topology-only boundary-match
   mode that returns ordered correspondence without emitting PBC field semantics.
   Keep the legacy Triangle workflow unchanged as the differential baseline.
5. Introduce `MeshingRequest` and retain the legacy overload as an adapter.
6. Compare Tangle and Triangle on the checked-in ordinary, periodic, and AGE
   fixtures.  Compare invariants and solver observables rather than requiring
   identical triangulations.
7. Switch `AnalysisSession`'s default construction to `TangleMesherBackend` only
   after those comparisons pass; retain explicit Triangle injection.

Exit criteria:

- Existing mesher, solver, femmcli, and MATLAB tests pass with Tangle as the
  default and also pass their designated Triangle compatibility configurations.
- Instrumentation proves that the Tangle backend executes Tangle rather than the
  Triangle compatibility kernel and creates no temporary files.
- Tangle can match two boundaries without emitting a field constraint.
- Invalid count, length, arc geometry, and orientation inputs produce diagnostics
  rather than partial meshes.

### Stage 1 — Value model and deterministic materialisation

**Goal:** prove mesh repetition independently of `FemmProblem` and any meshing
engine.

Work:

1. Add `MeshTemplate`, `TemplateSeam`, `MeshInstance`, `InstancedMesh`, provenance,
   validation, and `materialize()` under `cfemm/libfemm/mesh`.
2. Add small hand-authored meshes: two translated triangles, an annular wedge
   repeated by rotation, reversed seam ordering, a closed ring, and intentionally
   invalid seam declarations.
3. Test remapping of boundary markers, region attributes, ordinary periodic pairs,
   and synthetic AGE ring/quadrature/node-index data.
4. Add stable topology hashing based on templates, transforms, and seam maps (not
   pointer identity or floating-point object addresses).

Exit criteria:

- Repeating an annular wedge through 360 degrees has the predicted node, edge,
  and element counts, no seam cracks, no duplicate elements, and positive element
  orientation.
- Materialising the same input twice is deterministic.
- Address/undefined-behaviour sanitizers pass the new unit tests.

### Stage 2 — Tangle-generated templates

**Goal:** mesh one geometry tile and produce a solver-compatible full mesh.

Work:

1. Extend `TangleMesherBackend` to honour one `TemplateRequest` using Tangle's
   topology-only boundary matching from Stage 0.
2. Mesh only the selected tile geometry, capture each declared seam's ordered
   returned nodes, construct `InstancedMesh`, and materialise it.
3. Initially support one planar rotational template about a declared centre,
   same-template neighbour seams, isotropic regions, and no AGE inside a template.
4. Return the materialised `SolverMesh` in the existing `MeshResult`; optionally
   expose instancing/provenance in an additive field so existing consumers compile.
5. Add diagnostics for incomplete rotations, overlapping instances, unmatched
   seams, conflicting markers, and unsupported transforms/materials.

Exit criteria:

- A repeated full ring solves through the unmodified `FSolver`.
- Its mesh invariants and sampled field results agree with a conventionally
  generated full-ring control model at documented tolerances.
- Tangle triangulates the template once (verified with an injectable/counting test
  backend), even though the returned compatibility mesh is expanded.

### Stage 3 — Session integration and per-instance physics

**Goal:** make instancing a first-class in-memory analysis option without changing
the legacy solver import.

Work:

1. Let `AnalysisSession` retain the canonical `InstancedMesh`, its provenance, and
   a lazily cached materialised `SolverMesh`.
2. Separate template-topology identity, instance-layout identity, and materialised
   solver-topology identity so circuit/current changes do not remesh.
3. Resolve `InstanceRegionOverride` entries while rebuilding prepared materials
   and circuits.  Rotate magnetisation by the instance transform.
4. Expose a C++ API first.  Add MATLAB/MEX bindings only after that API has passed
   the radial-machine test; preserve existing calls.
5. Extend post-processing selection/provenance so a caller can identify an
   instance even though the legacy post-processor sees global elements.

Exit criteria:

- Two instances of one coil-slot template can use opposite turns/current signs
  and produce independent unknowns.
- Alternating permanent-magnet directions match an explicitly drawn control.
- Changing current or AGE angle does not remesh or rematerialise topology;
  changing an instance transform invalidates only the necessary caches.

### Stage 4 — Independent stator/rotor templates and RNFoundry validation

**Goal:** demonstrate the intended electrical-machine workflow.

Use the pinned RNFoundry revision recorded in the fixture generator/README when
this stage is implemented.  RNFoundry is a fixture-generation dependency only;
checked-in `.fem` inputs and compact reference results keep xfemm CI independent.
Start from its `slottedfemmprob_radial` machine model and xfemm's existing
`mfemm/testing/radial_machine` fixtures rather than introducing a second machine.

Work:

1. Generate three comparable cases from the existing 12-pole, 36-slot design:
   conventional redraw, current AGE/sliding mesh, and instanced mesh.
2. Build a stator slot template and rotor pole (or pole-pair, if required by
   magnet physics) template with independent counts.  Join each domain's internal
   seams, then couple stator and rotor only through the existing AGE rings.
3. Exercise multiple rotor positions without remeshing.  Record template and
   materialised node/element counts, meshing calls, topology imports, solve time,
   and peak resident memory; performance numbers are informative, not pass/fail,
   at this stage.
4. Compare gauge-invariant quantities already used by the fixture tests: winding
   flux linkage from opposing coil sides, coil flux-density magnitude, and torque.
   Add air-gap flux samples/harmonics if they are stable across mesh variants.
5. Check in the generator, its RNFoundry commit, all relevant options, fixture
   provenance, and tolerances.  Do not require RNFoundry in ordinary CI.

Exit criteria:

- The instanced and conventional cases agree within tolerances justified from the
  existing redraw-versus-sliding comparison.
- Stator and rotor instance counts are demonstrably independent.
- Rotor-position sweeps reuse both template meshes and update AGE coupling without
  a topology import.
- CI has a small one-position smoke test; the full sweep can run as an extended or
  release test.

### Stage 5 — Native compressed solver consumption

**Goal:** obtain the memory benefit that materialisation intentionally postpones.

Work:

1. Add a solver-side global-index view that maps `(instance, local node)` to a DOF
   and honours welded seams without duplicating template coordinates/connectivity.
2. Teach Cuthill–McKee/adjacency construction and assembly to iterate logical
   instance elements.  Keep an adapter that materialises for debugging and
   equivalence comparison.
3. Retain separate unknowns for non-welded instance nodes.  Periodic or
   antiperiodic algebraic identification is applied only from explicit
   `PeriodicConstraint` data.
4. Compare native and materialised matrix dimensions, sparsity pattern, residual,
   nodal solution (modulo gauge), forces, and torque.

Exit criteria:

- Native and materialised paths agree numerically on every Stage 1–4 case.
- Stored mesh memory scales primarily with template size plus instance metadata,
  not with the number of logical elements.
- The materialised compatibility path remains available behind a test/debug
  option for at least one release cycle.

#### Qualification status (2026-12-10)

**Stage 5 passed numerical qualification and the validation PRs have merged.**
The same-mesh evidence covers full-ring
zero-current sweeps and fresh-session controls, balanced load including
nonlinear steel, and asymmetric per-instance excitation under both legacy and
default PETSc. Topology and ordering reuse and the absence of production
native mesh materialization are checked. See [G5.6](https://github.com/crobarcro/xfemm/pull/86),
[balanced excitation](https://github.com/crobarcro/xfemm/pull/87), and
[asymmetric excitation](https://github.com/crobarcro/xfemm/pull/88).

The [independent 360° reference](https://github.com/crobarcro/xfemm/pull/89)
converged at all required initial points under both backends. The
as-authored and some refined meshes did not pass the physical gates.
The separate rotor and stator refinements identified a mesh-sensitive
default stress mask and a stator-side peak field error. Combining a
graded current-free rotor air collar and matched stator-air refinement
passed all four states on two independent redraw meshes under both
legacy and default PETSc. A third mesh with tighter sizes but no guide
edges also passed both backends and is the release reference. The
[registered CTest](https://github.com/crobarcro/xfemm/actions/runs/48650982691)
generated that reference and passed all four states under legacy and
default PETSc. The independent physical and materialized same-mesh gates
remain separate. See the fixture provenance for exact profiles, acceptance
margins and the historical unsuccessful mesh controls.

The [AGE follow-ups](https://github.com/crobarcro/xfemm/pull/92) verify
relative-angle behavior and explain the original sector redraw-contour
discrepancy with independent refined redraw weighted stress and fixed-current
virtual work. They do not remove G5.8's full-ring force/torque requirement.
The [C++ result adapter](https://github.com/crobarcro/xfemm/pull/91)
expands geometry only when explicitly opening FPProc, and the corrected
[standalone benchmark](https://github.com/crobarcro/xfemm/pull/90) measures
solves without that adapter or expanded native topology. A
[pre-merge integration build](https://github.com/crobarcro/xfemm/actions/runs/48651071453)
of the seven review branches passed all seven ordinary jobs, including
Triangle, Tangle, PETSc, the original issue #81 regressions, sanitizers,
Python, GNU Octave and MATLAB. This run predates the Stage 6 changes.
The dated runs below document individual steps towards qualification.

#### G5.5 validation evidence (2026-12-08)

The `native_machine_g5_5_test --full` sweep passed locally on Linux on
[`584bafb`](https://github.com/crobarcro/xfemm/commit/584bafbe22feff7c884d87e41fb5ae5cc122df2a)
on 2026-12-08. It used Tangle and the legacy conjugate-gradient solver at rotor
angles 0°, 5°, and 15°, with all three phase currents zero. The full ring had six
rotor and 36 stator instances, 240,906 nodes, and 478,500 elements.

| Rotor angle | AGE torque (N·m) | Max. native/materialised torque difference (N·m) | Max. B difference (T) |
| --- | ---: | ---: | ---: |
| 0° | 0.0109697 | 2.35e-13 | 1.67e-12 |
| 5° | -0.0178468 | 5.36e-13 | 5.83e-12 |
| 15° | -0.0178549 | 2.66e-12 | 5.72e-12 |

The native path did not materialise the mesh, and neither path rebuilt topology
during the sweep. The logical view stored 2,127,622 bytes versus 38,452,048 bytes
for its expanded equivalent (mesh storage, not peak process memory). Total test
time was 22m 51s, including the conventional solves and comparisons within the
instanced pair. The independently meshed sliding `.fem` reference converged at
all three angles, but `--full` does not compare its fields or torque with the
full ring. This run does not qualify full-ring PETSc or nonzero-current cases.

See the [G5 checklist](instanced-mesh-task-breakdown.md) for sector CI and
remaining qualification. This closes the zero-current legacy full-ring
native/materialised comparison, not all Stage 5 exit criteria.

#### Default PETSc full-ring check (2026-12-08): initial allocation failure

On [`bddca82`](https://github.com/crobarcro/xfemm/commit/bddca82af199debc50a2c8acc2218527e7a3d15c),
the same zero-current fixture was tested with pinned Tangle and PETSc 3.19.6
(complex double, MPIUNI), using default xfemm CG + ILU(3). The local harness
limited the reused-session sweep to 0° and 5° without changing the checks
or tolerances.
The independent sliding `.fem` solver converged at 0°, but the materialised
instanced solver aborted while preallocating its sparse matrix. A separate
cold 5° run (`--full --single`) also completed the independent solve and
aborted at the same materialised allocation. In both runs PETSc requested
15,231,040,960 bytes in `MatSeqAIJSetPreallocation_SeqAIJ`, reported out of
memory, then exited with a segmentation fault/abort.

The subsequent 5° step, native solve and native/materialised comparisons were not
reached. This is an allocation failure, not evidence of PETSc nonconvergence
at either angle. No solver fallback or settings changes were used.

#### Default PETSc full-ring check (2026-12-09): 0° to 5° passed

[PR #85](https://github.com/crobarcro/xfemm/pull/85), merged as
[`e85c956`](https://github.com/crobarcro/xfemm/commit/e85c9569676041df1308eba0d18cab6bef91c00a),
bounds initial sparse row allocation and batches magnetic weighted-stress mask
assembly. The allocation fix alone got past the crash, but the 0° materialised
torque post-processing stage still took 874 seconds. With mask batching it took
about 2 seconds; this is a post-processing improvement, not a speedup of the
magnetic linear solve.

With both fixes, the local sweep passed at 0° and 5° (same session), with the same
fine mesh, zero currents, default PETSc CG + ILU(3), and unchanged tolerances.
The 240,906-node, 478,500-element, 42-instance run took 596.8 seconds and
1.18 GiB peak RSS. The matched legacy two-angle run took 838.42 seconds and
0.80 GiB. These are single runs; the legacy three-angle run above is separate.

| Rotor angle | Max. native/materialised torque difference (N·m) | Max. B difference (T) |
| --- | ---: | ---: |
| 0° | 1.96e-12 | 1.59e-10 |
| 5° (same session) | 7.19e-13 | 3.20e-10 |

This is same-mesh equivalence. The conventional sliding `.fem` input
converged at both angles, but `--full` does not expand that reference to
360° or compare its fields and torque with the full ring. The PETSc run did not
cover 15°, a fresh 5° start, or nonzero currents. A separately generated
360° reference comparison and nonzero-current qualification followed in G5.7–G5.8.
The historical coarse-sector convergence issue
[#81](https://github.com/crobarcro/xfemm/issues/81) was closed separately after
[PR #83](https://github.com/crobarcro/xfemm/pull/83).

#### G5.6 full-ring zero-current qualification (2026-12-10)

Both legacy and default PETSc passed the complete 0° → 5° → 15° sequence
and independent fresh-session 5° comparisons on the 240,906-node full
ring. G5.6 covers the same-mesh physics gates through force and both
weighted-stress and AGE torque, verifies topology/ordering reuse in
both paths, and checks that the native solver retains no expanded
node or element arrays. The fresh and reused 5° solutions were identical
within each path. See [commands, timings, and full diagnostics](instanced-mesh-benchmark.md#g56-full-ring-zero-current-qualification).

This run covers zero current on the same mesh. See the
[qualification summary](#qualification-status-2026-12-10) for the other cases.

### Stage 6 — Repeated-element optimisation and persistence

The [H checklist](instanced-mesh-task-breakdown.md#milestone-h--optional-optimisation-and-extension-backlog)
records the scope of each merged change. H1 and H2 optionally reuse isotropic
element geometry and linear contributions. H3 persists meshed templates.
H4 and H5 cover linear material frames and planar reflections. H6 adds
mfemm authoring and the RNFoundry example.

Other changes relevant to the next stages include
[nonlinear warm starts](https://github.com/crobarcro/xfemm/pull/93),
[session bindings](https://github.com/crobarcro/xfemm/pull/94),
[template ordering](template-ordering.md), [GAMG interpolation reuse](native-multigrid.md),
[welded point conditions](https://github.com/crobarcro/xfemm/pull/120)
and the [circuit checks](circuit-verification.md). These form the regression
baseline. The [serial machine comparison](benchmarks/serial-machine.md)
found that H1 and H2 together reduced volume assembly time but increased
memory and did not shorten the three solves overall. Keep the options
independent and measure complete solves.

## Extension roadmap

Start with **planar magnetostatics and prescribed currents**. A repeated
mesh defines connectivity. A motion group defines which occurrences move
together. A subdomain defines which unknowns can be eliminated together.
These three choices can differ. For example, six rotor tiles can move as
one rotor while each rigid pole pair is condensed separately and a thin
layer of air remains in the global solve.

| Stage | Milestones | Deliverable and decision |
| --- | --- | --- |
| 7 | I and early L1 | Separate topology, geometry, physics and solver state. Measure the actual interface size and factor storage before choosing a partition. |
| 8 | J then K | Solve a stationary offset with meshed air. Qualify rotation with a circular sliding interface and deformable air, then a rotor-fixed oval. |
| 9 | L then M | Reconstruct an exact linear solution from an interface solve. Compare explicit and implicit Schur complements, then test nonlinear and mixed partitions. |
| 10 | N | Qualify combined motion and condensation against the full system and a separate redraw. Publish supported cases, costs and limits. |
| Research | K5, M8 and O | Investigate alternatives only where measurements or geometry justify them. These do not block Stage 10. |

Stages 8 and 9 can proceed independently after their shared prerequisites.
A poor partition can stop a performance experiment
without delaying the geometry work. Likewise, linear condensation can be
qualified on the existing concentric fixtures before eccentric motion works.

### Stage 7 shared contracts

The [I1 sector and ring measurements](benchmarks/i1.md) supersede historical
timings for this starting point. The [I2 audit](instanced-mesh-identities.md)
separates volume ordering from placement and interface constraints and
documents the conservative physics revisions. The [L1 survey](benchmarks/l1.md)
retained 6,120 of 240,906 field rows for existing tiles. Test those first
and compare groups of three stator slots. Exact numerical equality across
rotations failed even for unit-coefficient interiors. Budget for independent
factors and sparse recovery on this machine. L7 confirmed exact reuse
across excitations and AGE positions, with no cold sharing between
rotated occurrences.

I3 provides a compressed coordinate snapshot.
[I4](instanced-mesh-distortion.md#i4-rigid-assembly-groups) updates rigid
groups atomically and I5 validates ownership of volume elements by range.
The [offline experiment](benchmarks/linear-tiles.md) and
[17-position sweep](benchmarks/linear-sweep.md) compare individual tiles
and stator triples with full sparse refactorisation. They eliminate blocks
**after** ordinary global assembly.
[I6](instanced-mesh-condensation.md#native-element-contributions) now
separates triangle equations from ordinary global insertion. The
[I7 diagnostics](instanced-mesh-identities.md#i7-session-diagnostics) report
actual preparation work independently of changed solver inputs.

[L2](instanced-mesh-condensation.md#l2-native-classification) and
[L3](benchmarks/native-blocks.md) reproduce the retained counts and
constrained system from native local blocks.
[L4](benchmarks/native-schur.md) verifies local elimination on exact
examples, a sector and the closed ring.
[L5](benchmarks/native-retained.md) solves the retained system alongside
the full control on periodic and antiperiodic sectors and the ring with
an independent winding.
[L6](benchmarks/native-recovery.md) publishes the verified recovered
field in a separate linear diagnostic. The independent full-ring redraw
and electrical tests pass on that path and on the original nonlinear
controls.
[L7](benchmarks/native-reuse.md) compares exact local reuse with forced
L6 rebuilding across excitation and 17-position sweeps. It recomputes
all local loads and the global interface system.
[L8](benchmarks/native-implicit.md) verifies implicit actions and recovered
fields against both explicit partitions. Implicit application reduced
trace storage. It was faster on the sector and slower on the ring.
[L9](benchmarks/native-qualification.md) compares both explicit ring
partitions and implicit sector tiles against ordinary packed PCG and
PETSc GAMG. Exact numerical reuse pays on repeated linear ring solves.
Keep both partitions for subsequent comparisons and keep the sector
recommendation limited to changing loads. The benefits depend on the
workload and require extra memory relative to packed PCG. Retain the
current defaults.

[M1](benchmarks/native-newton.md) checks full and incremental Newton
systems on analytical examples, signed sectors and the nonlinear machine
sector. It uses the complete constrained tangent as the source for local
blocks and rebuilds every factor.
[M2](benchmarks/native-tooth.md) checks the tangent of every steel
triangle at the actual iterate, including the two neighbours of a
locally saturated tooth.
[M3](benchmarks/native-symbolic.md) reuses the private pivot order and
fill pattern across changes of permeability. It rebuilds every numerical
factor and invalidates all patterns on a partition switch.
[M4](benchmarks/native-hybrid.md) keeps air and steel global and reuses
exact winding and magnet operators within each cold attempt. The
larger retained solve costs more iterations.
[M5](benchmarks/native-warm.md) verifies full-field warm starts,
exact repeats and one clean cold retry in both paths. The iteration
benefit depends on the drive. [M6](benchmarks/native-lagged.md)
uses lagged factors only to precondition full PCG. The tooth reversal
required bounded reuse and fresh factors on restart.
[M7](benchmarks/native-newton-qualification.md) includes those costs
in isolated cold and warm measurements. Ordinary solves won both
sector schedules. Keep the research paths opt-in. The
[N4 ring](benchmarks/nonlinear-motion.md) motivated the isolated
[N6 comparison](benchmarks/motion-cost.md) with both warm controls.

Keep the current path from `InstancedMesh` through `LogicalMeshView` to
`Static2DNative`. Extend the snapshot shared by the logical view and
materialiser as new placement models become available. Resolve material frames, boundary
data and circuit normalisation against that snapshot. Feed the same element
contributions either to ordinary global assembly or to subdomain assembly.
Both routes return a full field in the existing order and units.

```mermaid
flowchart TD
    T["Reference templates and welds"] --> G["Validated geometry"]
    P["Pose and distortion"] --> G
    G --> E["Element contributions"]
    F["Materials and sources"] --> E
    E --> A["Full assembly and solve"]
    E --> B["Local elimination"]
    B --> C["Interface solve"]
    C --> D["Interior recovery"]
    A --> R["Full field and residual"]
    D --> R
```

| State | Reuse condition | Counterexample to test |
| --- | --- | --- |
| Reference templates and connectivity | Same reference mesh, instance graph, welds, local orientation and indexing | Change a seam or reflect an occurrence. |
| Coordinates and frames | Same validated positions, frame policy and displacement parameters | Translate a magnet with a position-dependent direction. |
| Interface and ordering | Same partition, constraint support, retained set and graph used for ordering | Slide through a stencil change, then change the ring discretisation. |
| Local operators | Same actual matrix blocks in canonical order, including material state and boundary terms | Saturate one tooth or perturb one welded coordinate. |
| Loads and solution | Same sources, normalisation, imposed values and solve state for the same operator | Reverse a coil or change the area of one parallel conductor. |

The [template file](meshed-template-cache.md) remains a reference-mesh
cache. Track geometry updates separately from graph changes in
`AnalysisSession` and `FSolverAnalysisBackend`. A reused graph must still
refresh imported coordinates and post-processing geometry. A successful
edit invalidates older trials. A rejected edit leaves the last valid state
intact. A previous field may only be used as a checked initial guess.

### Stage 8 geometry

[J1](instanced-mesh-distortion.md#j1-rigid-motion-about-a-declared-centre)
applies a rotation about a fixed world centre followed by a translation.
It reuses I4's captured placements and checks the resulting coordinates,
fields and undo against a single explicit patch.
[J2–J6](instanced-mesh-distortion.md#j2-cartesian-displacements) add
absolute Cartesian, harmonic and collar displacements, validate the
welded mesh before publication and resolve material and source frames.
[J7](benchmarks/static-offset.md) qualifies fixed offsets with ordinary
solves on the full ring. The rotor stays rigid while the middle air
layer deforms. The comparison uses matching traces and a separate
Tangle redraw at each position.

[K1–K4](instanced-mesh-distortion.md#k1-circular-interface) check circular
air-gap element (AGE) traces, retain a stationary band inside deformable
air, and apply static, dynamic and mixed offsets and rotor-fixed harmonics.
[K6](benchmarks/eccentric-machine.md) compares pull and torque with
conforming redraws, stress and fixed-current virtual work. Keep physical
clearance, mesh quality and room for the band as separate checks. Reject
an undersized collar. The 95% displacement use case exceeds the original
collar. A [mapped conforming strip](benchmarks/mapped-strip.md) now
covers matched full traces. [Session calls](annular-motion.md) allow
absolute translation and discrete angle changes. Keep general K5 open
for nonmatching machine traces and convergence under rotation.
The [continuous annulus experiment](benchmarks/conformal-annulus.md)
tests a linear Fourier coupling to avoid the observed torque step.
Use the [measured envelope](benchmarks/annular-sweep.md) to distinguish
a solvable displacement from a converged load.

### Stage 9 subdomain solves

Follow the [condensation design](instanced-mesh-condensation.md). Begin
with an exact linear two-subdomain check, then assemble the retained
system with the existing coupling and constraint rules. Recover every
interior unknown before computing residuals, accepting a trial or opening
FPProc. Gate numerical reuse on operator equivalence and measure a hybrid
that leaves saturating steel and moving air uncondensed.

### Stage 10 combined acceptance

[N1](benchmarks/partition-shift.md) traces motion and actual assembled
block changes to each volume owner, including air that remains global.
The J7 shift preserves the stator operators and changes the air bridge.
Even the translated rotor differs under L7's exact key.
[N2](benchmarks/motion-reuse.md) verifies actual per-owner factor and
Schur reuse against forced rebuilding. Both full-ring partitions keep
36 stators through the shift. An AGE-only turn keeps all 12 sliding
machine operators, a collar edit keeps eight and a distributed rotor
distortion keeps four. Continue to compare exact coefficients. Keep
warm-start eligibility independent of operator reuse.

[N3](benchmarks/linear-motion.md) qualifies both linear air partitions
against materialised fields and ordinary native solves. It checks the
two recovered fields independently against remeshed J7 full rings at
(+0.10, 0) and (0, −0.20) mm. These are cold linear field starts.
Keep explicit and implicit recovery opt-in.

[N4](benchmarks/nonlinear-motion.md) checks saturated nonlinear
motion with asymmetric loading, ovality and a rejected move. Compare
every field to a fresh session, including the unchanged repeat. Both
compact air partitions passed. The independent compact redraw checks
force, torque, linkage and coenergy. The 12-pole nonlinear case uses
one owner per tile and exceeds the steel table, so it checks numerical
consistency only. Preserve these limits in the N5 support matrix.

[N5](native-session-options.md) exposes an opt-in method and partition
selector plus absolute eccentric positions through the C++ session,
Python and the MATLAB/Octave MEX gateway. The named rotor air material
selects sliding-collar ownership. No new file options or defaults are
introduced. The compact MATLAB test passed on R2024b.

[N6](benchmarks/motion-cost.md) separates compact PR checks from a
bounded full-ring job. It compares exact packed tiles to ordinary
packed PCG and PETSc GAMG at three distinct positions, then tests
rejection and an unchanged warm repeat outside the cost comparison.
The rotor-fixed displacement preserves drawn coordinates across
positions. Retain the ordinary default.

The [stator-fixed sweep](benchmarks/fixed-motion.md) changes drawn
coordinates over one pole pitch. The ordering and symbolic patterns
survive while each move clears the warm field. The lower-strength
bonded magnets keep the annealed steel inside its published DC range.
Treat this as a separate numerical workload for the O2 decision.
Physical qualification of the original nonlinear ring remains open.

Keep local parallelism opt-in and serial execution available to outer
optimisers. The [coarse-ring and pool measurements](benchmarks/coarse-packed-boundary.md)
show why the duration of one solve and throughput across independent
simulations need separate comparisons. A new Newton plan starts serially.

Use three independent checks. First compare with the materialised and
ordinary native solutions on identical distorted triangles. Then compare
physical observables with a separately drawn full annulus. Finally compare
end-to-end cost against the current solvers using the
[benchmark protocol](instanced-mesh-benchmark.md#extension-benchmarks).
Keep unsuccessful cases and unsupported combinations visible. A correct
path may remain experimental if it has no measured advantage.

## Test matrix

| Level | Mandatory cases | Principal assertions |
| --- | --- | --- |
| Unit | transform, seam ordering, closed ring, invalid seam, index overflow | deterministic maps, positive elements, precise diagnostics |
| Mesher | Tangle/Triangle differential fixtures, line/arc match, periodic without AGE, AGE, one Tangle template | ordered conformity; correct engine diagnostics; field constraints emitted only when requested |
| Solver | independent instance fields, alternating coils/magnets, periodic control | residual and field/energy/force agreement |
| Session | current change, instance-layout change, AGE angle change | correct cache invalidation and import/meshing counters |
| MATLAB | current fixture API plus an instanced smoke case | no interface regression and correct result shapes |
| Machine | redraw, sliding, materialised instancing, native instancing | flux linkage, flux density, torque, topology reuse |

Numerical tolerances must be stored beside each fixture and justified.  Topological
properties (counts, connectivity validity, seam ownership, mapping determinism,
number of mesh calls) are exact assertions and must not use numerical tolerances.

## Pull-request sequence

For Stages 7–10 use the [next work sequence](instanced-mesh-task-breakdown.md#next-work).
Stages 0–6 followed this sequence.

1. real Tangle dependency/backend integration and differential characterization;
2. `MeshingRequest` compatibility migration;
3. instanced value model and materialiser;
4. Tangle template integration;
5. session/provenance and physics overrides;
6. RNFoundry fixture generation and machine equivalence;
7. native solver view/assembly;
8. optional optimisations and persistence.

Each PR should state which exit criteria it satisfies, include before/after mesh
pipeline diagrams when contracts change, and avoid mixing numerical optimisation
with representation changes.

## Risks and explicit mitigations

- **Near-coincident nodes are welded incorrectly:** weld only declared ordered
  seams; use coordinates solely as validation.
- **Seam ownership loses a physical boundary:** define marker merge rules and
  reject conflicts rather than choosing one side.
- **Instancing accidentally imposes symmetry:** independent DOFs are the default;
  only explicit periodic constraints identify or sign-link fields.
- **Reversed elements** can invalidate the solve. Apply the H5 corner
  permutation for declared reflections and check signed area after deformation.
- **Physics metadata is confused with mesher region attributes:** retain provenance and
  resolve per-instance physics in prepared analysis, not in `SolverMesh`.
- **AGE indices become stale after welding:** remap every ring, quadrature, and
  node-index reference through the same checked node map.
- **Legacy API regressions** should be caught by keeping the materialised
  compatibility route and tests alongside the compressed path.
- **RNFoundry makes CI fragile:** pin only the external fixture generator; commit
  generated inputs/results and run normal tests without RNFoundry.
- **A full-machine benchmark is too slow:** use hand-authored unit cases and a
  one-position machine smoke test on every build; reserve full sweeps for extended
  testing.

## Definition of feature completion

Stage 5 established the original completion criterion. Users can mesh
independent stator and rotor tiles once, assign per-instance electromagnetic
metadata, couple them through AGE, solve without expanding stored topology
and obtain equivalent results on the qualified cases. Keep that baseline
available throughout Stages 7–10. Each extension has its own exit checks in
the [task breakdown](instanced-mesh-task-breakdown.md#next-work).
