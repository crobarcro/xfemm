# I2 | State dependencies for instanced solves

Read `AnalysisSession::prepared().identities` after successful synchronization.
The first six fields are value fingerprints of the committed mesh, shared by
both adapters. The last five count input changes **within one session**.
Check dirty flags before consuming prepared data. A counter may advance
conservatively, and two unrelated sessions can have the same counters.

| Key | Inputs | Consumers |
|---|---|---|
| reference | Ordered template connectivity, markers, regions and seam declarations | Volume graph and template traversal |
| layout | Occurrence order and template choice, corner parity, oriented welds | Logical indexing, volume graph, both orderings together with reference |
| geometry | Template metres, placement, weld indexing and ordered seam nodes | Canonical coordinates, areas, gradients, position functions, output |
| orientation | Rotation and reflection | Material frame preparation |
| interfaceTopology | Remapped pairs and signs, AGE identifiers, ring and quadrature connectivity | Coupled graph, in combination with volume and constraint support |
| interfaceData | Interface topology plus base angles, lengths, radii, centres, shifts, weights and positions | Imported boundary and AGE data |
| frames | Orientation, material or override edits | Rotated tensors, constant magnet directions |
| coupling | Base interface changes or a session AGE angle edit | Positioned stencils and weights |
| coefficients | Material preparation or replacement of region assignments | Constitutive inputs |
| system | Operator, placement, interface or potentially nonlinear drive edits | Numerical assembly |
| load | Sources, geometry, prescribed shifts and operator edits | RHS assembly |

## What changed on master

* The historical template hash includes coordinates. The layout hash includes
  rigid placement and ordinary closures, and cannot alone see a cross-tile
  AGE. The materialised hash also mixes coordinates and connectivity.
  Keep those diagnostic contracts intact. The new view keys use **resolved**
  constraints because even the circular order of a ring can change.
  Original placement bits are deliberately significant. Hashes carry a
  collision risk and are inappropriate as proof of numerical equality.
* Both Cuthill–McKee and template traversal order volume adjacency. Neither
  needs view pointer equality or an unchanged closure sign. A new validated
  compressed view may reuse the permutation and bandwidth. Reflections
  currently change corner order and conservatively lose this reuse. A future
  symbolic solver must additionally key on constraints, partition and
  potential interface fill. For moving AGE use the union of stencil support
  or check the positioned graph each time.
* The expanded oracle retains the old-to-new permutation for an instanced
  import only. Refresh coordinates in that order in centimetres. Changes to
  imported constraints or label mapping reload the mesh and replay the
  permutation. Conventional meshing retains the original generation token.
  Neither the compressed mesh nor its elements acquire an array of keys.
* TiledModel authoring still resolves repeats, closure, welds and overrides
  after template meshing. H3 owns the mesher inputs and reference data
  only. A template cache hit conveys no permission to reuse a placed graph
  or operator. H1 isotropic stiffness and H2 volume batches in
  `native_static2d.cpp` remain local to a solve attempt. Explicit options
  and existing eligibility tests still apply. No cross-step cache was added.

## Edits, results and limits

A prescribed current change preserves linear operator inputs. A B-H table
anywhere in the prepared materials makes that change potentially nonlinear.
The AGE angle changes coupling and can also change the RHS after prescribed
values. Both edits remain eligible for the existing opt-in verified field
seed. Material, placement, mesh, override, mode and seed policy changes
discard it. Rebuilding the system and checking the nonlinear residual,
including the existing cold retry, remain necessary.

A placement setter stages just the changed transforms. Mesh getters show
the committed geometry until preparation, synchronization or solve. During
staging, trial acceptance and backend access to the solved field are blocked.
Setting the original transform cancels that edit. An invalid weld or
collapsed triangle rejects the staged placement and restores access to the
previous revision. Successful commitment expires the trial and backend
field, including native FPProc expansion. Independently copied results
remain snapshots. A replacement mesh also undergoes placement validation
before displacing an existing mesh. Initial installation remains lazy.
These checks cover geometry, not every subsequent physics or solver failure.
The I4 group API below uses the same validation transaction.

Translation preserves the frame but changes the sampling point of a Lua
magnet direction. Key such functions on geometry **and** frame/source
inputs. Re-evaluate them at physical centroids. Recompute circuit areas and
current densities on each solve across all participating regions. Even an
unchanged neighbouring tile may need a new load. A complete mesh replacement
is conservative about physics because it can replace labels and overrides.
Only equality of actual local constrained coefficients (including the
current Newton tangent) can justify numeric factor reuse. A Schur block
additionally depends on interior-to-boundary and boundary blocks, and
condensed loads depend on both the operator and sources.

## Coordinate snapshots and element ownership

I3 moves the reference geometry, transforms and first-encounter indexing
into [CoordinateSnapshot](../cfemm/libfemm/mesh/LogicalMeshView.h).
The logical view owns the value. Keep the session's shared pointer to that
view to retain a snapshot through a later placement edit. The materialiser
builds a temporary snapshot using the same weld plan, evaluator and marker
rules. It still constructs and validates triangles, edges and constraints
separately. FSolver and FPProc consume metre coordinates with their existing
unit conversions. Dense x and y arrays are consumer workspace.

For a given instance, exception j with local index k has exactly k − j
new nodes before it. The inverse lookup skips every exception at or before
the desired rank. Batched lookup advances a cursor through the same sorted
exceptions. This removes the redundant inverse weld map, the construction
array of representatives and the per-batch assigned bitmap. On the ring,
the view storage estimate falls from 2,360,766 to 2,255,902 bytes. The
exported incidence and coordinates match the L1 SHA-256 exactly.

I5 [ElementPartition](../cfemm/libfemm/mesh/ElementPartition.h) owns sorted,
half-open ranges of logical volume triangles. It rejects gaps and overlaps,
merges adjacent equal owners and reserves Global for explicit uncondensed
ownership. The byInstance constructor provides whole-tile and group plans.
Ranges can split one instance or span several. Coordinate-only edits can
reuse this description. A different reference or welded layout requires
revalidation. Material-based policies must also check any classification
inputs they depend on. A partition alone says nothing about reuse of a
factorisation or a load.

## Group edits and element assembly

[I4](instanced-mesh-distortion.md#i4-rigid-assembly-groups) binds groups to
a session and mesh installation. A failed weld restores the old placements
without touching the view, result, order or trial revision. A successful
change follows the same refresh path as a staged edit. Distortion quality
and clearance checks remain future work.

[I6](instanced-mesh-condensation.md#native-element-contributions) separates
the signed triangle equations from insertion. H1 still checks actual welded
geometry. H2 only replays linear contributions within the same solve attempt.

## I7 session diagnostics

Call `AnalysisSession::diagnostics()` to read the active mesh payload,
view and materialisation counts, last placement validation, last successful
synchronization and last successful solve. Native expanded bytes are zero
unless requested with `diagnostics(true)`. That estimate temporarily counts
unique edges. The benchmark uses the same estimates. They exclude backend
storage, allocator overhead and other copies of the mesh.

* `sync.requested` is the edit mask on entry. The flags in `sync` compare
  committed identities across this call, even if earlier mesh preparation
  cleared a dirty bit. Changes in geometry can affect circuit areas and
  position functions. Changes in coupling include AGE movement, while
  `interfaceTopology` tracks the base support. The system and load flags
  describe invalidated inputs. Ordinary solves still assemble both.
* `sync.work` measures actual FSolver ordering builds and time, mesh imports
  and coordinate refreshes. Other adapters default to zero. Explicit no-op
  synchronization records zero work. Each solve includes a synchronization,
  so read the report immediately after any explicit preparation of interest.
* A rejected placement records its status and validation time, preserving
  the previous successful synchronization and solve. Preflight rejections
  and no-op groups skip validation. Synchronization wall time includes
  validation for staged edits and ordering if needed. Immediate group
  validation precedes synchronization. Backend solve time excludes both.
  See also the existing native attempt reports and planar phase statistics
  for retries, iterations, volume assembly and linear solves.
