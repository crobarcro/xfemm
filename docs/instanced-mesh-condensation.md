# Static condensation of instanced subdomains

**Proposed design for [I, L, M and N](instanced-mesh-task-breakdown.md#next-work).**
Eliminate private degrees of freedom (DOFs) of a tile or a group of
elements, solve for the retained field, then recover the full solution.
This is exact block elimination up to solver error. It works with first-order
triangles because nodes can be interior to a **subdomain** even when no
node is interior to a single triangle.

The algebra requires independent, invertible interior blocks. It does
not require congruent tiles, identical material states or field symmetry.
[Distortion](instanced-mesh-distortion.md) mainly changes how much of the
numerical work can be shared. Start with real planar magnetostatics,
prescribed currents and linear material. Preserve the ordinary native and
materialised solvers as controls.

## Partition and ownership

Build ownership on the welded global node map in
[LogicalMeshView](../cfemm/libfemm/mesh/LogicalMeshView.cpp). Numbering for
a local factorisation is independent of [global or template ordering](template-ordering.md).
Assign each volume element to exactly one subdomain or to the uncondensed
region. One occurrence per subdomain is a starting experiment. Also measure
grouped tiles and separate rigid solids, moving air and nonlinear steel.

| Retain in the first implementation | Reason |
| --- | --- |
| Nodes shared by subdomains, including vertices shared by three or more | All owners must see one canonical value. |
| Every node touched by an uncondensed element | Those element contributions remain global. |
| Both sides of every AGE, including all possible interpolation support over the sweep | Moving stencils may reach beyond the current sector or neighbouring tile. |
| Endpoints of periodic and antiperiodic pairs, prescribed nodes and the gauge anchor where applicable | Apply the established constraints once and recover the correct signs and values. |
| Any additional global unknowns if supported later | Local elimination must never hide a coupling between interior blocks. |

All remaining free nodes whose equations belong exclusively to one
subdomain are candidates for its interior. Verify the absence of cross-domain
interior edges after accounting for all coupling terms. A weld internal to
a grouped subdomain can become private. A point source on a welded node
still contributes once. Reject invalid ownership and unsupported constraints
before factorisation. A subdomain with no interior contributes directly.

### L2 native classification

[NativeDofPartition](../cfemm/fsolver/NativeDofPartition.h) scans incidence
in logical order and records a unique owner or a combination of retention
reasons for every welded node. Both endpoints of a fixed side and each
prescribed point stay global, including the existing gauge. A point current
also stays global for single insertion. Mixed sides contribute locally.
Reserve both AGE rings, the auxiliary node list and every quadrature index
regardless of current weights. Recompute after a support or property change.
Only the experiment allocates the owner and reason arrays. The classifier
does not create a gauge, impose a symmetry or establish invertibility.

The full-ring test repeats classification after an I4 rotation. In both
placements it retains 1,440 AGE nodes and 360 prescribed rows. The unique
totals match [L1](benchmarks/l1.md) at 6,120 rows for tiles and 3,504 for
stator triples. Every private incidence belongs to its assigned domain.

## Local elimination

For one subdomain omit its index and write $i$ for private and $b$ for
retained local indices. Local contributions include the complete load,
including sources, boundary terms and any prescribed-value shifts applied
locally. Initially keep prescribed nodes in $b$ and impose their values
globally. Do not apply their shifts twice.

$$
\begin{bmatrix}K_{ii}&K_{ib}\\K_{bi}&K_{bb}\end{bmatrix}
\begin{bmatrix}x_i\\x_b\end{bmatrix} =
\begin{bmatrix}f_i\\f_b\end{bmatrix}.
$$

Factor $K_{ii}$ once. In the equations below, $\operatorname{solve}(K,v)$
means a solve with that factor. Never construct an explicit inverse.

$$
W=\operatorname{solve}(K_{ii},K_{ib}),\qquad
q=\operatorname{solve}(K_{ii},f_i).
$$

$$
S=K_{bb}-K_{bi}W,\qquad g=f_b-K_{bi}q.
$$

In the explicit path form $S$ with bounded batches of columns. Discard $W$
unless its storage has been justified. Let $P_s$ gather retained global
values $z$ into subdomain $s$ in local order. Let $K_G,f_G$ contain the
remaining contributions, including the AGE. Before imposing global conditions,

$$
\left(K_G+\sum_s P_s^T S_s P_s\right)z
=f_G+\sum_s P_s^T g_s.
$$

Apply fixed values and ordinary periodic or antiperiodic constraints in
the same order and with the same signs as the ordinary path. Keep the
existing gauge convention. If signed elimination is later folded into
$P_s$, remove the corresponding global operation. For nonzero prescribed
values include the known-value load shift consistently. Recover each
interior with

$$
x_b=P_s z,\qquad
x_i=\operatorname{solve}(K_{ii}, f_i-K_{ib}x_b).
$$

For the implicit variant use the same condensed load and recovery. Apply
each local operator to a vector $v$ by computing

$$
Sv=K_{bb}v-K_{bi}\operatorname{solve}(K_{ii},K_{ib}v).
$$

This avoids storing dense Schur blocks but requires local solves at every
operator application. Count them. Use a symmetric positive-definite method
only when the constrained system and preconditioner justify it. Diagnose a
singular interior by domain and component, checking disconnected regions,
constraints and the gauge. Repartition or leave the component global under
an explicit policy. Never insert an arbitrary diagonal shift.

### Two-domain regression

Use two domains with one private node each and one shared retained node.
In local order $(i,b)$ both contribute the same matrix, but the first has
load $(2,0)^T$ and the second $(0,0)^T$.

$$
K^{(1)}=K^{(2)}=\begin{bmatrix}2&-1\\-1&2\end{bmatrix},\qquad
K_{\mathrm{full}}=\begin{bmatrix}2&0&-1\\0&2&-1\\-1&-1&4\end{bmatrix}.
$$

Each local Schur block is $3/2$. The two condensed loads are $1$ and $0$.
The shared solution is $1/3$, and the two private values are $7/6$ and
$1/6$. Substitute them into the full system with load $(2,0,0)^T$. Swapping
which tile is excited swaps only the private values. This catches accidental
load sharing and missing or duplicated interface contributions. As a second
control prescribe the shared value as $1$ and check the two private values
are $3/2$ and $1/2$. With the sign convention $Kx-f$, the reaction is $2$.

## Native element contributions

I6 uses one evaluator in [Static2DNative](../cfemm/fsolver/native_static2d.cpp).
For logical triangle `e`, it returns six symmetric upper entries in oriented
local order (00, 01, 02, 11, 12, 22) and three RHS entries. Both already
have the signs and scaling used by the solver. This includes mixed side
conditions, resolved sources and any Newton correction. Only the current
iterate is read from the linear system during evaluation. The existing
connectivity supplies the permuted DOFs to the ordinary scatter. Point
sources, prescribed values, signed pairs and AGE stay global.

H1, H2 and unoptimised assembly use this same scatter, including H2
replay. No new arrays scale with the expanded element count.
[Native tests](../cfemm/fsolver/test/native_static2d_test.cpp) compare
the constrained matrix, load and A/B/H against materialised assembly
for all four switch combinations, both periodic signs, a mixed edge and
a point source.

### L3 local assembly and full scatter

The opt-in C++ diagnostic `FSolverAnalysisBackend::setNativeAssemblyPartition`
takes a shared immutable I5 plan. A null plan restores direct insertion.
A stale volume plan, a materialised session or nonlinear material in use
causes an explicit error. There is no automatic substitution of another
assembly path. The [machine comparisons](benchmarks/native-blocks.md)
exercise both tiles and stator triples.

Each domain has distinct logical node IDs sorted within its interior and
trace. A shared node has a local entry in each incident domain and one
global equation. The I6 evaluator fills sparse upper rows for Kii, Kib
and Kbb and the corresponding local RHS. The trace can contain every row
of a domain. Explicit global elements go directly into the full system.
Scatter each accumulated block through the existing solver permutation.
Keep the AGE contribution already in the system, apply canonical point
sources and prescribed values once, then impose signed constraints.

The diagnostic rebuilds its maps and blocks for each assembly. They are
temporary solver workspace and can scale with the full mesh. The default
path allocates none of them.

### L4 explicit local blocks

The optional partition observer receives one read-only
[NativeLocalBlock](../cfemm/fsolver/NativeLocalBlock.h) at a time before
scatter. Its reference is valid only during the callback. The benchmark
constructs a [NativeLocalSchur](../cfemm/fsolver/NativeLocalSchur.cpp) for
each domain. Local trace index zero corresponds to `nodes[interior]`.
`coefficient(i,j)` reads the packed symmetric matrix and `load()` gives
the reduced load in that same order. Prescribed values remain trace
unknowns. The global source, AGE and constraint operations stay outside
the callback.

The portable reference implementation assumes a real positive-definite
interior. It chooses the active vertex of least degree, breaking ties by
local row, and updates the sparse symmetric graph during LDLᵀ elimination.
The triangular solves traverse pivot order while addressing the original
rows. One factor serves the load and all coupling panels (32 columns by
default). Only the upper triangle of S is formed. No inverse or full
recovery map is stored. An empty interior passes through Kbb and fb.
An empty trace still requires a valid factor.

Reject a non-finite pivot or a pivot at most 64 machine epsilons times the
absolute original diagonal. This conservative threshold may reject a
poorly conditioned SPD block. The failure identifies the domain, logical
pivot node and connected interior component in the original nonzero
graph. No shift, repartition or alternate solver is attempted.

The [analytical tests](../cfemm/fsolver/test/native_local_schur_test.cpp)
precede the [sector and full-ring checks](benchmarks/native-schur.md).
The diagnostic compares local reactions and private equations, discards
the factor and S, then scatters the original rows for the ordinary solve.
L5 uses the same local calculation in a separate diagnostic. No factor
or load is shared across domains or steps.

### L5 retained solve

With a linear assembly partition, the opt-in C++ call
`setNativeAssemblyPartition(plan, {}, true)` requests a second system on
the same backend. The public trial, `solvedSystem()`, warm seed and
postprocessor still use the ordinary full solve. Only the solve report
contains the retained values. See [results and reproduction](benchmarks/native-retained.md).

[NativeRetainedSystem](../cfemm/fsolver/NativeRetainedSystem.cpp) sorts
the unique retained rows in full solver order and builds a reverse map.
The L3 classifier supplies the logical set. Apply the ordinary permutation
to each trace node before mapping to compact indices. Keep both ends of
signed pairs, with one row per welded node. A contribution addressing a
private node through a global operation is an error.

1. Insert the actual AGE weights at the current angle and each explicitly
   global triangle directly into the retained system. Use the same
   contributions as the ordinary native assembly. Distribute the remaining
   triangles to the L3 blocks, condense each once and add the packed upper
   triangle and load on its own trace. Release its factor before the next
   domain. The diagnostic assembles independently of full matrix snapshots.
2. Add each canonical point current once. Collect prescribed values from
   points and sides, coalescing repeated endpoints and rejecting conflicting
   prescriptions. Shift the free load through the backend's `set_value`.
   Use the exact equation $z_r=v$ on each prescribed row. This normalises
   the row even if a component with a single retained anchor has zero Schur
   stiffness. No free equation receives a diagonal shift.
3. Apply periodic and antiperiodic constraints in native order through the
   existing backend. Before insertion, reserve the union of the two
   endpoints' neighbours in that order. PETSc AIJ gets per-row counts for
   both triangles and explicit structural zeros at future couplings.
   Without those zeros the first final assembly can discard spare capacity
   and subsequent signed operations repeatedly grow the matrix. Legacy
   uses a zero bandwidth hint so constraints search all retained columns.
4. Solve cold and recompute the true residual from the constrained upper
   triangle and load. Reject nonconvergence, non-finite results and a
   relative residual above 1e-5. The diagnostic requires at least one
   retained row. A null plan restores direct insertion.

The [analytical tests](../cfemm/fsolver/test/native_retained_system_test.cpp)
include noncontiguous rows, a shared trace, two signed endpoints with a
direct coupling, a prescribed load shift and a sole anchor. The
[native tests](../cfemm/fsolver/test/native_static2d_test.cpp) also check
global elements, a welded point load and a sector with private nodes under
both signs. The tiled mesher now carries boundary format 7 into the
antiperiodic AGE coupling. Previously the seam sign was copied while the
coupling kept its periodic default, so the endpoint validation rejected
a matching antiperiodic sector.

### L6 field recovery

For the opt-in linear experiment, pass a fourth argument to
`setNativeAssemblyPartition(plan, {}, true, policy)`. The default
`NativeRecovery::None` retains the L5 behaviour. The two recovery policies
solve only the compact system. Both discard the packed Schur triangle and
reduced load after scatter. Each keeps the private load, the full solver
row of every private node and sparse $K_{ib}$ entries indexed by private
row and full trace row. There is no dense recovery matrix.

* `NativeRecovery::KeepFactors` moves each local factor into the recovery
  workspace until this solve finishes.
* `NativeRecovery::Refactor` saves the sparse upper triangle of $K_{ii}$
  and its logical IDs instead. During recovery, factor one trace-free
  block at a time. This repeats ordering and numeric factorisation. It
  avoids repeating the Schur panels.

Scatter the compact solution to its sorted full rows. In each domain
compute $u_i=K_{ii}^{-1}(f_i-K_{ib}u_b)$ in original local order and
scatter through the same logical-to-solver permutation used at assembly.
Prescribed values and signed endpoints are already part of $u_b$.
Reject missing, repeated, out-of-range or non-finite values. All-retained
blocks have no private work. A trace-free SPD block solves its own load.

Before publishing a trial, evaluate $r=f-Ku$ on the L3 full constrained
system. Check $\|r\|_2$ and $\|r_I\|_2$ against the same scale
$\|f\|_2$ (one if the load vanishes). The private check uses the full
load scale because an unloaded tile can have a nonzero field. The limits
are 1e-5 for the full system and 1e-8 for the private rows, in addition
to the L5 retained check. Failure aborts the attempt without a full solve.
The common native exit leaves solver units in `solution()` and writes
$4\pi\,10^{-5}u$ in Wb/m to `rhs()`. The trial and FPProc consume the
ordinary full-size vectors. With either L6 policy alone, no private state survives the solve.

**Verification cost.** This still assembles and stores the full matrix
for the residual, observers and equivalence checks. Neither its solution
nor a captured control field enters the back substitution. A production
implementation will need a residual action without the full matrix and
an explicit decision about consumers of `solvedSystem()`. See the
[measurements and commands](benchmarks/native-recovery.md).

### L7 exact local reuse

For the opt-in linear diagnostic call
`setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors, true)`.
Omit the final flag to force fresh L6 operators. Reuse requires a retained
solve, a partition and kept factors. An ordinary solve, the L5 diagnostic
and L6 refactor mode do not use the cache.

[NativeBlockCache](../cfemm/fsolver/NativeRetainedSystem.cpp) belongs to
one analysis backend. Installing a partition starts a new cache. A change
of ordering topology or a switch to materialised assembly releases the
generation. A stale partition still fails the ownership checks. With
unchanged connectivity, reassemble the actual elements on every solve.
This deliberately pays for material, frame, geometry, weld, side,
magnetisation and circuit evaluation before comparing operators.

1. Use the L3 local numbering, with private rows and then trace rows
   sorted by logical ID. Compare row lengths and sorted local column/value
   pairs of the symmetric upper triangle. Preserve structural zeros.
   Reject duplicate columns and non-finite values. The ordered map
   compares the complete keys, with exact floating-point equality. Local
   row numbers may map to different global rows. Each occurrence uses
   its own gather and scatter maps. We do not search for an equivalent
   permutation or round a coefficient to create a hit.
2. Match $K_{ii}$ to share the immutable LDLᵀ factor. Within this group,
   require $K_{ib}$ and $K_{bb}$ to match as well to share the packed
   Schur matrix. A trace-only change can therefore rebuild the Schur
   block with an existing interior factor. The diagnostic uses a single
   fixed factorisation and panel policy. A future choice of precision,
   pivot policy or algorithm must become part of this key.
3. Search the current assembly and the preceding successful one. Build
   a new generation with only the distinct operators needed now.
   Shared pointers retain the immutable numerics. Replace the previous
   generation only after the retained, private and original full
   equations pass. A failed attempt discards its pending entries. No
   history of earlier angles or current values accumulates.
4. Compute $g=f_b-K_{ib}^T K_{ii}^{-1}f_i$ for every occurrence and
   every point, even when the source appears unchanged. Rebuild global
   contributions, AGE weights, prescribed values, signed constraints and
   the interface system. Recover each interior with its own current RHS.
   No reduced loads, recovered fields, interface matrices, preconditioners
   or warm seeds are cached by L7.

The retained report counts builds and hits separately for interior
factors and packed blocks. A within-solve hit is a Schur hit from an
earlier occurrence in the current assembly. Blocks with no private rows
only count towards loads. Cache payload counts each exact key, factor
and Schur block once. With sharing enabled, `recoveryPayloadBytes`
counts the remaining per-solve recovery data. The two generations can
overlap during assembly. These payloads exclude spare capacity, map and
allocator overhead, full matrices and temporary work.

[Paired sweeps](benchmarks/native-reuse.md) compare both partitions
against forced L6 rebuilding. The repeated machine operators match
between solves. The rotated occurrences did not match one another
exactly in these measurements. Continue to budget a factor per domain.

### L8 implicit trace solve

Select `setNativeAssemblyPartition(plan, {}, true, NativeRecovery::Implicit, true)`
for the real, linear diagnostic. The last flag enables the same verified
generation lifetime as L7. Omitting it forces fresh factors. The selected
field backend still holds the original constrained equations for residual
checks, solution publication and post-processing. The trace solve is a
separate, explicitly selected matrix-free PCG implementation. No trace
matrix is passed to the legacy or PETSc solver. Requesting H3 on this
path fails. It never retries using an explicit Schur solve.

* [Local elimination](../cfemm/fsolver/NativeLocalSchur.cpp) factors
  $K_{ii}$ and projects the current load. Skip the packed triangle and
  the panel solves entirely. Only the exact interior key is needed.
  Its empty trace key is distinct from every explicit block with private
  rows. Even on a hit, use the new block's dimensions, coupling and RHS.
* [Retained assembly](../cfemm/fsolver/NativeRetainedSystem.cpp) sums
  sparse $K_{bb}$, global elements and AGE terms once into an upper
  triangle $B$. Reuse the recovery maps and sparse couplings to subtract
  $K_{ib}^T K_{ii}^{-1} K_{ib}v$ for each domain on each multiply. One
  work vector suffices for the largest interior. A block without
  coupling contributes no triangular solve to a multiply.
* For the prescribed vector $d$ and signed injection $P$, solve
  $P^T S P u=P^T(g-Sd)$ and recover $x_b=d+Pu$. A nonzero $d$ costs
  another operator application. Signed pairs have one free coordinate
  with weights $(1,1)$ or $(1,-1)$. This gives the signed sum of both
  equations, including both copies of an edge joining the endpoints.
  Pairs with both values prescribed must agree with the sign. Reject
  one-sided prescriptions and overlapping pairs because equivalence
  with sequential constraint averaging has not been established there.
* Factor $P^T B P$ afresh with the L4 sparse LDLᵀ kernel. This is the
  trace principal part before interior elimination, positive definite
  when the constrained full system is SPD. It omits the effects of
  interior relaxation. Rebuild even when only excitation changes.
  Check pivots and PCG curvature, cap iterations at 10,000 and stop
  on the requested relative Euclidean residual of the reduced equations.
  Reapply the operator for an independent trace residual, recover every
  private row and require the original L6 residual checks before cache
  publication. No gauge shift or extra symmetry constraint is introduced.

[Paired measurements](benchmarks/native-implicit.md) separate preconditioner
setup, solves, operator applications and recovery. L8 keeps the full
verification matrix and the cost of assembling it. The time and memory
of a production solver without that matrix remain unmeasured.

### L9 linear qualification

The [isolated benchmark](benchmarks/native-qualification.md) compares
ordinary packed PCG and PETSc GAMG with the two explicit ring partitions
and implicit sector tiles. It includes mesh preparation, validation,
ordering, solve, reconstruction and FPProc in each cumulative comparison.
Keep the independent L6 physical reference. A comparison on a single
tiled mesh cannot independently validate its winding or geometry.

The session normally caches a seed only after a checked nonlinear solve.
For this experiment, `setNativeLinearQualification(true)` on the native
analysis backend adds a true residual check on the original linear
equations. It requires linear materials and either an ordinary solve or
full recovery. This switch by itself never requests a seed. With
`setNativeWarmStart(true)` on the session, a successful solve can also
save its **full** field in internal units and solver order.

1. Use the normal backend, view, preparation and initial-state
   invalidation rules. Changing the linear diagnostic or installing a
   new partition clears the diagnostic seed. Excitation and AGE angle
   changes can reuse a compatible field. Numerical operator reuse is a
   separate choice.
2. Start the ordinary solver with the full vector. For explicit recovery,
   gather the prior field at retained rows in compact order. For implicit
   recovery, select one representative per free coordinate and apply the
   current signed injection and prescriptions. Form the residual against
   the current load and operator. The initial application counts towards
   implicit local solves.
3. Check the original equations before converting units or publishing a
   new field. Keep the L6 trace and private checks. A failed seeded solve
   may retry once with a fresh system, reset drive state, the same backend
   and no seed. Unverified factors never replace the last successful
   generation. Report seed use and any retry. Linear qualification never
   evaluates a nonlinear tangent from the seed.

The L4 minimum-degree algorithm interleaves symbolic updates and numeric
elimination. Report that combined time and the number of stored diagonal
and lower factor entries relative to the assembled interior upper slots.
No separate symbolic timing or cross-point symbolic cache is inferred.

## Integration with xfemm

1. In [native_static2d.cpp](../cfemm/fsolver/native_static2d.cpp) resolve
   welded geometry, per-instance labels, signed turns, circuit integrals
   and magnetisation before distributing contributions. Use one element
   calculation for ordinary and partitioned assembly. Include side terms.
   Apply canonical point sources exactly once at their owning equation.
2. Preserve the [linear backend](../cfemm/libfemm/linsolve/LinearSystemBackend.h)
   contract for an explicit retained system. Preallocate from actual retained
   adjacency, including dense local blocks and AGE couplings. Do not size
   every row from a global bandwidth. Treat implicit application as a
   separate capability with an explicit unsupported-backend diagnostic.
3. Carry maps between logical, subdomain, retained and solver order.
   Reconstruct into the existing full ordering before publishing results.
   Today [FSolverAnalysisBackend](../cfemm/fsolver/FSolverAnalysisBackend.cpp)
   reads internal warm seeds from `solution()` and scaled potentials from
   `rhs()` after `Static2DNative` converts the field. Preserve both unit
   conventions. Audit `solvedSystem()`, assembly observers and
   [FPProc](native-instanced-results.md) before introducing a reduced system.
   A reduced vector must never be exposed as a full result.
4. Check the original constrained equations on the recovered vector.
   Accumulate the full residual by local and global actions with constraint
   handling. For tests independently capture the ordinary full system at
   the same iterate. Keep full matrix snapshots and mesh materialisation
   out of production condensation. Account for full field vectors and any
   expanded post-processing geometry separately.

## Reuse rules

A shared template is a candidate for comparison. Establish block equality
in canonical local order after welding, material and boundary evaluation
and any permutations. For a rigid planar rotation of an isotropic linear
region, the rotated gradient dot products and areas are invariant before
weld adjustments. For anisotropic material the tensor must transform
consistently too. A hash may locate candidates. Verify the match before
reuse. Start conservatively with exact matches or a proven invariant
transformation. Treat tolerance-based sharing as a separate approximation
requiring an error study. Compare with forced rebuilding in every case.

| Reusable object | Required invariant | Example invalidation |
| --- | --- | --- |
| Ownership, ordering and symbolic factorisation | Same relevant graph, partition, constraint support and solver layout | A new seam, retained node or structural coupling |
| Interior numeric factor | Same $K_{ii}$ with the same factorisation policy | A stretched interior triangle or changed local tangent |
| Local Schur block | Same contributing blocks $K_{ii},K_{ib},K_{bi},K_{bb}$ or proven equivalent result | A changed boundary coefficient even when the interior factor remains valid |
| Condensed load | Same contributing $K_{ii},K_{bi},f_i,f_b$ after prescribed-value handling | Different current, magnetisation or circuit area |
| Assembled interface operator | Same local Schur blocks, gather maps, global terms and constraints | An AGE angle change can change only the interface operator. |

A change of load alone can reuse a linear factor and Schur block. Recompute
the condensed load and recovery. Distortion confined to the air can leave
all rigid linear solid blocks unchanged. A fixed nonrigid shape may require
one factor per occurrence and still allow reuse through a sweep. An
arbitrary time-varying map can require new factors everywhere. In all
cases compute the actual numerical effect of the canonical welds.

### N1 partition changes

Use the [partition trace](../cfemm/fsolver/NativePartitionChanges.h)
to compare two **successful native linear session solves** with the same
element partition. For example, after installing a stationary ring with
a conforming air collar and preparing its logical view,

```cpp
backend->setNativeAssemblyPartition(plan);
backend->setNativePartitionTracing(true);
session.solve();                        // establish a cold baseline
session.setDisplacements(shift);
session.solve();
const auto changes = backend->nativePartitionChanges();
for (const auto &entry : changes.domains) {
    const auto owner = entry.first;
    const auto &d = entry.second;
    if (owner != femm::mesh::ElementPartition::Global && d.factorInvalid()) {
        // The old private factor for this owner cannot be assumed valid.
    }
}
```

The report describes the inputs to local elimination in logical row
order, before prescribed values, signed constraints and AGE coupling.
The [full-ring experiment](benchmarks/partition-shift.md) uses the
ordinary L3 scatter without elimination. The same trace can accompany
L7. Tracing makes no cache decisions.

- Count a moved canonical node once globally and once in every incident
  owner. Count a touched triangle once when any corner moves. Geometry
  alone cannot prove equality of a material frame or a normalised load.
- `layout` covers the ordered private and retained node maps.
  `interiorPattern` includes structural zeros. The flags `ii`, `ib`,
  `bb`, `interiorLoad` and `traceLoad` compare the actual assembled
  blocks and RHS with exact equality. A cold or incompatible map
  invalidates all local dependencies. There is no motion count on a
  cold solve.
- A changed private block invalidates its numerical factor. Changes
  confined to either coupling or trace coefficients invalidate the
  Schur block while leaving that factor eligible. A pure trace matrix
  edit leaves the local reduced load unchanged. A current change may
  affect only the load. Always recompute the recovery with the new
  interface solution. The flags refer to the same owner across time.
  L7 can also find an identical operator at another owner.
- Explicit global volume gets its own entry under
  `ElementPartition::Global`, with all rows retained and no local
  factor. Tracing mirrors those contributions without changing their
  insertion order or exposing them to the local block callback.
  `interfaceChanged` tracks the remapped interface identities and
  requested AGE positions. `pointLoadsChanged` and `prescribedChanged`
  track the actual global insertions. Global terms are still assembled
  every time.
- A rejected geometry edit preserves the current result. A failed
  solve cannot publish a report or replace the comparison baseline.
  Read the report before the next edit, or take a copy. Reinstalling
  a plan disables tracing. Turning tracing off frees the history.
  Switching to materialised assembly or changing the ordering topology
  also discards the baseline.

This diagnostic holds one previous sparse assembly and its immutable
compressed view. Both generations can coexist during comparison, plus
a temporary byte per logical node for a geometry edit. No triangle
history or per-instance coordinate expansion is stored. Leave tracing
off in production timing runs.

### N2 motion reuse

Install one explicit plan with kept factors **once**, before moving any
nodes. Keep the plan installed when editing displacements, currents or
the AGE angle. Reinstalling the plan also resets the operator cache.

```cpp
backend->setNativeAssemblyPartition(plan, {}, true, femm::NativeRecovery::KeepFactors, true);
session.solve();
session.setDisplacements(shift);
session.solve();
const auto &reuse = backend->nativeSolveReport().first.retained.reuse;
const auto &decision = reuse.decisions.at(owner);
using Source = femm::NativeReuseStatistics::Source;
bool keptPrivateFactor = decision.factor == Source::SameOwner;
bool keptSchurBlock = decision.schur == Source::SameOwner;
```

Read the report before the next edit. Set the last argument to `false`
on a separate backend for a forced rebuild with identical recovery.
The [motion comparison](benchmarks/motion-reuse.md) checks this control
against the cache. Both paths assemble the current local equations and
global terms, project every load, solve the interface problem again,
recover all interiors and verify the original equations.

For each cached nonempty interior, `decisions` reports separately where
the factor and Schur block came from.

- `Built` means a numerical build. A trace-only change can require a
  new Schur block while keeping the factor.
- `WithinSolve` means another owner already supplied this operator in
  the current assembly. As in L7, first look for the complete operator
  here, then in the previous successful assembly. On a miss, search for
  just the factor in the same order.
- `SameOwner` and `OtherOwner` identify a previous-generation hit. When
  several previous owners shared a handle, report `SameOwner` if the
  requesting owner held that handle.
- Implicit application reports `NotRequested` for the Schur block.
  Global elements, empty interiors and caching disabled produce no
  decision entries. Aggregate build counts still cover forced builds.

These classifications use one operator handle per owner per generation.
They add no element history and do not require N1 tracing. The owner
lookup only explains the result of the exact coefficient comparison.
A coordinate edit can preserve an operator, and a rigid placement can
change its last bits. Neither a motion type nor a small relative
difference authorises reuse. Solution seeds have separate eligibility
rules. N2 runs with cold field starts throughout.

### N3 combined linear qualification

Use [the N3 comparisons](benchmarks/linear-motion.md) to distinguish
two questions. Does recovery solve the same constrained equations
on the displaced triangles? Does the resulting field agree with a
separately meshed model of the physical offset? The compact CTest
`eccentric_machine_linear_motion` checks the first across six poses.
The extended `native_machine_linear_motion_panels` and
`native_machine_linear_motion_global` tests check both on the full
ring. They retain the [N2](#n2-motion-reuse) plans, cold field starts
and exact cache rules through a change in offset.

The explicit comparison selects packed PCG or PETSc CG/GAMG for
the trace. The implicit comparison uses the L8 matrix-free action
and its own PCG iteration. Changing the full-system backend does
not replace this iteration. Compare both against the ordinary
compressed field before interpreting iteration counts. The timings
include verification overhead and give no general break-even count.

### N4 combined nonlinear qualification

Use [the N4 sequences](benchmarks/nonlinear-motion.md) for three
separate decisions. An AGE-only turn and a current edit allow a
previous field as an initial guess. A change in nodal geometry clears
it. A rejected movement must leave the original state intact, including
postprocessing and the converged seed.

Exact Newton updates refactor every owner, even when the ordering and
symbolic pattern survive. Hybrid elimination keeps nonlinear nodes
global and reuses local linear factors only inside one solve. Lagged
PCG uses old blocks as a preconditioner for the current full equations.
Check the current step residuals and final equilibrium in each case.

The compact `eccentric_machine_nonlinear_motion` CTest uses both exact
air partitions, hybrid global air and lagged panels. The extended
`native_machine_nonlinear_motion` test compares ordinary and exact
tile solves on a 12-pole ring. PETSc trace solves were more expensive
than ordinary PETSc in that qualification.

### N6 isolated ring comparison

[Measure the N4 oval ring](benchmarks/motion-cost.md) in separate
processes with equal preparation costs. All three sessions use the
same displaced coordinates, template ordering and warm-start rules.
Each change of angle updates the coupling. Only symbolic patterns
survive in exact elimination. Rebuild all 42 numerical factors per
Newton step and recover the field before checking full equilibrium.
The unchanged repeat solves no linear system and contributes nothing
to the crossover count.

## Nonlinear and hybrid paths

At iterate $u$, the current native full-field step solves
$J(u)x=J(u)u-F(u)$. The residual correction path solves
$J(u)\,\delta=-F(u)$ and then sets $x=u+\delta$. Condense the system and
load actually requested. In the second case recover the **correction**,
including consistent constrained increments, before adding it to the
previous field. Apply existing relaxation to the full iterate. Re-evaluate
the original nonlinear residual and stopping tests. A converged reduced
linear solve alone cannot certify nonlinear equilibrium.

### M1 constrained Newton equations

The [M1 diagnostic](benchmarks/native-newton.md) uses
`FSolverAnalysisBackend::setNativeNewtonPartition(plan, verifySteps)`.
Supply a plan over the current native logical view. A null plan returns
to ordinary insertion. The diagnostic requires planar magnetostatics,
checked isotropic B-H curves and both private and retained rows. It rejects
prescribed initial state, linear qualification and linear recovery options.
M1 runs cold. [M5](#m5-checked-warm-starts) adds opt-in checked seeds.
The ordinary path and its stopping rule are unchanged.

1. Map [L2 ownership](#l2-native-classification) into solver order once
   per solve. Assemble the ordinary tangent and load, including sources,
   AGE, prescribed values and signed pairs. Form the residual against
   this complete assembly. Select the full-field RHS or subtract the
   current matrix times the old field **before** splitting the system.
2. [Extract the upper triangle](../cfemm/fsolver/NativeRetainedSystem.cpp)
   on each iteration. Insert the retained block and its load globally
   once. For each domain collect the interior block, private load and
   actual couplings to retained columns. In this diagnostic the block
   node IDs are sorted solver rows within each part. Reject any nonzero between
   private domains. Use the L4 block with zero local retained block and
   load, so its only contributions are $-J_{bi}J_{ii}^{-1}J_{ib}$ and
   $-J_{bi}J_{ii}^{-1}b_i$. Do not reapply constraints.
3. Create a fresh explicit trace solver of the requested backend kind.
   Recover all private rows with that step's factors. Check the original
   equations for this RHS, add any increment exactly once, and pass the
   full candidate through the ordinary update and relaxation code.
   Only a fresh assembly at the accepted field can certify convergence.
   The cold limit is 100 assemblies.
4. With `verifySteps`, also solve each identical full system and compare
   every unknown before and after relaxation. Only the recovered update
   drives the next tangent. The [sector check](benchmarks/native-newton.md)
   separately converges a cold ordinary session at each operating point.

This deliberately retains the full sparse matrix for M1. Splitting after
constraints handles signed-pair fill and nonzero prescribed increments
without a second implementation of nonlinear assembly or boundary
elimination. It costs an extra matrix traversal and full storage. Use
this path as a reference for later local assembly. L7 operator sharing
is disabled. Numerical factors and trace matrices are new even if successive
tangents happen to agree. Existing H1/H2 optimisations remain available.
With H3, ordinary full solves keep the existing attempt lifetime while
the trace hierarchy is rebuilt each step.

### M2 constitutive state and tangent checks

The native planar solver already indexed three permeability arrays by
logical element. M2 groups the same three doubles in one attempt-local
state per logical element. That index identifies both the occurrence
and its local triangle. It survives H2 batch reordering and is distinct
from the solver row permutation. H1 can share geometric stiffness and
H2 can replay linear contributions. Each nonlinear triangle still
evaluates the B-H law at its own field and forms a fresh local tangent.
No state is stored in the mesh template, copied into accepted history
or carried between attempts.

An optional third argument to `setNativeNewtonPartition` observes each
B-H triangle just before scatter. The sample borrows the current field,
permutation and local equations only during the callback. It includes
the final residual assembly. Cold iteration zero initialises linear
permeabilities and has no B-H evaluation. Installing another plan clears
the observer. The [M2 verification](benchmarks/native-tooth.md) checks
the local equations by assembling them again using the prepared
material curve and canonical welded coordinates. The coverage map exists only in the test.

### M3 symbolic factorisation

The fourth argument to `setNativeNewtonPartition` enables
[symbolic reuse](benchmarks/native-symbolic.md) in the checked Newton
path. By default the L4 minimum-degree algorithm still computes a fresh
ordering at every solve. The fully condensed Newton path does not use
the L7 numerical operator cache.

* Keep one immutable pattern per private domain. Match the ordered list
  of private full-system rows and the exact sorted nonzero off-diagonal
  graph of the constrained interior block. Changing a coefficient to or
  from zero can change this graph. Rebuild the affected domain on a
  mismatch. Neither the load nor the coupling to retained rows enters
  this factorisation. Trace-only changes therefore need no new private
  ordering.
* On a miss, record the minimum-degree pivots, column offsets and filled
  lower row indices from the ordinary local LDLᵀ factorisation. On a hit,
  scatter the current coefficients into this structure. Locate each
  update in the earlier pivot's sorted column by binary search. This
  keeps storage proportional to graph plus fill and preserves the fresh
  arithmetic order and pivot checks. Recompute the numerical factors,
  reduced loads, Schur blocks, trace system and recovered field.
* Installing any partition clears all patterns, even for domains that
  stay identical. The global ordering has its own lifetime. Changing
  ordering identity or switching out of native mode clears the cache.
  Attempts stage shared handles and publish replacements only on success.
  No pattern contains a field, permeability, factor value or accepted
  history.

### M4 hybrid Newton condensation

Use `FSolverAnalysisBackend::setNativeHybridPartition(plan, verifySteps)`
to select candidate linear domains by logical element ranges. The same
optional tangent observer as M2 is available. Use `ElementPartition::Global`
for regions to keep in the full assembly. A new ordinary or full Newton
plan ends hybrid mode.

1. Classify the welded rows with L2, including signed, AGE, source and
   prescribed support. Resolve the material of each occurrence before
   the first assembly. Promote **all** corners of any B-H element to
   global rows, even inside a selected domain, and keep them there
   through the initial linearisation, subsequent tangents and corrections.
   A purely linear problem and a selection with no private rows are
   rejected. The number of selected elements can exceed the number
   contributing private rows.
2. Use M1's constrained full tangent. The current global block includes
   all steel and all retained-to-retained entries of selected elements.
   Only blocks involving private rows are extracted. Thus the contribution
   accumulated from each cached local operator is the negative Schur
   update. No retained stiffness is counted twice.
3. Reuse L7's exact sparse coefficient comparisons within this attempt.
   The interior coefficients determine the LDLᵀ factor. The factor and
   private-to-global coefficients determine the update in local trace
   order. Any mismatch rebuilds the affected operator. Loads, row maps,
   trace solve and recovery are fresh for both field and correction
   equations. A cache hit never skips a constitutive evaluation, full
   residual check or relaxation. The cache dies on return or failure.
4. The [sector experiment](benchmarks/native-hybrid.md) keeps air and
   steel global and assigns one domain to each winding side and magnet.
   It measures the cost in retained rows and nonzeros alongside the
   number of factors saved. Keep the full Newton and ordinary solves
   as independent controls for subsequent work.

### M5 checked warm starts

Opt in with `AnalysisSession::setNativeWarmStart(true)` after choosing
full or hybrid condensation. The default remains cold. The
[M5 measurements](benchmarks/native-warm.md) cover both full partitions
and the M4 selection.

* The existing native session cache holds the last converged **full**
  field in solver order and internal units. Recovery, correction and
  relaxation all precede the final constrained residual check. The
  scaled potential in the output RHS has different units. Neither it
  nor a retained vector is a valid substitute for that field.
* Changes of excitation and AGE angle can keep the field. Installing
  a plan or leaving condensed mode discards it. The ordinary session
  invalidations also apply, including changed ordering identity, geometry,
  interface data, material or circuit preparation, backend, initial state
  and warm-start policy. A prescribed initial state remains unsupported.
* Re-evaluate the steel on iteration zero of a seeded attempt. The
  tangent observer sees iteration zero and `seeded=true`. Check all
  constrained rows against the new load, including private rows. An
  exact repeat can finish in one assembly with no local operators or
  trace solve. Otherwise restrict the saved full field to the first
  retained field solve. Later trace solves, especially corrections,
  start from zero. The independent verification solve cannot supply
  the trace guess.
* A non-finite field, unsuccessful linear solve, failed recovered
  residual or exhausted warm budget can trigger one cold retry. Invalid
  configuration and independent verification mismatches propagate.
  Reconfigure labels and circuits, allocate fresh systems, and rebuild
  attempt-local constitutive state, numerical operators and GAMG state.
  Only previously published M3 symbolic patterns can survive a discarded
  attempt. The limits are 25 warm and 100 cold assemblies. The diagnostic
  `setNativeNewtonWarmAssemblyLimit` can reduce the warm limit for a
  controlled rejection. Plan installation restores 25.
* The first and retry reports stay distinct. Only a successful solve
  can replace the saved field and yield a trial. A failed retry publishes
  no new result. Only `acceptSolution` commits a current trial to session
  history. Caching a converged guess does not accept that trial.

### M6 lagged block preconditioning

Use `FSolverAnalysisBackend::setNativeLaggedPartition(plan, verifySteps)`
for the [M6 diagnostic](benchmarks/native-lagged.md). The unknowns are
all field rows in solver order. The partition defines the preconditioner.
The operator in PCG is the full **current** constrained tangent.
This allows steps with no current factorisation while preserving
the exact Newton equation.

Write the tangent at each preconditioner build in private and retained order as

$$
J_0 = \begin{pmatrix}D & B \\ B^T & C\end{pmatrix},
\qquad S_0 = C - B^T D^{-1} B.
$$

Use the same extraction and local elimination as M1. Factor all private
blocks of $D$ and the assembled $S_0$. Discard their loads.
For each PCG residual $r$, apply the frozen inverse by solving

$$
q = D^{-1} r_i, \qquad
z_b = S_0^{-1} (r_b - B^T q), \qquad
z_i = D^{-1}(r_i - B z_b).
$$

The two sweeps use the same frozen coupling and factors. This fixed
symmetric positive definite preconditioner only supplies a search
direction. Every step takes a fresh copy of the assembled upper triangle
of $J_k$ and its current field or correction load. The [L8](#l8-implicit-trace-solve)
PCG recurrence now accepts separate matrix and preconditioner actions.
Reapply $J_k$ at exit and check the original backend rows independently,
including private residuals. M1 still checks raw and relaxed updates
when verification is enabled. The final nonlinear gate is unchanged.

Build at the first solve of an attempt. On subsequent steps allow
128 PCG iterations with the saved factors. If this trial reaches its
limit, discard its iterate, factor the current tangent and restart PCG
from zero on the same equation. Allow only the remaining 3,872 iterations.
Each PCG recurrence has one fixed preconditioner. Only exhaustion of the
trial budget permits this restart. Count both runs in the linear work
and record discarded iterations and factor builds separately.

An exact M5 repeat builds nothing. Otherwise a compatible seed starts
the first full solve. Corrections start from zero. Frozen factors
survive only until the end of this attempt, including on failure.
On retry rebuild from the cold tangent. Invalid partitions, bad pivots,
nonpositive curvature, non-finite results and the 4,000-iteration
limit cannot produce a successful step. M5 permits one reported cold
retry after a numerical failure of a seeded attempt.

The selected linear backend supplies assembly and optional independent
full solves. GAMG applies only to those reference solves. Requesting it
without verification in this diagnostic is an error. Exact M3 symbolic
reuse and M4 hybrid elimination remain separate modes.

### M7 isolated nonlinear qualification

Use the [M7 runner and validator](benchmarks/native-newton-qualification.md)
for cost comparisons. A process owns a single solver. The benchmark
exports the complete field in logical order and compares it with
separate ordinary solves after timing. Use winding Lorentz forces on
the sector. See [N4](#n4-combined-nonlinear-qualification) for full-ring loads.

For the lagged diagnostic only, `setNativeLaggedTrialLimit` accepts
1 through 3,999 iterations after installing the partition. The allowance
for a fresh restart is 4,000 minus the discarded trial. Installing a
partition restores 128. The 32-iteration experiment reduced wasted
iterations at the cost of additional factor builds. Keep the M6 default.

### Subsequent nonlinear work

The current
[GAMG interpolation](native-multigrid.md) lifetime is one attempt.
Any longer reuse requires independent evidence.

Use [L1, L9 and M7 measurements](instanced-mesh-benchmark.md#extension-benchmarks)
to decide which variants justify further work. Verify combined
[force and circuit outputs](circuit-verification.md#eccentric-machine-checks)
even if only the linear solver changed.
