# Material axes in instanced planar magnetostatics

Use an AnalysisSession with the InstancedMesh, including the placement
transforms. Passing only a flat SolverMesh discards material orientation.
Both native and materialized session solvers use the same prepared tensor.

In a linear tile the principal relative permeabilities follow the template
axes. The ordinary lamination fill rules apply in that frame. For placement
rotation R, the label stores R diag(μx, μy) Rᵀ and its inverse, computed
directly from reciprocal principal values. The 2D curl of A is (∂y A, −∂x A).
Consequently the mixed gradient coefficient is the negative of the xy
entry of the inverse. A magnetisation override changes the source direction
and leaves these material axes alone.

Use the in-memory postprocessor for H, magnetisation, energy and coenergy.
Point values expose the diagonal permeability and the off-diagonal μ12.
The legacy answer writer rejects tensor labels because the format has no
per-instance tensor. Harmonic, incremental and nonlinear anisotropic
rotations are unsupported. Existing nonlinear laminations with unchanged
axes retain their original path.

## H4 check

Run `ctest -V -R '^native_static2d$'` for the eight-instance benchmark.
It times an ordinary native solve and a batched solve after backend startup.
The test rotates the whole anisotropic ring through 0°, 37° and 90°,
compares nodal potentials with the materialized solver and unrotated ring,
checks the principal-axis H response, μ12 and energy, and verifies that
anisotropic stiffness is excluded from H1. Legacy and PETSc relative
rotation errors were below 3e-15 on the Release test worker. This small
fixture measures correctness and overhead, with no speed threshold.

## H5 planar reflections

Set `MeshInstance::transform.reflectY = true` in the C++ API to negate
the template y coordinate before rotation and translation. For a mirror
line through the origin at angle α, set the rotation to 2α. To move that
line through a point p, set the translation to p − Qp, where Q is the
orthogonal part returned by `applyDirection`.

* Positions and polar vectors use Q. Constant magnetisation is axial and
  uses det(Q) Q. Its direction becomes rotation + 180° − local angle
  before any instance offset. Position-dependent Lua expressions retain
  their world-coordinate meaning. Signed turns and out-of-plane current
  are unchanged. Reflection in a principal axis leaves the diagonal local
  permeability unchanged before rotation.
* Local node IDs, seam chain order and explicit periodicity are preserved.
  Both representations exchange triangle corners 1 and 2 and therefore
  exchange edge markers 0 and 2. Reflected instances have distinct layout
  identities and H1 cache entries.
* Template-local air-gap quadrature cannot be reflected. Define couplings
  between ring seams instead. The tiled JSON v1 repeat rule remains rotation
  only.

The H5 case in `native_static2d` times plain and optimized native assembly
and solves on a mirrored eight-tile magnet and circuit ring. It also checks
the materialized solution and mirror symmetry of the original potentials.
Relative mirror errors were below 4e-15 with legacy and PETSc. The
`logical_mesh_view` test covers side markers and rejects reflected local AGE.

## J6 displaced frames and winding area

The default frame still follows the instance's rigid placement. For a
uniform Cartesian affine map set `Displacement2D::followAffineRotation`
to rotate material axes and constant magnetisation by the proper polar
factor of $F=I+\nabla u$. Its angle is
$\operatorname{atan2}(F_{21}-F_{12},F_{11}+F_{22})$. A template-frame
rotation changes sign across a reflection. The opt-in rejects folded or
spatially varying functions. A single label cannot carry several different
local rotations. A stretch changes geometry while retaining the specified
principal material properties.

A Lua magnet direction normally uses the actual world centroid. For a
radial magnet following a displaced centre set `magnetisationOriginMetres`
on its `CMBlockLabel` prototype to the centre in template metres and
use `MagDirFctn = "theta"`. Preparation maps the centre into world
metres. Both planar static solvers and in-memory FPProc subtract it
from the centroid before computing the expression variables. The
coordinate axes remain parallel to world axes and the expression still
returns world degrees. The local centre is an in-memory option. The
session rejects legacy answer export when it would lose this information.

The [distortion regression](../cfemm/fsolver/test/analysis_session_distortion_test.cpp)
checks millimetre drawing coordinates, translated magnet angles against
constant per-triangle directions, and an affine anisotropic tile against
a stretched and rigidly rotated control. It checks the existing area
normalisation with two opposite 10-turn coils carrying 2 A. One area
changes from 1 to 1.5 to 0.75 square metres. The integral of current
density remains +20 and −20 A-turns. Independent explicit templates
and the H1/H2 native path agree on fields, linkage and energy.
