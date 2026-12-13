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
