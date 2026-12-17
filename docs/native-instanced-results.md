# Results from a native instanced magnetic analysis

The C++ `AnalysisSession` can solve native compressed instanced meshes for
planar magnetostatics, including supported isotropic linear and nonlinear
materials, [linear anisotropic tensors](instanced-material-frames.md),
per-instance circuit and magnetisation overrides, functional
magnetisation, and sliding air-gap elements. Harmonic, axisymmetric,
incremental and frozen-permeability analysis remain outside native scope.
This does not change the scope of the conventional/materialized solvers.

`AnalysisSession::solve()` returns solver-ordered nodal coordinates and A
and the prescribed circuit currents. The `TrialSolution` circuit linkage
fields returned by `FSolverAnalysisBackend` remain placeholders, not
measured zero linkage. For physical output after a successful native
solve, use the C++ compatibility adapter:

```cpp
auto trial = session.solve();
FPProc post;
if (!post.OpenNativeDocument(session.model().problem(), *backend))
    throw std::runtime_error("could not open the native solution");
const CComplex linkage = post.GetFluxLinkage(0);
```

The caller must supply the problem corresponding to the backend's latest
completed native session solve. `FPProc` then provides the established
point B/H and A queries, circuit linkage, block energy/coenergy, weighted
stress and AGE force/torque integrals where applicable. Circuit properties
are restored to their original user-visible IDs, while the postprocessor
retains the current density and voltage-gradient metadata of each solver
label. The adapter uses the native fields and applied AGE positions. It
does not run a second solve or require a materialized reference solution.

## Memory and export

The solve remains compressed. Opening the result **explicitly expands
post-processing geometry** in solver DOF order. The adapter uses
transient expanded geometry while opening FPProc. The final FPProc object
retains expanded nodes, elements and its caches. This memory is in addition
to the native solver's existing matrix, preconditioner and working state.
None of these expanded objects enter the session's topology cache. Do not
use process RSS measured after opening FPProc as a native-solve-only peak.

Native `.ans` export is rejected explicitly. The
[MATLAB and Octave session](../mfemm/+xfemm/femmsession.m) and
[Python session](../python/README.md) expose native solving and warm
starts. A post-processing request or a result query that computes physical
circuit linkage can open the expanded view. Account for this when comparing
memory across interfaces.

The proposed [subdomain solver](instanced-mesh-condensation.md) must
recover the full field before using this adapter. The proposed
[geometry updates](instanced-mesh-distortion.md) must supply the matching
coordinates, frames and AGE positions for that same solve.
