# Reusing multigrid interpolation for native planar solves

In a PETSc-enabled Tangle build, select `XFEMM_SOLVER_BACKEND=petsc` and
call `FSolverAnalysisBackend::setNativeMultigrid(true)` before solving.
The benchmark and the loaded machine test accept `--multigrid`. This
works with either the global or [template ordering](template-ordering.md).
Requesting it with the legacy solver raises an error.

The template ordering repeats the same interior traversal for each
occurrence. PETSc GAMG aggregates the **assembled** sparse graph, so
welds, periodic constraints and air-gap couplings participate in coarsening.
Repeated slots can have different material states and winding overrides.
No equality between the numeric blocks is assumed.

The sparsity graph is fixed during a Newton attempt. Reuse interpolation
across those linear solves, updating Galerkin operators with the current
coefficients. A new attempt builds its own hierarchy, including a cold
retry or a new rotor position. No factors or interpolators are persisted.

## Accuracy and controls

CG normally stops on a preconditioned residual. Changing the preconditioner
changes the meaning of the same relative tolerance. At 1e-8 the machine
converged but failed the per-entry nonlinear RHS comparison. The native
GAMG path caps the default linear tolerance at 1e-11. The nonlinear
stopping rule and all matrix, field and torque checks are unchanged.
Explicit PETSc options including `-pc_type` and `-ksp_rtol` take precedence.
Use `-pc_gamg_reuse_interpolation false` to rebuild interpolation every step.

## Reproduction

Follow the [loaded machine instructions](template-ordering.md) to prepare
the input and environment. Run each configuration in its own process.

```sh
for flags in '' '--template-ordering' '--multigrid' '--template-ordering --multigrid'
do
    cfemm/bin/instanced_solver_benchmark --method native --tiled loaded-machine.json \
        --position 5 0 --repeats 1 $flags
done
cfemm/bin/native_machine_g5_5_test "$machine" --excited --full --single --multigrid
cfemm/bin/native_machine_g5_5_test "$machine" --excited --full --single --multigrid --template-ordering
```

The PETSc-only CTest `native_machine_template_multigrid` checks the loaded
60° sector against the materialised CG/ILU solver.

## Full-ring results

One loaded run per configuration in the timing tool, PETSc 3.22 complex,
Tangle Release, one thread per process. The processes were pinned to
individual CPUs on a shared worker. One pair ran global ILU and template
GAMG, then the second pair swapped the preconditioners.
The mesh had 240,906 nodes, 478,500 triangles and 42 placements. All
cases finished nine Newton assemblies and reported 6.782 for sumA2.

| Ordering | Preconditioner | Total CG iterations | Setup (s) | Solve (s) | Peak RSS (MiB) |
|---|---|---:|---:|---:|---:|
| Global | ILU(3) | 3349 | 0.11 | 127.44 | 362.9 |
| Template | ILU(3) | 2305 | 0.05 | 89.55 | 301.3 |
| Global | GAMG | 702 | 0.18 | 62.85 | 320.4 |
| Template | GAMG | 602 | 0.03 | 73.04 | 320.5 |

The iteration counts describe different preconditioners with different
costs per application and stopping norms. The timings exclude meshing,
setup and postprocessing. They vary with worker load.

Separate full-ring runs at 5° and 1.25 A peak compared against the
materialised solution with its original CG/ILU settings. All three
optimised variants passed the existing matrix, RHS, residual, field,
circuit, force and torque tests. Across them, maximum differences were
below 9.67e-7 T in B, 3.98e-10 Wb in flux linkage and 7.20e-8 N·m
in torque. These tests cover one operating point on the same mesh.

Two additional paired checks used the same tighter linear setting.

- Comparing the orderings side by side with GAMG gave 62.52 s globally
  and 56.91 s with template ordering. The ranking reversed from the
  timing table. Template ordering consistently needed fewer iterations.
- With template ordering, rebuilding interpolation at each step took
  61.01 s and 632 iterations. Reuse took 55.23 s and 602 iterations.
  This isolates interpolation reuse from the larger effect of replacing ILU.

These are individual measurements from concurrent processes. Recheck
on the target machine before selecting defaults.
