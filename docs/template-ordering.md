# Ordering a repeated mesh for native planar solves

Call `FSolverAnalysisBackend::setTemplateOrdering(true)` before the first
native session synchronization. The default is global Cuthill–McKee.
The separate low-level `solveNative` entry point still honours the supplied
permutation. To obtain one directly, call `view.templateOrdering(band)`.

Each distinct template supplies one triangle adjacency and one reverse
Cuthill–McKee traversal. Replay the traversal for every instance, assigning
each welded global node on its first visit. A scan of the remapped corners
gives the element bandwidth. The session caches both permutations and the
bandwidth across current and air-gap position changes as usual. The local
traversal uses no material or winding assumptions.

A closed ring can have a very wide band between the first and last blocks.
Use this option with sparse storage and measure on your own mesh. On the
full machine below, the element bandwidth rose from 1,580 to 212,476.
It excludes extra coupling entries just as the default bandwidth does.

## Loaded full-ring check

Use a Tangle Release build with PETSc. From the repository root run

```sh
export XFEMM_SOLVER_BACKEND=petsc
export PETSC_OPTIONS=-ksp_converged_reason
machine=mfemm/testing/radial_machine/data/radial_machine_tiled.json
cfemm/bin/native_machine_g5_5_test "$machine" --excited --full --single --template-ordering
python3 - "$machine" <<'PY'
import json, sys
with open(sys.argv[1]) as f:
    model = json.load(f)
for circuit, amps in zip(model["circuits"], [1.25, -0.625, -0.625]):
    circuit["amps"] = [amps, 0]
with open("loaded-machine.json", "x") as f:
    json.dump(model, f)
PY
cfemm/bin/instanced_solver_benchmark --method native --tiled loaded-machine.json --position 5 0
cfemm/bin/instanced_solver_benchmark --method native --tiled loaded-machine.json --position 5 0 --template-ordering
```

The equivalence harness applies its own phase currents. The timing tool
reads the currents from JSON. Use a fresh process for each measurement.
For the measurements here the input was regenerated with the H6 helper
and RNFoundry c3ed9261. Four stator y coordinates differed by less than
1e-18 m from the checked-in recipe.

At 5° mechanical angle, 42 instances gave 240,906 nodes and 478,500
triangles. PETSc 3.22 complex CG with ILU(3) took 3,349 iterations with
global ordering and 2,305 with template ordering over nine assemblies.
One paired run measured 0.17 versus 0.04 s for setup and 91.80 versus
68.63 s for the solve. Timings vary on a shared worker. Against the
materialised solver, the maximum B difference was 1.01e-7 T or less and
the maximum torque difference was below 3.90e-8 N·m. This checks the
same discretisation in two representations.
