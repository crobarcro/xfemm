# Native motion and solver options (N5)

For meshed air without an AGE see [full-ring force sweeps](annular-motion.md).

Start with the ordinary solver. The additional methods below are
**opt-in per session** for planar magnetostatics. They share one C++
implementation across C++, Python, MATLAB and GNU Octave. Selecting
a method never changes the mesher or the selected linear backend.

Existing `.fem` and tiled JSON solver defaults still apply. In particular,
native instancing and warm starts are off when omitted. Tiled files
use Tangle. N5 adds no file keys and writes no solver options to the
input or [meshed-template cache](meshed-template-cache.md). Keep the
same file to compare methods. The public C++ headers have changed,
so rebuild bindings and any external C++ clients.

## Block mesh size

In tiled-magnetic JSON version 2, use `tiles[].geometry.labels[].meshDiameter`
in the model's length units. This matches the fourth block-label column
in a magnetic `.fem` file. For example, a 0.5 mm mesh size in a model
drawn in metres is `"meshDiameter": 0.0005`. The corresponding area limit
is πd²/4, about 1.9635 × 10⁻⁷ m². Omit the field or supply a nonpositive
number for automatic sizing. This limit applies to a region. Arc step,
segment length and air-gap interface resolution are separate controls.

MATLAB and Octave callers pass the diameter to the historically named
`BlockLabels.MaxArea` field for both paths. `tiledmodel_mfemm` writes v2.
Rebuild the session MEX or Python extension before loading v2 files with
an older installation. C++ callers working directly with `TileLabel::maxArea`
or `CBlockLabel::MaxArea` still supply an **area** in squared model units.
The JSON and FEMM readers perform the conversion on input.

### Migrating existing models

- Reading a v1 file keeps its `maxArea` values in squared model units.
  To preserve that mesh limit, load it and use `saveTiledModelJson` to
  write v2, or convert positive areas with `meshDiameter = 2 * sqrt(maxArea / pi)`.
  Use a nonpositive diameter for automatic sizing.
- Earlier `tiledmodel_mfemm` versions copied the MFEMM diameter directly
  into v1 `maxArea`. To recover the **intended** size, regenerate from
  the original MFEMM problem. Remove any manual diameter-to-area workaround.
  Use a fresh template cache path when the mesh settings change. This
  correction can change element counts and computed torques.
- Set `xfemm.version` to 2 when authoring a new diameter-based file.
  A v1 file with `meshDiameter` or a v2 file with `maxArea` is rejected,
  including labels with both keys.

## Choose a method

Install an instanced mesh and enable `setNativeInstanced(true)` before
calling `setNativeSolver(method, partition, rotorAirMaterial)`. The
last two arguments default to `tiles` and the empty string. Select
template ordering before the first native synchronization if needed.
Default ordering is unchanged. For a materialised control leave native
mode off and omit the solver selector.

| Method | Materials | Allowed partition | Equations and reuse |
|---|---|---|---|
| `ordinary` | Existing native support | `tiles` | Full system, existing stopping rule and warm-start behaviour |
| `linear` | Linear | `tiles` | Full linear system with residual checking and optional seed |
| `explicit` | Linear | `tiles`, `panels`, `global` | Explicit Schur system, exact local operator reuse and recovery |
| `implicit` | Linear | `tiles`, `panels`, `global` | Matrix-free Schur action with native PCG and recovery |
| `newton` | Isotropic B-H | `tiles`, `panels`, `global` | Exact Newton elimination, reusable symbolic patterns, numerical refactorisation at each update |
| `newton-amd` | Isotropic B-H | `tiles` | Exact Newton, panel elimination and AMD-ordered sparse Cholesky on the interface |
| `newton-gram` | Isotropic B-H | `tiles` | Same interface solve, METIS-ordered local LDL and sparse forward Gram updates |
| `hybrid` | Isotropic B-H plus eliminable linear interiors | `tiles`, `global` | Retain nodes touching nonlinear elements, reuse linear blocks within a solve |
| `lagged` | Isotropic B-H | `tiles`, `panels` | Full current Newton equations with native PCG and lagged block preconditioning |

The checked methods require zero frequency and no previous solution
file. Newton variants require a B-H material, unlaminated isotropic
nonlinear regions with unit fill and no imported or accepted state.
Use native warm starts without calling `accept()` on these variants.
The solver also validates the actual active elements, constraints,
available interior and trace DOFs and final equations at solve time.
Unsupported setups raise errors. There is no automatic method change.

- `tiles` gives each instance its own domain on partitioned paths.
  The two full methods have no partition.
- `panels` separates the named rotor air from each rotor tile into
  one extra owner per occurrence. `global` keeps those air elements
  in the global equations. Both require a single circular coupling
  and the exact name of an unwound, linear, unit-permeability air
  material on the inner template. Give collar air a distinct material
  name if other rotor cavities should stay with their tiles. Stator
  air stays with its tile. This API covers the sliding collar. The
  separate conforming air bridge in the N3 independent redraw remains
  a C++ benchmark construction.
- Use the existing `XFEMM_SOLVER_BACKEND` selection for legacy or
  PETSc in a PETSc-enabled build. For `implicit` and `lagged` the
  selected library supplies assembly. The iteration is always native
  PCG. To reproduce the qualification use
  `XFEMM_LEGACY_PCG_STORAGE=packed` or
  `PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000"`.
- Select once per sequence. Installing a method clears any seed and
  previous partition caches. Return to `ordinary` before replacing
  the mesh or leaving native mode. A rejected selection preserves
  the current method and trial.

[N3](benchmarks/linear-motion.md) and [N4](benchmarks/nonlinear-motion.md)
give the measured coverage. N4's compact comparison includes both air
choices for exact Newton, global air for hybrid and panels for lagged.
The nonlinear 12-pole stress test covers ordinary and exact tile solves.
Its peak field exceeds the steel table. The compact nonlinear annulus
has an independent redraw. Timing depends on backend and partition.
Keep ordinary warm controls for comparisons. See the
[N6 cost and qualification matrix](benchmarks/motion-cost.md) for
the measured scope and separate controls for unchanged inputs.

## Optional direct solves and scalar outputs

To reproduce the assembly settings, enable `setNativeStiffnessCache`
(H1) and `setNativeVolumeBatching` (H2) separately. Both default to
false. The solve status reports `stiffnessReuses` and `volumeBatches`.
For the ordinary GAMG control, use a PETSc build, set
`XFEMM_SOLVER_BACKEND=petsc` and
`PETSC_OPTIONS="-pc_type gamg -ksp_rtol 1e-12 -ksp_max_it 4000"`,
select `ordinary` and enable `setNativeMultigrid` before solving.
[Reusable GAMG](native-multigrid.md) is off by default. Disable it
before switching to implicit, lagged or either direct method.
The solver rejects incompatible requests at solve time.

The [AMD interface](benchmarks/newton-amd.md) and sparse Gram options
are explicit, serial selections. They use CHOLMOD for the retained
system even when PETSc supplies assembly. Existing methods, including
`newton`, keep their defaults. Installing a new method clears previous
factors and warm seeds. Requesting a direct method without the build
feature raises an error and preserves the active method and trial.
Use a shared SuiteSparse installation with Supernodal support and
METIS for the Gram path. Review the licenses before distributing
binaries. Set BLAS and OpenMP thread counts to one when comparing
with the [performance guide](benchmarks/performance-guide.md).

For Python, build from source at the repository root. For CMake
clients pass the same option during configuration.

```sh
CMAKE_ARGS="-DXFEMM_ENABLE_NEWTON_CHOLMOD=ON" python -m pip install ./python
```

```python
from xfemm import FemmSession

with FemmSession("mfemm/testing/tiled_motion.json") as s:
    s.setNativeInstanced(True)
    s.setTemplateOrdering(True)
    s.setNativeWarmStart(True)
    s.setCircuit("field", "current", 60)
    s.setNativeStiffnessCache(True)
    s.setNativeVolumeBatching(True)
    assert s.instancedInfo()["newtonCholmod"]
    s.setNativeSolver("newton-gram")  # or "newton-amd"
    status = s.solve()
    out = s.machineOutputs("band", peak=True, windingForce=True)
    print(status["interfaceFactors"], out["torque"], out["circuits"])
```

For MATLAB and Octave on glibc Linux, select the CHOLMOD build on every
`mfemm_setup` call. It has a separate MEX directory and can also be
combined with `'UsePETSc', true`. Set `CHOLMOD_INCLUDE_DIR` (default
`/usr/include/suitesparse`) and `CHOLMOD_LIBRARY_DIR` for custom
installations. Keep the library setting in the runtime environment.
The MEX gateway loads `libcholmod.so` in a separate linker namespace on
first selection. This keeps the system library's 32-bit BLAS integer
arguments separate from MATLAB's 64-bit BLAS interface. A missing
library, symbol or mismatched major version fails before the method
changes. The `newtonCholmod` flag indicates build support. Start a fresh
process and force recompilation after changing libraries.

```matlab
addpath(fullfile(pwd, 'mfemm'))
mfemm_setup('SessionOnly', true, 'UseNewtonCholmod', true)
s = xfemm.femmsession('mfemm/testing/tiled_motion.json');
s.setNativeInstanced(true);
s.setTemplateOrdering(true);
s.setNativeWarmStart(true);
s.setCircuit('field', 'current', 60);
s.setNativeStiffnessCache(true);
s.setNativeVolumeBatching(true);
info = s.instancedInfo();
assert(info.newtonCholmod);
s.setNativeSolver('newton-gram');
status = s.solve();
out = s.machineOutputs('band', true, true);
disp([status.interfaceFactors, out.torque])
delete(s)
```

`solve()` reports `interfaceFactors` (numerical Cholesky factors in the
successful attempt) and `gramPatterns` (cached local patterns). An
unchanged warm repeat may need no correction. The new
`machineOutputs(gap, peak, windingForce)` query also works **without
CHOLMOD** on a current native planar DC trial. It leaves the cumulative
`instancedInfo().nativeOutputExpansions` count unchanged. Calling
`result()` or FPProc separately can still expand the mesh.

* With no arguments, read `circuits`, a list or struct array with
  `name`, `current` (A), `voltage` (V) and `linkage` (Wb turns).
  These are real series windings over modelled labels only.
* Pass a circular AGE name for `gapCopies`, `antiperiodic`, full-machine
  `torque` (N m), `fx` and `fy` (N). For a repeated sector the net
  full-ring force is zero by symmetry. It cannot predict unbalanced
  pull from eccentricity.
* The two flags default to false. They request `peakSteel` (maximum
  element B magnitude in B-H regions in T) and `windingFx`, `windingFy`
  (integrated Lorentz force on modelled winding labels in N).
  Unrequested scalars are zero. Use FPProc for spatial queries.
  Re-solve after edits. Rejected motion leaves the last valid trial intact.

## Apply an absolute pose

Use one periodic 360° circular air-gap element (AGE), a stationary
stator and current-free air throughout the deforming collar. The
caller supplies physically valid radii and enough mesh resolution for
the shape. Call `setEccentricPosition` at **every** position. It replaces
the displacement map and both band angles. A separate AGE angle edit
alone will not recompute the stator-fixed contribution.

| Motion field | Meaning |
|---|---|
| `rotorRadius`, `fixedRadius` | Required positive radii in metres. Translation is uniform through the first radius and tapers to zero at the second, at or inside the inner AGE trace. |
| `staticX`, `staticY` | Centre offset in stator axes, metres |
| `dynamicX`, `dynamicY` | Centre offset in rotor axes, metres |
| `radialAmplitude` | Signed radial shift amplitude at the rotor surface, metres |
| `phaseDegrees`, `order` | Rotor-fixed axis in degrees and integer harmonic order ≥ 2. Default 2 gives ovality. |

Optional fields default to zero except order. All angles are mechanical
degrees, positive counterclockwise. The physical centre offset is static
plus the rotated dynamic vector. The surface shift is amplitude times
the cosine of order times the angle from the rotor-fixed axis. See
[K2–K4](instanced-mesh-distortion.md#k2-stationary-sliding-band) for
trace, clearance and shape checks. This keeps a circular sliding band.
Sector cuts and an eccentric AGE itself are unsupported.

For rotor functions such as `theta` about a displaced shaft, opt in at
tiled model load. Use `fromTiledModelFile(file, backend, cache, true)`,
`FemmSession(file, rotor_frame=True)` or
`xfemm.femmsession(file, '', true)`. Pass the cache path in place of
the empty string if wanted. This moves the reference origin of **all**
inner-template magnetisation expressions with the shaft after cache
loading. Axes stay world-parallel. The default keeps the existing
expression frame. Shape changes never infer a material rotation.

## Same example in each interface

The checked-in [motion model](../mfemm/testing/tiled_motion.json)
has four rotor and four stator quadrants, three independent current
drives and a fixed circular band. Run from the repository root.
Expect approximately (+0.92310, +2.74257) N and −7.17401 N m.

### Python

```python
from xfemm import FemmSession

with FemmSession("mfemm/testing/tiled_motion.json") as s:
    s.setNativeInstanced(True)
    s.setTemplateOrdering(True)
    s.setNativeWarmStart(True)
    s.setNativeSolver("newton", "panels", "air")
    for name, amps in [("field", 60), ("armature", 36), ("slot", 31)]:
        s.setCircuit(name, "current", amps)
    motion = dict(rotorRadius=.04001, fixedRadius=.04299, dynamicX=.0003,
                  staticY=-.0002, radialAmplitude=.00012, phaseDegrees=17)
    s.setEccentricPosition("band", 13.125, motion)
    status = s.solve()
    fx, fy = s.gapintegral("band", 1)
    torque = s.gapintegral("band", 0)
    linkage = s.result()["fluxLinkage"]
    print(fx, fy, torque, linkage, status["symbolicHits"])
```

### MATLAB and Octave

The [runnable example](../mfemm/examples/native_motion_example.m)
uses `s.setNativeSolver('newton', 'panels', 'air')`, a scalar struct
for motion and `[fx, fy] = s.gapintegral('band', 1)`. In a fresh
process rebuild once after updating native code.

```matlab
addpath(fullfile(pwd, 'mfemm'))
mfemm_setup('SessionOnly', true, 'ForceMexRecompile', true, 'Clean', true)
addpath(fullfile(pwd, 'mfemm', 'examples'))
[status, force, torque, linkage] = native_motion_example()
```

### C++

C++ accepts the same `s->setNativeSolver("newton-amd")` and
`s->setNativeSolver("newton-gram")` options. The lower-level
[AMD Cholesky interface](benchmarks/newton-amd.md#opt-in-from-c)
also lets callers enable just the interface solve. Build with
`-DXFEMM_ENABLE_NEWTON_CHOLMOD=ON` and call `backend->setNativeNewtonCholesky(true)` after selecting
`s->setNativeSolver("newton")`. Installing a plan resets the option.
The measured configuration uses tiles, one worker and one BLAS thread.
Review the Supernodal and fsolver licenses before redistributing an
enabled build. All existing solver selections keep their defaults.

Use `AnalysisSession.h`, `FSolverAnalysisBackend.h` and `fpproc.h`.
C++ takes a typed motion before the angle and a resolved gap identifier.

```cpp
auto backend = std::make_shared<femm::FSolverAnalysisBackend>();
auto s = femm::AnalysisSession::fromTiledModelFile("mfemm/testing/tiled_motion.json", backend);
s->setNativeInstanced(true);
backend->setTemplateOrdering(true);
s->setNativeWarmStart(true);
s->setNativeSolver("newton", "panels", "air");
s->setCircuitCurrent(s->model().circuit("field"), 60.);
s->setCircuitCurrent(s->model().circuit("armature"), 36.);
s->setCircuitCurrent(s->model().circuit("slot"), 31.);
femm::AnalysisSession::RotorMotion pose{.04001, .04299};
pose.dynamicX = .0003;
pose.staticY = -.0002;
pose.radialAmplitude = .00012;
pose.phaseDegrees = 17.;
s->setEccentricPosition(s->model().airGap("band"), pose, 13.125);
auto trial = s->solve();
auto work = backend->nativeStatistics();
FPProc post;
if (!post.OpenNativeDocument(s->model().problem(), *backend))
    throw std::runtime_error("cannot open the native solution");
CComplex fx, fy;
double torque;
if (post.gapDCForceIntegral("band", fx, fy) != FPProcError::NoError ||
    post.gapDCTorqueIntegral("band", torque) != FPProcError::NoError)
    throw std::runtime_error("missing AGE force or torque");
auto linkage = post.GetFluxLinkage(0);
```

## Interpreting results and failed edits

- `solve()` reports `nativeInstanced`, `nativeSolver`, `nativePartition`,
  `warmStartUsed`, `coldRetry`, `assemblies`, `iterations`, `retainedDofs`,
  `factorBuilds`, `factorHits`, `symbolicHits`, `laggedBuilds`,
  `interfaceFactors`, `gramPatterns`, `stiffnessReuses`, `volumeBatches`
  and `residual`. Read `nativeInstanced` first. When false, the method
  label is inactive and native work counters are zero.
- Counters describe the successful attempt. A failed seeded attempt
  can retry cold once using the same method. The retry flag makes
  this visible. The residual is the checked relative linear residual
  or final nonlinear equilibrium, negative when unmeasured. A
  symbolic hit still requires a numerical Newton factorisation.
  Lagged builds include the trace block. Lagged PCG iterates on
  the full system even though the partition has a trace.
- `instancedInfo()` includes `minimumClearanceMetres` (NaN if absent),
  `minimumAreaRatio`, `minimumAngleDegrees` and `movementRejected`.
  Clearance measures the conservative margin **within the collar**.
  Inspect these together with `nativeOrderingBuildCount`,
  `viewGenerationCount` and `materializationCount`. In C++ use
  `AnalysisSession::diagnostics()`, `nativeSolver()`, `nativePartition()`,
  `FSolverAnalysisBackend::nativeStatistics()` and `nativeSolveReport()`.
- An eligible current change or AGE-only turn may reuse the field.
  A change of nodal coordinates discards the seed while preserving
  a compatible ordering. On successful pose submission the wrappers
  discard their old trial and postprocessor. Call `solve()` again.
  An invalid movement raises an exception and leaves the old trial
  readable. The last placement diagnostic records geometry validation,
  while input conversion errors can precede that check.
- Use `gapintegral(name, 1)` for signed (Fx, Fy) in N and type 0
  for torque in N m about the declared circular gap centre. MATLAB
  and Octave require two outputs for both components. Read circuit
  linkage in Wb-turn from `result()` or the postprocessor.
  The C++ trial's linkage field is a placeholder.

## Regression and generator checks

The compact tests use checked-in files without an RNFoundry dependency.
The C++ test round-trips the v1 ring, motion and 12-pole machine through
the v2 JSON writer. The scripting tests also check that file
contents are unchanged after analysis. The physical accuracy controls
remain in [N4](benchmarks/nonlinear-motion.md).

```bash
cmake -S cfemm -B build -DCMAKE_BUILD_TYPE=Release -DXFEMM_MESHER_BACKEND=Tangle
cmake --build build -j2 --target analysis_session_options_test
ctest --test-dir build --no-tests=error -R '^analysis_session_options$' -V
python -m pip install -e 'python[test]'
python -m pytest python/tests -q
```

To exercise PETSc, configure a separate build with
`-DXFEMM_USE_PETSc=ON` and run with `XFEMM_SOLVER_BACKEND=petsc`.
For a Python build pass this CMake flag in `CMAKE_ARGS`. In MATLAB
or Octave run the following from the repository root in a fresh
process. Set `'UsePETSc', true` for a supported Linux PETSc MEX build
and select the runtime backend before starting the tests.

```matlab
addpath(fullfile(pwd, 'mfemm'))
mfemm_setup('SessionOnly', true, 'ForceMexRecompile', true, 'Clean', true)
Test_femmsession_motion
Test_femmsession_tiled
Test_tiledmodel_mfemm
```

A clean rebuild includes the nested mesh and linear solver objects.
Reusing an old `backend_factory` object after a C++ virtual interface
change caused a crash during initial Octave testing. The updated clean
build recompiles it.

### Optional generated ring

Use the [fixture generator](../mfemm/testing/radial_machine/generate_tiled_machine_fixture.m)
in an initialized RNFoundry environment. Write to a new path. For
the N5 check use RNFoundry `f4d428055cc1b9f4e121a0c2761c819c8dd5fe7f`
and the historical Tangle pin `b5d51ad8639526a83576b42aee5ce1ef82d96e9b`.

```matlab
addpath(fullfile(pwd, 'mfemm', 'testing', 'radial_machine'))
generate_tiled_machine_fixture(getenv('RNROOT'), fullfile(pwd, 'generated.json'))
```

```python
from xfemm import FemmSession

with FemmSession("generated.json", rotor_frame=True, template_cache="generated.mesh") as s:
    s.setNativeInstanced(True)
    s.setTemplateOrdering(True)
    s.setNativeSolver("newton")
    s.setNativeWarmStart(True)
    for i, amps in enumerate([5, -2.5, -2.5], 1):
        s.setCircuit(str(i), "current", amps)
    gap = "ID: 2 - gap"
    s.setEccentricPosition(gap, 5.25, dict(rotorRadius=.056501,
        fixedRadius=.05716666666666667 - 1e-6, dynamicX=.00005,
        radialAmplitude=.00005, phaseDegrees=22.5))
    for warm in (False, True):
        status = s.solve()
        assert status["warmStartUsed"] == warm and not status["coldRetry"]
        print(status, s.gapintegral(gap, 1), s.gapintegral(gap, 0), s.result()["fluxLinkage"])
```

The current generator writes v2 with corrected diameters. Keep its output
separate from the pinned v1 benchmarks. In the historical N5 check,
the Octave 9.4 generator produced the same v1 model as the checked-in
fixture except for four y coordinates differing by less than 1e−18 m.
The generated file's SHA-256 was
`70e1ea92a67d4959942bf7f901af43bf30eca52a6def8158bf45768a0e65b165`.
With packed PCG and the generated precision of 1e−8, the 240,906-node
solve used 6,120 retained rows, 11 assemblies and 2,055 linear
iterations. Python reported 420 numerical factorisations and 378
symbolic hits. Forces were
(+46.39524813, +4.55694378) N and torque was +0.0905027534 N m.
The repeat took one assembly, zero iterations and no new factors.
This reproduces the N4 oval observables at the file precision.
The steel extrapolation caveat still applies.

### Runtime coverage

Release builds used GCC 14.2 and, where enabled, complex PETSc 3.22.5.
The targeted Tangle CTests passed with legacy and PETSc (28 each,
including a separate run of `analysis_session_options` for legacy).
All 27 targeted Triangle tests passed with legacy. All 22 Python
tests passed on each backend. The Octave 9.4 motion test passed
with both MEX builds.

The compact C++, Python and Octave examples agreed on both force
components, signed torque and field linkage. Octave also opened the
regenerated machine with the Python-written cache using
`xfemm.femmsession('generated.json', 'generated.mesh', true)`.
Using the same settings as the Python example, Octave reproduced
the full-ring force, torque, three flux linkages and cold and warm
iteration counts.

The [MATLAB R2024b motion test](https://github.com/crobarcro/xfemm/actions/runs/50677870312/job/156376526496)
passed in N6. The Ubuntu 26.04 Python job generated 17,188 compact
nodes compared with 17,216 on the original N5 build. The
[N6 checks](benchmarks/motion-cost.md#ci-and-reproduction) compare
ordinary and recovered fields on the same mesh and report the
discretisation alongside the signed loads.
