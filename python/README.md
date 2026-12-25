# xfemm Python interface

The Python package provides one stateful class, `xfemm.FemmSession`. It loads
a magnetic `.fem` problem or a tiled-magnetic `.json` model, meshes and solves
it through xfemm's C++ session, and exposes NumPy results.

For new tiled JSON set `xfemm.version` to 2 and specify each block's
`meshDiameter` in model length units. Version 1 files keep `maxArea`
in squared units. See the [mesh-size migration notes](../docs/native-session-options.md#block-mesh-size).

```python
from xfemm import FemmSession

with FemmSession("model.fem") as session:
    session.setCircuit("phase-a", "current", 10)
    status = session.solve()
    nodal_solution = session.result()["A"]
```

Set the defaults for compressed planar magnetostatics in the tiled JSON file's
`problem` object:

```json
{
  "nativeInstanced": true,
  "nativeWarmStart": true
}
```

For a magnetic `.fem` file the corresponding settings are
`[NativeInstanced] = 1` and `[NativeWarmStart] = 1`. Use
`setRotationalInstances` to repeat the sector in that file. Both options
default to false when omitted. Call `setNativeInstanced` or
`setNativeWarmStart` before `mesh()` or `solve()` to override either
default for the current session.

```python
with FemmSession("motor.json") as session:
    session.setNativeWarmStart(False)
    for angle in (0.0, 0.5, 1.0):
        session.setAGEPosition("airgap", angle, 0)
        status = session.solve()
        torque = session.gapintegral("airgap", 0)
```

`setInstanceOverride` uses one-based instance and label indices, as in MATLAB.
`solve()` reports whether the compressed path and a warm start were used.
Warm starts reuse converged fields for eligible nonlinear problems without an
accepted initial state. `setNativeInstanced(False)` selects materialized solving.

For the opt-in solver and motion methods see the
[native session guide](../docs/native-session-options.md). It shows
`setNativeSolver`, `setTemplateOrdering` and `setEccentricPosition`,
including the supported partitions and how to interpret the returned
work counters. The checked linear methods also support eligible warm
starts. Restore `setNativeSolver("ordinary")` before leaving native mode.

The compressed solve prepares the in-memory `FPProc` geometry on the first
post-processing request. Field queries, circuit properties, force and energy
integrals, and `gapintegral` all use the same session. Calling `result()` for
a native model with circuits also opens that view to calculate physical flux
linkage. `instancedInfo()` reports mesh materializations, logical view builds,
native ordering builds, and whether post-processing geometry is open.
