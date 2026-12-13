# xfemm Python interface

The Python package provides one stateful class, `xfemm.FemmSession`. It loads
a magnetic `.fem` problem or a tiled-magnetic `.json` model, meshes and solves
it through xfemm's C++ session, and exposes NumPy results.

```python
from xfemm import FemmSession

with FemmSession("model.fem") as session:
    session.setCircuit("phase-a", "current", 10)
    status = session.solve()
    nodal_solution = session.result()["A"]
```

The same object supports compressed planar magnetostatics. Enable it before
calling `mesh()` or `solve()`.

```python
with FemmSession("motor.json") as session:
    session.setNativeInstanced(True)
    session.setNativeWarmStart(True)
    for angle in (0.0, 0.5, 1.0):
        session.setAGEPosition("airgap", angle, 0)
        status = session.solve()
        torque = session.gapintegral("airgap", 0)
```

Use `setRotationalInstances` to repeat a sector from a `.fem` problem.
`setInstanceOverride` uses one-based instance and label indices, as in MATLAB.
`solve()` reports whether the compressed path and a warm start were used.
Warm starts reuse converged fields for eligible nonlinear problems without an
accepted initial state. `setNativeInstanced(False)` selects materialized solving.

The compressed solve prepares the in-memory `FPProc` geometry on the first
post-processing request. Field queries, circuit properties, force and energy
integrals, and `gapintegral` all use the same session. Calling `result()` for
a native model with circuits also opens that view to calculate physical flux
linkage. `instancedInfo()` reports mesh materializations, logical view builds,
native ordering builds, and whether post-processing geometry is open.
