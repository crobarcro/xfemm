"""Public single-class xfemm session API."""

from __future__ import annotations

from os import PathLike
from typing import Any

import numpy as np

from ._xfemm import NativeSession


class XfemmError(RuntimeError):
    """Base class for Python-facing xfemm errors."""


class SolverError(XfemmError):
    """Raised when a native meshing or solving operation fails."""


class SessionStateError(XfemmError):
    """Raised when an operation is invalid in the current session state."""


class FemmSession:
    """Stateful magnetic xfemm analysis and post-processing session.

    Load a magnetic ``.fem`` problem or a tiled-magnetic ``.json`` model.
    Method names intentionally match ``xfemm.femmsession`` in MATLAB. Point
    results are Python-oriented: samples occupy rows.
    """

    def __init__(self, filename: str | PathLike[str], *,
                 template_cache: str | PathLike[str] | None = None,
                 rotor_frame: bool = False):
        """Optionally cache tiled meshes and centre rotor functions on the moving shaft."""
        try:
            self._native: NativeSession | None = NativeSession(
                str(filename), "" if template_cache is None else str(template_cache), rotor_frame
            )
        except (RuntimeError, ValueError) as exc:
            raise XfemmError(str(exc)) from exc

    def __enter__(self) -> "FemmSession":
        self._require_open()
        return self

    def __exit__(self, *_: Any) -> None:
        self.close()

    def close(self) -> None:
        self._native = None

    def _require_open(self) -> NativeSession:
        if self._native is None:
            raise SessionStateError("session is closed")
        return self._native

    def setBackend(self, name: str) -> None:
        self._require_open().set_backend(name.lower())

    def mesh(self) -> int:
        native = self._require_open()
        try:
            return native.mesh()
        except RuntimeError as exc:
            raise SolverError(str(exc)) from exc

    def setRotationalInstances(
        self, centerX: float, centerY: float, instanceCount: int, totalAngle: float = 360
    ) -> None:
        """Mesh one sector with Tangle and repeat it around the given centre."""
        native = self._require_open()
        try:
            native.set_rotational_instances(centerX, centerY, instanceCount, totalAngle)
        except RuntimeError as exc:
            raise SolverError(str(exc)) from exc

    def setInstanceOverride(
        self, instance: int, sourceLabel: int, circuit: int = 0,
        magnetisationRotation: float | None = None, currentScale: float | None = None
    ) -> None:
        """Override one label using one-based indices, with 0 for an unchanged circuit."""
        self._require_open().set_instance_override(
            instance, sourceLabel, circuit, magnetisationRotation, currentScale
        )

    def instancedInfo(self) -> dict[str, int | bool | float]:
        """Return instancing identities and counters for the current session."""
        return self._require_open().instanced_info()

    def setNativeSolver(self, method: str, partition: str = "tiles",
                        rotorAirMaterial: str = "") -> None:
        """Select ordinary, linear, explicit, implicit, newton, hybrid or lagged.

        Optional newton-amd and newton-gram require CHOLMOD and tiles.

        Enable native instancing first. For panels or global partitions
        supply the rotor air material name. See docs/native-session-options.md.
        """
        self._require_open().set_native_solver(method, partition, rotorAirMaterial)

    def setNativeStiffnessCache(self, enabled: bool) -> None:
        """Cache rotation-invariant element stiffness during native assembly."""
        self._require_open().set_native_stiffness_cache(enabled)

    def setNativeVolumeBatching(self, enabled: bool) -> None:
        """Group native volume assembly by template and element."""
        self._require_open().set_native_volume_batching(enabled)

    def setNativeMultigrid(self, enabled: bool) -> None:
        """Request reusable GAMG for native PETSc solves."""
        self._require_open().set_native_multigrid(enabled)

    def setTemplateOrdering(self, enabled: bool) -> None:
        """Select template ordering before the first native solve."""
        self._require_open().set_template_ordering(enabled)

    def makeConformingGap(self, gap: str, air: str, layers: int, movingOuter: bool = False,
                          degrees: float = 0., limits=(1.e-6, 1.e-4, 0.)) -> None:
        """Replace a centred full circular coupling with welded air triangles.

        Limits are minimum area ratio, angle in degrees and remaining collar
        width in metres. Configure before choosing a specialised solver.
        """
        self._require_open().make_conforming_gap(gap, air, layers, movingOuter, degrees, limits)

    def setAnnularDisplacement(self, inner: float, outer: float, dx: float, dy: float,
                               movingOuter: bool = False, seed: bool = False,
                               degrees: float | None = None) -> None:
        """Absolute world displacement in metres. An angle re-pairs the strip."""
        self._require_open().set_annular_displacement(inner, outer, dx, dy, movingOuter, seed, degrees)

    def setCartesianDisplacements(self, rows) -> None:
        """Replace world fields. Rows give one-based instance, then four
        coefficients each for dx, dy in the basis (1, x, y, xy) in metres.
        An empty list clears all displacements.
        """
        self._require_open().set_cartesian_displacements(rows)

    def setEccentricPosition(self, name: str, mechanicalDegrees: float,
                              motion: dict[str, float]) -> None:
        """Replace the rotor pose. Lengths are metres, angles are degrees.

        Supply rotorRadius and fixedRadius. Optional staticX/Y are in
        stator axes, dynamicX/Y in rotor axes. radialAmplitude, order
        (default 2) and phaseDegrees define a rotor-frame radial cosine.
        """
        self._require_open().set_eccentric_position(name, mechanicalDegrees, motion)

    def setNativeInstanced(self, enabled: bool) -> None:
        """Override the file's compressed planar solve default for this session."""
        self._require_open().set_native_instanced(enabled)

    def setNativeWarmStart(self, enabled: bool) -> None:
        """Override the file's warm-start default for eligible native solves."""
        self._require_open().set_native_warm_start(enabled)

    def setCircuit(self, name: str, constraint: str, value: complex = 0) -> None:
        self._require_open().set_circuit(name, constraint.lower(), complex(value))

    def setAGEPosition(self, name: str, innerAngle: float, outerAngle: float) -> None:
        self._require_open().set_age_position(name, innerAngle, outerAngle)

    def setFrequency(self, frequency: float) -> None:
        self._require_open().set_frequency(frequency)

    def setTime(self, time: float) -> None:
        self._require_open().set_time(time)

    def solve(self) -> dict[str, Any]:
        native = self._require_open()
        try:
            return native.solve()
        except (RuntimeError, ValueError) as exc:
            raise SolverError(str(exc)) from exc

    def machineOutputs(self, gap: str = "", peak: bool = False,
                       windingForce: bool = False) -> dict[str, Any]:
        """Read native DC series circuits and optional machine loads without expansion.

        Pass the circular gap name for full-machine torque and net force.
        Modelled winding force and peak nonlinear steel B are opt-in.
        Unrequested quantities are zero. All results use SI units.
        """
        return self._require_open().machine_outputs(gap, peak, windingForce)

    def result(self) -> dict[str, Any]:
        native = self._require_open()
        try:
            return native.result()
        except RuntimeError as exc:
            raise SessionStateError(str(exc)) from exc

    def accept(self) -> None:
        native = self._require_open()
        try:
            native.accept()
        except RuntimeError as exc:
            raise SessionStateError(str(exc)) from exc

    def reject(self) -> None:
        self._require_open().reject()

    def getpointvalues(self, x: Any, y: Any = None) -> np.ndarray:
        return self._require_open().getpointvalues(_points(x, y))

    def geta(self, x: Any, y: Any = None) -> np.ndarray:
        return self.getpointvalues(x, y)[:, 0]

    def getb(self, x: Any, y: Any = None) -> np.ndarray:
        return self.getpointvalues(x, y)[:, 1:3]

    def geth(self, x: Any, y: Any = None) -> np.ndarray:
        return self.getpointvalues(x, y)[:, 5:7]

    def smoothon(self) -> None:
        self._require_open().smooth(True)

    def smoothoff(self) -> None:
        self._require_open().smooth(False)

    def smooth(self, flag: str) -> None:
        if flag not in ("on", "off"):
            raise ValueError("flag must be 'on' or 'off'")
        self._require_open().smooth(flag == "on")

    def clearcontour(self) -> None:
        self._require_open().clearcontour()

    def addcontour(self, x: Any, y: Any = None) -> None:
        self._require_open().addcontour(_points(x, y))

    def newcontour(self, x: Any, y: Any = None) -> None:
        self.clearcontour()
        self.addcontour(x, y)

    def lineintegral(self, type: int) -> np.ndarray:
        return self._require_open().lineintegral(type)

    def selectblock(self, x: float, y: float, clearselected: bool = False) -> None:
        if clearselected:
            self.clearblock()
        self._require_open().selectblock(x, y)

    def groupselectblock(self, groupno: Any, clearselected: bool = False) -> None:
        if clearselected:
            self.clearblock()
        groups = np.asarray(groupno, dtype=np.int64).reshape(-1)
        if groups.size == 0:
            self._require_open().selectallblocks()
            return
        for group in groups:
            self._require_open().groupselectblock(int(group))

    def selectallblocks(self) -> None:
        self._require_open().selectallblocks()

    def clearblock(self) -> None:
        self._require_open().clearblock()

    def blockintegral(self, type: int, x: Any = None, y: Any = None) -> complex:
        if x is not None:
            points = _points(x, y)
            self.clearblock()
            for px, py in points:
                self.selectblock(px, py)
        return self._require_open().blockintegral(type)

    def totalfieldenergy(self) -> complex:
        self.selectallblocks()
        return self.blockintegral(2)

    def totalfieldcoenergy(self) -> complex:
        self.selectallblocks()
        return self.blockintegral(17)

    def gapintegral(self, boundary: str, type: int) -> complex | tuple[complex, complex]:
        """Integrate an air gap using FEMM integral codes 0 through 6."""
        return self._require_open().gapintegral(boundary, type)

    def getprobleminfo(self) -> np.ndarray:
        return self._require_open().getprobleminfo()

    def getcircuitprops(self, circuitname: str) -> np.ndarray:
        return self._require_open().getcircuitprops(circuitname)

    def circuitRL(self, circuitname: str) -> tuple[complex, complex]:
        values = self.getcircuitprops(circuitname)
        return values[1] / values[0], values[2] / values[0]

    def nummeshnodes(self) -> int:
        return self._require_open().nummeshnodes()

    def numelements(self) -> int:
        return self._require_open().numelements()


def _points(x: Any, y: Any) -> np.ndarray:
    if y is None:
        points = np.asarray(x, dtype=np.float64)
        if points.ndim == 1 and points.size == 2:
            points = points.reshape(1, 2)
        if points.ndim < 2 or points.shape[-1] != 2:
            raise ValueError("a single coordinate argument must have final dimension 2")
        return np.ascontiguousarray(points.reshape(-1, 2))
    xa, ya = np.broadcast_arrays(np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64))
    return np.ascontiguousarray(np.column_stack((xa.reshape(-1), ya.reshape(-1))))
