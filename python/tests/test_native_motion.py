"""Exercise the public session with the same full annulus as the MEX tests."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from xfemm import FemmSession, SessionStateError, XfemmError


MODEL = Path(__file__).parents[2] / "mfemm" / "testing" / "tiled_motion.json"
MOTION = dict(rotorRadius=.04001, fixedRadius=.04299, dynamicX=.0003,
              staticY=-.0002, radialAmplitude=.00012, phaseDegrees=17.)


def drive(s):
    s.setNativeInstanced(True)
    s.setNativeWarmStart(True)
    s.setTemplateOrdering(True)
    for circuit, amps in zip(("field", "armature", "slot"), (60., 36., 31.)):
        s.setCircuit(circuit, "current", amps)
    s.setEccentricPosition("band", 13.125, MOTION)


def loads(s):
    return np.array([*s.gapintegral("band", 1), s.gapintegral("band", 0)])


def test_motion_sequence(tmp_path):
    cache = tmp_path / "motion.mesh"
    source = MODEL.read_bytes()
    with FemmSession(MODEL, template_cache=cache) as s:
        with pytest.raises(RuntimeError, match="enable native"):
            s.setNativeSolver("newton")
        drive(s)
        # Compare on the very same triangles even if refinement differs
        # between toolchains. Switching methods must clear the ordinary seed.
        assert s.solve()["nativeSolver"] == "ordinary"
        ordinary = loads(s)
        reference = s.result()["A"]
        s.setNativeSolver("newton", "panels", "air")
        first = s.solve()
        assert first["nativeSolver"] == "newton" and first["nativePartition"] == "panels"
        assert not first["warmStartUsed"] and not first["coldRetry"]
        assert first["factorBuilds"] > first["symbolicHits"] > 0
        assert 0 < first["retainedDofs"] < first["nodeCount"]
        assert 0 <= first["residual"] <= 1e-11
        assert not s.instancedInfo()["postProcessorReady"]
        with pytest.raises(ValueError, match="native warm starts"):
            s.accept()
        initial = s.result()
        np.testing.assert_allclose(initial["current"], [60, 36, 31], atol=1e-10)
        expected = loads(s)
        print("motion nodes", first["nodeCount"], "ordinary", ordinary, "recovered", expected)
        np.testing.assert_allclose(initial["A"], reference, atol=1e-7)
        np.testing.assert_allclose(expected, ordinary, atol=1e-6)
        # Archived ordinary solves on the N5 and Ubuntu 26.04 meshes.
        # Keep the original absolute limit on each known discretisation.
        anchors = {
            17216: [.92310161, 2.74257021, -7.17401174],
            17188: [.92256466, 2.74268089, -7.17389847],
        }
        assert first["nodeCount"] in anchors, "check ordinary loads on new motion discretisation"
        np.testing.assert_allclose(expected, anchors[first["nodeCount"]], atol=1e-5)
        for options in [("explicit",), ("hybrid", "panels", "air"), ("newton", "tiles", "air"),
                        ("lagged", "global", "air"), ("newton", "global", "steel"),
                        ("newton", "global"), ("newton", "guess"), ("missing",)]:
            with pytest.raises(ValueError):
                s.setNativeSolver(*options)
        with pytest.raises(RuntimeError, match="ordinary"):
            s.setNativeInstanced(False)
        for bad in [{}, dict(MOTION, order=2.5), dict(MOTION, x=0.),
                    dict(MOTION, phaseDegrees=np.inf), dict(MOTION, fixedRadius=.06)]:
            with pytest.raises(ValueError):
                s.setEccentricPosition("band", 25, bad)
        with pytest.raises(RuntimeError, match="clearance"):
            s.setEccentricPosition("band", 25, dict(MOTION, dynamicX=.005))
        info = s.instancedInfo()
        assert info["movementRejected"] and info["minimumClearanceMetres"] > 0
        assert info["minimumAreaRatio"] > 0 and info["minimumAngleDegrees"] > 0
        np.testing.assert_array_equal(s.result()["A"], initial["A"])
        np.testing.assert_array_equal(loads(s), expected)
        repeat = s.solve()
        assert repeat["warmStartUsed"] and repeat["assemblies"] == 1 and not repeat["iterations"]
        s.setCircuit("slot", "current", 32.)
        changed = s.solve()
        assert changed["warmStartUsed"] and not changed["coldRetry"]
        s.setEccentricPosition("band", 15., dict(MOTION, staticY=0.))
        with pytest.raises(SessionStateError):
            s.result()
        assert not s.solve()["warmStartUsed"]
        assert s.instancedInfo()["nativeOrderingBuildCount"] == 1
        assert s.instancedInfo()["materializationCount"] == 0
        with FemmSession(MODEL, template_cache=cache) as fresh:
            drive(fresh)
            fresh.setCircuit("slot", "current", 32.)
            fresh.setEccentricPosition("band", 15., dict(MOTION, staticY=0.))
            assert fresh.solve()["nativeSolver"] == "ordinary"
            np.testing.assert_allclose(s.result()["A"], fresh.result()["A"], atol=1e-7)
            np.testing.assert_allclose(loads(s), loads(fresh), atol=1e-6)
    assert MODEL.read_bytes() == source
    with pytest.raises(XfemmError, match="magnetisation"):
        FemmSession(MODEL, rotor_frame=True)


def test_recovery_and_switching(tmp_path):
    model = json.loads(MODEL.read_text())
    del model["materials"][0]["bh"]
    linear = tmp_path / "linear.json"
    linear.write_text(json.dumps(model))
    with FemmSession(linear) as s:
        drive(s)
        with pytest.raises(ValueError, match="B-H"):
            s.setNativeSolver("newton")
        s.setNativeSolver("linear")
        assert not s.solve()["warmStartUsed"]
        reference = s.result()
        for method in ("explicit", "implicit"):
            for air in ("global", "panels"):
                s.setNativeSolver(method, air, "air")
                first = s.solve()
                assert first["factorBuilds"] and not first["warmStartUsed"]
                assert first["nativeSolver"] == method and first["nativePartition"] == air
                np.testing.assert_allclose(s.result()["A"], reference["A"], atol=1e-7)
                again = s.solve()
                assert again["warmStartUsed"] and again["factorHits"] and not again["factorBuilds"]
        s.setNativeSolver("ordinary")
        s.setNativeInstanced(False)
        assert not s.solve()["nativeInstanced"]


def test_machine_outputs_and_direct_newton():
    with FemmSession(MODEL) as s:
        drive(s)
        with pytest.raises(RuntimeError):
            s.machineOutputs()
        s.solve()
        with pytest.raises(ValueError, match="air gap"):
            s.machineOutputs("missing")
        circuits = s.machineOutputs()
        assert circuits["gapCopies"] == 0 and circuits["peakSteel"] == 0
        direct = s.machineOutputs("band", peak=True, windingForce=True)
        assert direct["gapCopies"] == 1 and direct["peakSteel"] > 0
        assert np.hypot(direct["windingFx"], direct["windingFy"]) > 0
        info = s.instancedInfo()
        if "-DXFEMM_ENABLE_NEWTON_CHOLMOD=ON" in os.getenv("CMAKE_ARGS", "").split():
            assert info["newtonCholmod"]
        assert not info["postProcessorReady"] and info["nativeOutputExpansions"] == 0
        assert circuits["circuits"] == direct["circuits"]
        np.testing.assert_allclose([direct[k] for k in ("fx", "fy", "torque")], loads(s), atol=1e-10)
        assert len(direct["circuits"]) == 3
        for c in direct["circuits"]:
            np.testing.assert_allclose([c["current"], c["voltage"], c["linkage"]],
                                       s.getcircuitprops(c["name"]), atol=1e-10)
        reference = s.result()["A"]
        s.setNativeStiffnessCache(True)
        s.setNativeVolumeBatching(True)
        s.setNativeMultigrid(False)
        for method in ("newton-amd", "newton-gram"):
            with pytest.raises(ValueError, match="partition"):
                s.setNativeSolver(method, "global", "air")
            if not info["newtonCholmod"]:
                with pytest.raises(RuntimeError, match="XFEMM_ENABLE_NEWTON_CHOLMOD"):
                    s.setNativeSolver(method)
                assert s.machineOutputs("band")["torque"] == direct["torque"]
                continue
            s.setNativeSolver(method)
            status = s.solve()
            assert status["nativeSolver"] == method and status["interfaceFactors"] > 0
            assert (status["gramPatterns"] > 0) == (method == "newton-gram")
            assert not status["warmStartUsed"] and not status["coldRetry"]
            assert s.machineOutputs("band")["torque"] == pytest.approx(direct["torque"], abs=1e-6)
            np.testing.assert_allclose(s.result()["A"], reference, atol=1e-7)
            assert s.solve()["warmStartUsed"]
        s.setNativeSolver("newton")
        status = s.solve()
        assert status["gramPatterns"] == status["interfaceFactors"] == 0
        assert status["stiffnessReuses"] > 0 and status["volumeBatches"] > 0
        np.testing.assert_allclose(s.result()["A"], reference, atol=1e-7)
        s.setTime(1.)
        with pytest.raises(ValueError, match="stale"):
            s.machineOutputs()
        s.setCircuit("slot", "current", 32)
        with pytest.raises(RuntimeError):
            s.machineOutputs()


@pytest.mark.parametrize("outer", [False, True])
def test_conforming_gap(outer):
    with FemmSession(MODEL) as s:
        s.setNativeInstanced(True)
        s.setNativeWarmStart(True)
        s.setCircuit("field", "current", 60.)
        s.setCircuit("armature", "current", 36.)
        s.setCircuit("slot", "current", 31.)
        with pytest.raises(ValueError):
            s.makeConformingGap("band", "steel", 2)
        s.makeConformingGap("band", "air", 2, outer)
        inner, outside = .04001, .04790
        s.setAnnularDisplacement(inner, outside, 0., 0., outer)
        s.solve()
        before = s.result()["A"].copy()
        s.setAnnularDisplacement(inner, outside, .0003, -.0002, outer, True)
        with pytest.raises(SessionStateError):
            s.result()
        assert s.solve()["warmStartUsed"]
        actual = s.result()["A"].copy()
        assert np.max(abs(actual-before)) > 1.e-7
        info = s.instancedInfo()
        assert info["minimumClearanceMetres"] == pytest.approx(outside-inner-np.hypot(.0003, .0002))
        assert info["nativeOrderingBuildCount"] == 1
        for theta in np.arange(4)*np.pi/2+np.pi/4:
            for r in (.0275, .0375):
                s.selectblock(r*np.cos(theta)+(0 if outer else .0003),
                              r*np.sin(theta)-(0 if outer else .0002))
        load = [s.blockintegral(i).real for i in (18, 19, 22)]
        assert np.all(np.isfinite(load)) and abs(load[2]) > 1.
        with pytest.raises(RuntimeError, match="clearance"):
            s.setAnnularDisplacement(inner, outside, .009, 0., outer, True, 7.)
        assert s.instancedInfo()["movementRejected"]
        assert s.blockintegral(18).real == load[0]
        np.testing.assert_array_equal(s.result()["A"], actual)
        s.setAnnularDisplacement(inner, outside, 0., 0., outer, True, 7.)
        assert not s.solve()["warmStartUsed"]
        s.setAnnularDisplacement(inner, outside, 0., 0., outer, False, 0.)
        s.solve()
        np.testing.assert_allclose(s.result()["A"], before, atol=1.e-8)
        with pytest.raises(ValueError):
            s.setCartesianDisplacements([[0]+[0]*8])
        rows = [[i+1, .001]+[0]*7 for i in range(info["instanceCount"])]
        s.setCartesianDisplacements(rows)
        s.solve()
        np.testing.assert_allclose(s.result()["A"], before, atol=1.e-8)
        s.setCartesianDisplacements([])
