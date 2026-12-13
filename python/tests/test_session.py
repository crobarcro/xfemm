import json
from pathlib import Path

import numpy as np
import pytest

from xfemm import FemmSession, SessionStateError, XfemmError


MODEL = Path(__file__).parents[2] / "cfemm" / "fsolver" / "test" / "Temp.fem"
UNIFORM_MODEL = Path(__file__).parent / "data" / "uniform.fem"
TILED_MODEL = Path(__file__).parents[2] / "mfemm" / "testing" / "tiled_ring.json"


def test_session_lifecycle_and_numpy_results():
    with FemmSession(MODEL) as session:
        count = session.mesh()
        assert count > 0
        status = session.solve()
        assert status["success"] is True
        assert status["elementCount"] == count

        result = session.result()
        assert result["A"].shape == (status["nodeCount"],)
        assert result["x"].dtype == np.float64
        session.accept()

    with pytest.raises(SessionStateError, match="closed"):
        session.mesh()


def test_result_requires_solve():
    with FemmSession(MODEL) as session:
        with pytest.raises(SessionStateError, match="solve first"):
            session.result()


def test_invalid_material_curve_is_reported_at_load(tmp_path):
    model = tmp_path / "invalid-curve.fem"
    text = UNIFORM_MODEL.read_text()
    text = text.replace("<BHPoints> = 0", "<BHPoints> = 1\n0 0", 1)
    model.write_text(text)

    with pytest.raises(XfemmError, match="zero points or at least two"):
        FemmSession(model)


def test_uniform_field_solve_is_in_memory(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with FemmSession(UNIFORM_MODEL) as session:
        status = session.solve()
        assert status["nodeCount"] == session.result()["A"].size
        x = np.array([0.25, 0.5, 0.75])
        np.testing.assert_allclose(session.geta(x, 0.5).real, 0.25 * x, atol=1e-7)
        np.testing.assert_allclose(session.getb([[0.5, 0.5]]).real,
                                   [[0.0, -0.25]], atol=1e-7)

    # Solving must not use a hidden legacy solution round trip.
    assert list(tmp_path.iterdir()) == []


def test_block_selection_change_rebuilds_stress_tensor_mask():
    with FemmSession(MODEL) as session:
        session.solve()
        session.groupselectblock(3, clearselected=True)
        selected = np.array([session.blockintegral(i) for i in (18, 19, 22)])
        session.clearblock()
        cleared = np.array([session.blockintegral(i) for i in (18, 19, 22)])

    # Temp.fem group 3 is the force-integral selection used by fpproc/main.cpp.
    # Its net weighted-stress result is near equilibrium but still nonzero, which
    # is enough to detect stale-mask reuse after the selection is cleared.
    selected_scale = np.max(np.abs(selected))
    assert selected_scale > 1e-14
    assert np.max(np.abs(cleared)) < selected_scale * 1e-3


def test_compressed_tiled_session_uses_same_object_for_solve_and_postprocessing(tmp_path):
    model = json.loads(TILED_MODEL.read_text())
    model["materials"][0]["bh"] = [[0, 0], [0.5, 400], [1, 900], [1.5, 2500]]
    model["tiles"][0]["repeat"].update(count=6, closure="periodic")
    model["problem"].update(nativeInstanced=True, nativeWarmStart=True)
    filename = tmp_path / "tiled.JSON"
    original = json.dumps(model)
    filename.write_text(original)

    with FemmSession(filename) as session:
        session.setInstanceOverride(1, 1, currentScale=2)
        session.setCircuit("phase", "current", 10)
        count = session.mesh()
        assert count > 0
        first = session.solve()
        assert first["nativeInstanced"] and not first["warmStartUsed"]
        assert first["elementCount"] == count
        second = session.solve()
        assert second["warmStartUsed"]
        assert not session.instancedInfo()["postProcessorReady"]
        assert first["nodeCount"] == second["nodeCount"] == session.nummeshnodes()
        assert session.instancedInfo()["viewGenerationCount"] == 1
        assert session.instancedInfo()["nativeOrderingBuildCount"] == 1
        assert session.instancedInfo()["materializationCount"] == 0

        field = session.getb(0.055, 0.004)
        assert np.all(np.isfinite(field)) and np.linalg.norm(field) > 0
        linkage = session.getcircuitprops("phase")[2]
        assert abs(linkage) > 0
        np.testing.assert_allclose(session.result()["fluxLinkage"], [linkage])
        assert session.instancedInfo()["postProcessorReady"]
        assert session.totalfieldenergy().real > 0

        session.setNativeWarmStart(False)
        cold_again = session.solve()
        assert cold_again["nativeInstanced"] and not cold_again["warmStartUsed"]
        session.reject()
        with pytest.raises(SessionStateError, match="solve first"):
            session.result()

        session.setNativeInstanced(False)
        reference = session.solve()
        assert not reference["nativeInstanced"]
        np.testing.assert_allclose(session.getb(0.055, 0.004), field, rtol=1e-5, atol=1e-8)
        assert session.instancedInfo()["materializationCount"] == 1
        session.setNativeInstanced(True)
        assert session.solve()["nativeInstanced"]
        assert session.instancedInfo()["materializationCount"] == 1
        session.accept()

    assert filename.read_text() == original


def test_rotational_fem_can_use_the_compressed_solver():
    tile = MODEL.parents[2] / "fpproc" / "test" / "fixtures" / "d_ring_tile.fem"
    with FemmSession(tile) as session:
        session.setRotationalInstances(0, 0, 8)
        session.setNativeInstanced(True)
        assert session.solve()["nativeInstanced"]
        assert session.instancedInfo()["instanceCount"] == 8
        assert session.instancedInfo()["materializationCount"] == 0


def test_rotational_fem_uses_saved_defaults_with_session_override(tmp_path):
    tile = MODEL.parents[2] / "fpproc" / "test" / "fixtures" / "d_ring_tile.fem"
    filename = tmp_path / "tile.fem"
    filename.write_text("[NativeInstanced] = 1\n[NativeWarmStart] = 0\n" + tile.read_text())
    with FemmSession(filename) as session:
        session.setRotationalInstances(0, 0, 8)
        assert session.solve()["nativeInstanced"]
        session.setNativeInstanced(False)
        assert not session.solve()["nativeInstanced"]


def test_template_cache_across_native_sessions(tmp_path):
    model = json.loads(TILED_MODEL.read_text())
    model["tiles"][0]["repeat"].update(count=6, closure="periodic")
    model["problem"]["nativeInstanced"] = True
    filename = tmp_path / "sector.json"
    filename.write_text(json.dumps(model))
    cache = tmp_path / "sector.xfmt"

    def solve(path):
        with FemmSession(filename, template_cache=path) as session:
            session.setCircuit("phase", "current", 1)
            assert session.solve()["nativeInstanced"]
            assert session.instancedInfo()["materializationCount"] == 0
            return session.result()["A"].copy()

    expected = solve(None)
    np.testing.assert_allclose(solve(cache), expected)
    assert cache.read_bytes().startswith(b"XFEMM-TEMPLATE 1\n")
    np.testing.assert_allclose(solve(cache), expected)
    cache.write_bytes(b"truncated")
    with pytest.raises(XfemmError, match="template cache"):
        solve(cache)
    assert cache.read_bytes() == b"truncated"
    with pytest.raises(XfemmError, match="tiled JSON"):
        FemmSession(MODEL, template_cache=cache)
