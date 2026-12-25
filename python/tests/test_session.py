import json
from pathlib import Path

import numpy as np
import pytest

from xfemm import FemmSession, SessionStateError, XfemmError


MODEL = Path(__file__).parents[2] / "cfemm" / "fsolver" / "test" / "Temp.fem"
UNIFORM_MODEL = Path(__file__).parent / "data" / "uniform.fem"
SERIES_MODEL = Path(__file__).parent / "data" / "series_circuit.fem"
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


def test_series_circuit_properties_use_solved_current(tmp_path):
    with FemmSession(SERIES_MODEL) as session:
        session.setCircuit("a", "current", 2.0)
        session.solve()
        at_two_amps = session.getcircuitprops("a")
        assert at_two_amps[0] == 2.0
        assert abs(at_two_amps[2]) > 1e-12
        np.testing.assert_allclose(session.result()["fluxLinkage"], [at_two_amps[2]], atol=0)

        session.setCircuit("a", "current", 3.0)
        session.solve()
        at_three_amps = session.getcircuitprops("a")
        assert at_three_amps[0] == 3.0
        np.testing.assert_allclose(session.result()["fluxLinkage"], [at_three_amps[2]], atol=0)
        np.testing.assert_allclose(at_three_amps[2], 1.5 * at_two_amps[2], rtol=1e-6)

    reordered = tmp_path / "series_circuit_reordered.fem"
    lines = SERIES_MODEL.read_text().splitlines()
    lines[-3], lines[-1] = lines[-1], lines[-3]
    reordered.write_text("\n".join(lines) + "\n")
    with FemmSession(reordered) as session:
        session.setCircuit("a", "current", 2.0)
        session.solve()
        np.testing.assert_allclose(session.getcircuitprops("a"), at_two_amps, rtol=1e-6)


def test_solid_series_circuit_uses_solved_voltage_gradient(tmp_path):
    model = tmp_path / "solid_series.fem"
    text = SERIES_MODEL.read_text().replace("<TotalAmps_re> = 0", "<TotalAmps_re> = 2")
    text = text.replace("<Sigma> = 0", "<Sigma> = 58")
    model.write_text(text.replace("\t100\t", "\t1\t").replace("\t-100\t", "\t-1\t"))

    with FemmSession(model) as session:
        session.solve()
        current, voltage, linkage = session.getcircuitprops("a")
        assert current == 2.0
        # Two 1 m long, 1 m² conductors in series, each at 58 MS/m.
        np.testing.assert_allclose(voltage, 2 * current / 58e6, rtol=1e-8, atol=0)
        assert linkage.real > 1e-12
        np.testing.assert_allclose(session.getpointvalues(0.5, 0.5)[0, 8], 2e-6, rtol=1e-8)


@pytest.mark.parametrize("circuit_type", [0, 1], ids=["parallel", "series"])
def test_compressed_tiled_session_uses_same_object_for_solve_and_postprocessing(tmp_path, circuit_type):
    model = json.loads(TILED_MODEL.read_text())
    model["materials"][0]["bh"] = [[0, 0], [0.5, 400], [1, 900], [1.5, 2500]]
    model["circuits"][0]["type"] = circuit_type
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
        circuit = session.getcircuitprops("phase")
        assert circuit[0] == 10.0
        assert abs(circuit[2]) > 0
        np.testing.assert_allclose(session.result()["fluxLinkage"], [circuit[2]])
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
        np.testing.assert_allclose(session.getcircuitprops("phase"), circuit, rtol=1e-5)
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


def test_tiled_mesh_diameter_invalidates_old_area_cache(tmp_path):
    model = json.loads(TILED_MODEL.read_text())
    model["tiles"][0]["repeat"].update(count=1, closure="periodic")
    filename = tmp_path / "sector.json"
    cache = tmp_path / "sector.xfmt"
    filename.write_text(json.dumps(model))
    with FemmSession(filename, template_cache=cache) as session:
        coarse = session.mesh()

    # A legacy MFEMM export stored the same number in an area field.
    model["xfemm"]["version"] = 2
    label = model["tiles"][0]["geometry"]["labels"][0]
    label["meshDiameter"] = label.pop("maxArea")
    filename.write_text(json.dumps(model))
    with pytest.raises(XfemmError, match="template cache inputs changed"):
        FemmSession(filename, template_cache=cache)
    with FemmSession(filename) as session:
        assert session.mesh() > coarse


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
            circuit = session.getcircuitprops("phase")
            assert abs(circuit[2]) > 1e-12
            return np.concatenate((session.result()["A"].ravel(), circuit))

    expected = solve(None)
    np.testing.assert_allclose(solve(cache), expected)
    saved = cache.read_bytes()
    assert saved.startswith(b"XFEMM-TEMPLATE 2\n")
    np.testing.assert_allclose(solve(cache), expected)
    previous = saved.replace(b"XFEMM-TEMPLATE 2", b"XFEMM-TEMPLATE 1", 1)
    cache.write_bytes(previous)
    with pytest.raises(XfemmError, match="unsupported template cache version"):
        solve(cache)
    assert cache.read_bytes() == previous
    cache.write_bytes(b"truncated")
    with pytest.raises(XfemmError, match="template cache"):
        solve(cache)
    assert cache.read_bytes() == b"truncated"
    with pytest.raises(XfemmError, match="tiled JSON"):
        FemmSession(MODEL, template_cache=cache)
