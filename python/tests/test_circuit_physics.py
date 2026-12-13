"""Energy and reciprocity checks on a magnet-free pair of coupled windings."""
import json
from pathlib import Path

import numpy as np
import pytest

from xfemm import FemmSession


RING = Path(__file__).parents[2] / "mfemm/testing/tiled_ring.json"


@pytest.mark.parametrize("native", [False, True], ids=["materialized", "native"])
@pytest.mark.parametrize("nonlinear", [False, True], ids=["linear", "nonlinear"])
def test_coupled_windings(tmp_path, native, nonlinear):
    model = json.loads(RING.read_text())
    model["problem"].update(nativeInstanced=native, precision=1e-10)
    model["circuits"] = [{"name": name, "type": 1} for name in ("a", "b")]
    tile = model["tiles"][0]
    tile["geometry"]["labels"][0].update(circuit="a", turns=2)
    tile["repeat"].update(count=6, closure="periodic")
    if nonlinear:
        model["materials"][0]["bh"] = [[0, 0], [0.5, 400], [1, 900], [1.5, 2500]]
    path = tmp_path / "coupled.json"
    path.write_text(json.dumps(model))
    with FemmSession(path) as session:
        for index in [2, 4, 6]:
            session.setInstanceOverride(index, 1, circuit=2)

        def solve(currents):
            for name, value in zip(("a", "b"), currents):
                session.setCircuit(name, "current", float(value))
            assert session.solve()["nativeInstanced"] == native
            flux = np.array([session.getcircuitprops(name)[2] for name in ("a", "b")])
            return flux, session.totalfieldenergy(), session.totalfieldcoenergy()

        currents = np.array([8., -3.])
        flux, energy, coenergy = solve(currents)
        assert energy.real > 0 and coenergy.real > 0
        if not nonlinear:
            np.testing.assert_allclose(2 * energy, currents @ flux, rtol=1e-6)
            np.testing.assert_allclose(energy, coenergy, rtol=1e-6)
            reverse, _, _ = solve(-currents)
            np.testing.assert_allclose(reverse, -flux, rtol=1e-6)
        else:
            assert abs(energy - coenergy) > 1e-4 * abs(energy)

        # Perturb one winding at a time at fixed geometry and fixed other current.
        step = 0.001
        mutual = []
        for i, direction in enumerate(np.eye(2)):
            plus, _, wp = solve(currents + step * direction)
            minus, _, wm = solve(currents - step * direction)
            np.testing.assert_allclose((wp - wm) / (2 * step), flux[i], rtol=1e-4)
            mutual.append((plus[1 - i] - minus[1 - i]) / (2 * step))
        assert abs(mutual[0]) > 1e-10
        np.testing.assert_allclose(mutual[0], mutual[1], rtol=1e-4)
