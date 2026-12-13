"""DC reference values independent of the field discretisation."""
from pathlib import Path

import numpy as np
import pytest

from xfemm import FemmSession


@pytest.mark.parametrize("series", [True, False], ids=["series", "parallel"])
@pytest.mark.parametrize("depth", [0.25, 1.5])
def test_uniform_conductors(tmp_path, series, depth):
    # Two separate 1 m² solid conductors. Only the series return has -1 turn.
    source = Path(__file__).parent / "data" / "series_circuit.fem"
    text = source.read_text().replace("<Sigma> = 0", "<Sigma> = 58")
    text = text.replace("[Depth]       =  1", f"[Depth] = {depth}")
    text = text.replace("<CircuitType> = 1", f"<CircuitType> = {int(series)}")
    text = text.replace("\t100\t", "\t1\t").replace("\t-100\t", "\t-1\t" if series else "\t1\t")
    model = tmp_path / "conductors.fem"
    model.write_text(text)
    resistance = depth / 58e6 * (2 if series else 0.5)
    with FemmSession(model) as session:
        for drive in [4.0, -2.0]:
            session.setCircuit("a", "current", drive)
            session.solve()
            amps, volts, linkage = session.getcircuitprops("a")
            assert amps == drive and linkage.real * drive > 0
            np.testing.assert_allclose(volts, drive * resistance, rtol=1e-8, atol=0)
            loss = 0
            for x, fraction in zip([0.5, 2.5], [1, -1] if series else [0.5, 0.5]):
                current = session.blockintegral(7, x, 0.5)
                np.testing.assert_allclose(current, drive * fraction, rtol=1e-8)
                loss += session.blockintegral(4, x, 0.5)
            np.testing.assert_allclose(loss, drive**2 * resistance, rtol=1e-8, atol=0)
