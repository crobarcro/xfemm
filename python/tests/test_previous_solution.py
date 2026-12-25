"""Check DC post-processing through the public session API."""
from pathlib import Path

import numpy as np
import pytest

from xfemm import FemmSession


@pytest.mark.parametrize("mode, expected_h", [(1, 30.0), (2, 20.0)])
def test_biased_field(tmp_path, mode, expected_h):
    # At the middle knot of this uniformly spaced, symmetric spline domain,
    # dH/dB = (540 - 0) / 1.8 = 300 and H/B = 180 / 0.9 = 200 A/(m T).
    # With Bx = 0.1 T the corresponding Hx values are 30 and 20 A/m.
    root = Path(__file__).resolve().parents[2]
    bias = root / "cfemm/fpproc/test/fixtures/previous_dc.ans"
    text = (Path(__file__).parent / "data/uniform.fem").read_text()
    text = text.replace('[PrevSoln] = ""', f'[PrevSoln] = "{bias.as_posix()}"')
    text = text.replace("[PrevType] = 0", f"[PrevType] = {mode}")
    text = text.replace("[dosmartmesh] =  1", "[dosmartmesh] =  0")
    text = text.replace("<A_1> = 0.25", "<A_1> = 0").replace("<A_2> = 0", "<A_2> = 0.1")
    text = text.replace("<BHPoints> = 0", "<BHPoints> = 3\n0 0\n0.9 180\n1.8 540")
    model = tmp_path / "perturbation.fem"
    model.write_text(text)
    with FemmSession(model) as session:
        session.solve()
        np.testing.assert_allclose(session.getb(0.5, 0.5)[0], [0.1, 0.0], atol=1e-10)
        np.testing.assert_allclose(session.geth(0.5, 0.5)[0], [expected_h, 0.0], atol=1e-8)
