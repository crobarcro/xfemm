"""In-plane laminated steel around a wire, checked against Ampere's law."""
import numpy as np
import pytest

from xfemm import FemmSession


MU0 = 4e-7 * np.pi
CURRENT = 300.0  # A
DEPTH = 0.1  # m
RADII = (5, 10, 20, 30)  # wire, tube inner, tube outer, A = 0 boundary, in mm


def material(name, current_density=0.0, fill=1.0, curve=()):
    points = "".join(f"{b:.17g}\t{h:.17g}\n" for b, h in curve)
    return f"""  <BeginBlock>
    <BlockName> = "{name}"
    <Mu_x> = 1
    <Mu_y> = 1
    <J_re> = {current_density:.17g}
    <LamType> = 0
    <LamFill> = {fill}
    <BHPoints> = {len(curve)}
{points}  <EndBlock>
"""


def tube_model(fill):
    h = np.concatenate([[0], 2 * 1.12 ** np.arange(110)])
    curve = list(zip(MU0 * h + 1.8 * h / (h + 500), h))
    nodes = "".join(f"{x}\t0\t0\t0\n" for r in RADII for x in (r, -r))
    arcs = "".join(f"{a}\t{b}\t180\t1\t{int(r == RADII[-1])}\t0\t0\n"
                   for i, r in enumerate(RADII)
                   for a, b in ((2 * i, 2 * i + 1), (2 * i + 1, 2 * i)))
    return f"""[Format] = 4.0
[Frequency] = 0
[Precision] = 1e-08
[MinAngle] = 30
[Depth] = {DEPTH * 1000}
[LengthUnits] = millimeters
[ProblemType] = planar
[Coordinates] = cartesian
[PointProps] = 0
[BdryProps] = 1
  <BeginBdry>
    <BdryName> = "A0"
    <BdryType> = 0
  <EndBdry>
[BlockProps] = 3
{material("Air")}{material("Wire", CURRENT / (np.pi * RADII[0] ** 2))}\
{material("Steel", fill=fill, curve=curve)}[CircuitProps] = 0
[NumPoints] = {2 * len(RADII)}
{nodes}[NumSegments] = 0
[NumArcSegments] = {2 * len(RADII)}
{arcs}[NumHoles] = 0
[NumBlockLabels] = 4
0	0	2	1	0	0	0	1	0
0	7.5	1	1	0	0	0	1	0
0	15	3	1	0	0	0	1	0
0	25	1	1	0	0	0	1	0
"""


@pytest.mark.parametrize("fill", [1.0, 0.95, 0.9])
def test_field_and_energy_of_laminated_tube(tmp_path, fill):
    # H = I / (2 pi r) whatever the steel. The stacking only scales its
    # magnetisation 1.8 H / (H + 500) by the fill factor.
    model = tmp_path / "tube.fem"
    model.write_text(tube_model(fill))

    r = np.linspace(RADII[1], RADII[2], 2001) * 1e-3
    h = CURRENT / (2 * np.pi * r)
    b = MU0 * h + fill * 1.8 * h / (h + 500)
    coenergy = MU0 * h**2 / 2 + fill * 1.8 * (h - 500 * np.log1p(h / 500))

    def integrate(density):
        ring = 2 * np.pi * r * DEPTH * density
        return np.sum((ring[1:] + ring[:-1]) / 2 * np.diff(r))

    with FemmSession(model) as session:
        session.solve()
        hx, hy = np.abs(session.geth(0, 15)).ravel()
        np.testing.assert_allclose(np.hypot(hx, hy), CURRENT / (2 * np.pi * 0.015), rtol=0.03)
        np.testing.assert_allclose(session.blockintegral(17, 0, 15).real,
                                   integrate(coenergy), rtol=1e-3)
        np.testing.assert_allclose(session.blockintegral(2, 0, 15).real,
                                   integrate(b * h - coenergy), rtol=1e-3)
