"""In-plane lamination stacking checked against Ampere's law."""
import numpy as np
import pytest

from xfemm import FemmSession


MU0 = 4e-7 * np.pi
CURRENT = 300.0
DEPTH = 0.1
RADII = (5, 10, 20)  # mm: wire, air gap, steel tube
JS, H0 = 1.8, 500.0  # steel: B = mu0 H + JS H / (H + H0)


def material(name, fill=1.0, h=()):
    curve = "".join(f"{MU0 * x + JS * x / (x + H0):.12g}\t{x:.12g}\n" for x in h)
    return (f'<BeginBlock>\n<BlockName> = "{name}"\n<Mu_x> = 1\n<Mu_y> = 1\n'
            f"<LamType> = 0\n<LamFill> = {fill}\n<BHPoints> = {len(h)}\n{curve}<EndBlock>\n")


def write_tube(path, fill):
    """Write a current-carrying wire on the axis of a laminated steel tube."""
    h = [0.0] + [2.0 * 1.12**n for n in range(110)]
    text = ("[Format] = 4.0\n[Frequency] = 0\n[Precision] = 1e-8\n[MinAngle] = 30\n"
            f"[Depth] = {1000 * DEPTH}\n[LengthUnits] = millimeters\n[ProblemType] = planar\n"
            "[Coordinates] = cartesian\n[PointProps] = 0\n[BdryProps] = 1\n"
            '<BeginBdry>\n<BdryName> = "outer"\n<BdryType> = 0\n<EndBdry>\n[BlockProps] = 2\n')
    text += material("air") + material("steel", fill, h)
    text += ('[CircuitProps] = 1\n<BeginCircuit>\n<CircuitName> = "wire"\n'
             f"<TotalAmps_re> = {CURRENT}\n<CircuitType> = 1\n<EndCircuit>\n")
    text += f"[NumPoints] = {2 * len(RADII)}\n"
    text += "".join(f"{x}\t0\t0\t0\n" for r in RADII for x in (r, -r))
    text += f"[NumSegments] = 0\n[NumArcSegments] = {2 * len(RADII)}\n"
    for i, r in enumerate(RADII):
        for a, b in ((2 * i, 2 * i + 1), (2 * i + 1, 2 * i)):
            text += f"{a}\t{b}\t180\t1\t{int(r == RADII[-1])}\t0\t0\t1\n"
    text += ("[NumHoles] = 0\n[NumBlockLabels] = 3\n"
             "0\t0\t1\t0.5\t1\t0\t0\t1\t0\n"
             "7.5\t0\t1\t0.5\t0\t0\t0\t1\t0\n"
             "15\t0\t2\t0.4\t0\t0\t0\t1\t0\n")
    path.write_text(text)


def steel_coenergy(fill, n=20000):
    """Integrate B dH over the tube, with B = fill * B_steel(H) + (1 - fill) * mu0 H."""
    inner, outer = (1e-3 * r for r in RADII[1:])
    dr = (outer - inner) / n
    r = inner + dr * (np.arange(n) + 0.5)
    h = CURRENT / (2 * np.pi * r)
    density = MU0 * h**2 / 2 + fill * JS * (h - H0 * np.log1p(h / H0))
    return DEPTH * np.sum(density * 2 * np.pi * r) * dr


@pytest.mark.parametrize("fill", [1.0, 0.95, 0.9])
def test_in_plane_lamination_fill_is_applied_once(tmp_path, fill):
    model = tmp_path / "tube.fem"
    write_tube(model, fill)
    with FemmSession(model) as session:
        session.solve()
        coenergy = session.blockintegral(17, 15, 0).real
        field = np.linalg.norm(session.geth(0, 15)[0].real)
        potential_current = session.blockintegral(0, 0, 0).real
        total = (session.totalfieldenergy() + session.totalfieldcoenergy()).real
    # Without magnets the integrals of A.J and H.B are equal in the discrete
    # solution on any mesh, provided H comes from the curve that was solved.
    np.testing.assert_allclose(total, potential_current, rtol=1e-6)
    np.testing.assert_allclose(coenergy, steel_coenergy(fill), rtol=2e-3)
    np.testing.assert_allclose(field, CURRENT / (2 * np.pi * 0.015), rtol=2e-2)
