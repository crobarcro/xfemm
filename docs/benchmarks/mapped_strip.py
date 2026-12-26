"""Mapped P1 strip controls. Run with one BLAS thread, NumPy and SciPy."""
import csv
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


# Dimensionless with unit depth and reluctivity. Match the machine radius ratio.
A, B = 28.25, 29.25


def turn(v):
    return np.stack((-v[..., 1], v[..., 0]), axis=-1)


def dot(u, v):
    return np.einsum("...i,...i->...", u, v)


def solve(n, layers, centre, angle, harmonic=False, grading=1.):
    """Rematch only whole angular pitches. Exact affine integration per half-cell."""
    step = 2*np.pi/n
    theta = np.arange(n)*step
    stator = theta + np.rint(angle/step)*step
    rotor = theta + angle
    inner = np.column_stack((A*np.cos(rotor), A*np.sin(rotor)))
    outer = np.column_stack((B*np.cos(stator), B*np.sin(stator)))
    u = np.linspace(0., 1., layers+1)[:, None, None]**grading
    x = (1-u)*(centre+inner) + u*outer
    a = np.arange(n*layers)
    b = a+n
    c = a+1-n*((a+1) % n == 0)
    d = c+n
    even = a % 2 == 0
    tri = np.vstack((np.column_stack((a, b, np.where(even, d, c))),
                     np.column_stack((np.where(even, a, c), np.where(even, d, b),
                                      np.where(even, c, d)))))
    points = x.reshape(-1, 2)[tri]
    edges = np.roll(points, -1, axis=1)-points
    twice = dot(turn(edges[:, 0]), edges[:, 1])
    if np.min(twice) <= 0:
        raise ValueError("folded strip")
    # grad N_i is the left normal of the opposite edge divided by twice area.
    grad = turn(np.roll(edges, -1, axis=1))/twice[:, None, None]
    k = np.einsum("tij,tkj,t->tik", grad, grad, .5*twice)
    size = n*(layers+1)
    matrix = coo_matrix((k.ravel(), (tri.repeat(3, axis=1).ravel(), np.tile(tri,(1,3)).ravel())),
                        shape=(size, size)).tocsr()
    field = np.zeros(size)
    field[:n] = np.cos(theta) if harmonic else 1.
    if harmonic:
        field[-n:] = np.cos(stator)
    free = slice(n, -n)
    field[free] = spsolve(matrix[free, free], -(matrix @ field)[free])
    g = np.einsum("ti,tij->tj", field[tri], grad)
    energy = .25*dot(g,g) @ twice
    # Differentiate at the stationary solution. Boundary values travel
    # with their nodes. Recover force and torque about the moving centre.
    stress = .5*dot(g,g)[:, None, None]*np.eye(2) - g[:, :, None]*g[:, None, :]
    nodal = -.5*twice[:, None, None]*np.einsum("tij,tkj->tki", stress, grad)
    body = np.repeat((1-u).ravel(), n)[tri]
    force = np.sum(body[:, :, None]*nodal, axis=(0,1))
    moment = np.sum(body*dot(nodal, turn(inner)[tri % n]))
    return energy, force, moment


def experiment():
    direction = np.array([.8, -.6])
    for ratio in (0., .45, .9, .95):
        alpha = np.arccosh((A*A+B*B-ratio**2)/(2*A*B))
        energy = np.pi/alpha
        pull = -np.pi*ratio/(A*B*np.sinh(alpha)*alpha**2)
        for n in (180, 360, 720, 1440):
            layers = 2*n//180
            for grade in (1., 1.5):
                centre = ratio*direction
                w, force, moment = solve(n, layers, centre, 0., grading=grade)
                yield dict(test="eccentric", offset=ratio, columns=n, layers=layers, grading=grade,
                           energy=w, energy_exact=energy, along=force@direction, along_exact=pull,
                           cross=force@turn(direction), torque=moment, torque_exact=0.)
    # Rotate nonconstant Dirichlet data by a nonintegral number of pitches.
    angle = np.deg2rad(17.13)
    length = np.log(B/A)
    for n in (180, 360, 720, 1440):
        layers = 2*n//180
        w, force, moment = solve(n, layers, np.zeros(2), angle, True)
        yield dict(test="rotation", offset=0., columns=n, layers=layers, grading=1.,
                   energy=w, energy_exact=np.pi*(np.cosh(length)-np.cos(angle))/np.sinh(length),
                   along=force[0], along_exact=0., cross=force[1],
                   torque=moment, torque_exact=-np.pi*np.sin(angle)/np.sinh(length))


def check():
    rows = list(experiment())
    for row in rows:
        if row["columns"] == 1440:
            for key in ("energy", "along", "torque"):
                np.testing.assert_allclose(row[key], row[key+"_exact"], atol=1.e-7, rtol=.005)
            assert abs(row["cross"]) < 1.e-7
    # Independent differences on the same mesh including oblique translation
    # and rotation, with no column switch in the perturbation interval.
    centre, angle = np.array([.76, -.57]), .003
    def run(c, phi):
        return solve(720, 8, c, phi, True)
    _, force, moment = run(centre, angle)
    for h in (2.e-6, 1.e-6):
        for direction in np.eye(2):
            value = (run(centre-h*direction, angle)[0]-run(centre+h*direction, angle)[0])/(2*h)
            np.testing.assert_allclose(value, force@direction, atol=1.e-5, rtol=1.e-6)
        value = (run(centre, angle-h)[0]-run(centre, angle+h)[0])/(2*h)
        np.testing.assert_allclose(value, moment, atol=1.e-5, rtol=1.e-6)
    with Path(__file__).with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    check()
