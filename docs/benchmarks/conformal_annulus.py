"""Research control for a circular eccentric annulus. No solver modifications."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline


def annulus(a, b, centre, inner, outer, samples=4096, fraction=.5, depth=1., nu=1.):
    """Prescribed physical traces. The outer origin is zero, centre is complex."""
    d = abs(centre)
    if not (0 < a and a+d < b and 0 < fraction < 1 and samples % 2 == 0):
        raise ValueError("expected disjoint circles, an interior contour and an even grid")
    scale = b*b-a*a+d*d
    beta = 2*centre.conjugate()/(scale+math.sqrt(((b-a)**2-d*d)*((b+a)**2-d*d)))
    p = b*b*beta.conjugate()
    ri = a/(1-(beta*centre).real)
    h = np.log(b/ri)
    unit = np.exp(2j*np.pi*np.arange(samples)/samples)

    def inverse(w):
        return (w+p)/(1+beta*w)

    def spectrum(f):
        c = np.fft.rfft(f, norm="forward")
        c[-1] = 0.  # collocation Nyquist has no independent sine partner
        return c

    lo = spectrum(inner(np.angle(inverse(ri*unit)-centre)))
    hi = spectrum(outer(np.angle(inverse(b*unit))))
    delta = (hi[0]-lo[0]).real
    n = np.arange(1, len(lo))
    x = n*h
    # Use a sum and difference basis to avoid loss of significance at small h.
    energy = delta*delta/h + np.sum(n*(np.abs(lo[1:]+hi[1:])**2*np.tanh(.5*x)
                                       + np.abs(hi[1:]-lo[1:])**2/np.tanh(.5*x)))
    energy *= np.pi*nu*depth

    # Derivatives in log radius and azimuth. All real exponential
    # arguments are nonpositive, even for a wide annulus and many modes.
    def weights(f):
        q = np.exp(-(1-f)*x)/(-np.expm1(-2*x))
        return -q*np.expm1(-2*f*x), q*(1+np.exp(-2*f*x))

    sl, cl = weights(1-fraction)
    sh, ch = weights(fraction)
    angular = 1j*n*(sl*lo[1:]+sh*hi[1:])
    radial = n*(ch*hi[1:]-cl*lo[1:])
    at = np.fft.irfft(np.r_[delta/h,radial], norm="forward")
    aq = np.fft.irfft(np.r_[0.,angular], norm="forward")
    w = ri*np.exp(h*fraction)*unit
    normal = w*(1-beta*p)/(1+beta*w)**2
    grad = (at+1j*aq)/normal.conjugate()
    # T n ds in complex notation. Physical B is -i times grad(A).
    t = -.5*depth*nu*grad**2*normal.conjugate()
    force = 2*np.pi*np.mean(t)
    moment = 2*np.pi*np.mean(((inverse(w)-centre).conjugate()*t).imag)
    return energy, force, moment


def analytical():
    a, b = 28.25, 29.25
    direction = .8-.6j
    for ratio in (0., .45, .9, .95):
        h = np.arccosh((a*a+b*b-ratio**2)/(2*a*b))
        w, f, t = annulus(a,b,ratio*direction,np.ones_like,np.zeros_like)
        np.testing.assert_allclose(w, np.pi/h, rtol=1.e-10)
        np.testing.assert_allclose(f, -np.pi*ratio*direction/(a*b*h*h*np.sinh(h)), atol=1.e-8)
        assert abs(t) < 1.e-8

    def test(c, phi, samples=4096, fraction=.5):
        return annulus(a,b,c,lambda q: np.cos(6*(q-phi)),lambda q: np.cos(6*q),
                       samples, fraction)

    phi = np.deg2rad(17.13)
    w, f, t = test(0j, phi)
    h = 6*np.log(b/a)
    np.testing.assert_allclose(w, 6*np.pi*(np.cosh(h)-np.cos(6*phi))/np.sinh(h))
    np.testing.assert_allclose(t, -36*np.pi*np.sin(6*phi)/np.sinh(h))
    assert abs(f) < 1.e-9
    c = .95*direction
    w, f, t = test(c,phi)
    for step in (2.e-6, 1.e-6):
        for u in (1.,1j):
            work = (test(c-u*step,phi)[0]-test(c+u*step,phi)[0])/(2*step)
            np.testing.assert_allclose(work, (f*u.conjugate()).real, rtol=1.e-7)
        work = (test(c,phi-step)[0]-test(c,phi+step)[0])/(2*step)
        np.testing.assert_allclose(work, t, rtol=1.e-7)
    for fraction in (.2, .8):
        np.testing.assert_allclose(test(c,phi,fraction=fraction), [w,f,t], rtol=1.e-10)
    for n in (64,128,256,512,1024,2048,4096):
        e, force, torque = test(c,phi,n)
        yield dict(case="sixth-harmonic", method="analytic", samples=n, fraction=.5,
                   energy=e, fx=force.real, fy=force.imag, torque=torque)


def from_file(path):
    rows = np.genfromtxt(path, delimiter=",", names=True)
    for method in ("linear", "cubic"):
        boundaries = []
        for side in (0,1):
            data = np.sort(rows[rows["side"] == side], order="angle")
            q = data["angle"]
            f = data["A"]
            if len(q) < 3 or not np.all(np.diff(q) > 0):
                raise ValueError("missing or repeated trace")
            xp = np.r_[q,q[0]+2*np.pi]
            fp = np.r_[f,f[0]]
            if method == "linear":
                trace = lambda theta, x=xp, y=fp: np.interp(theta,x[:-1],y[:-1],period=2*np.pi)
            else:
                trace = CubicSpline(xp,fp,bc_type="periodic")
            boundaries.append((data["radius"][0],data["cx"][0]+1j*data["cy"][0],trace))
        (a, ci, inner), (b, co, outer) = boundaries
        shaft = rows["dx"][0]+1j*rows["dy"][0]
        for samples in (16384,65536,262144):
            for fraction in (.25,.5,.75):
                energy, force, moment = annulus(a,b,ci-co,inner,outer,samples,fraction,
                                                rows["depth"][0],1./(4.e-7*np.pi))
                moment += ((ci-shaft).conjugate()*force).imag
                yield dict(case=path.stem, method=method, samples=samples, fraction=fraction,
                           energy=energy, fx=force.real, fy=force.imag, torque=moment)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("traces", nargs="*", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    values = list(analytical())
    for trace in args.traces:
        values.extend(from_file(trace))
    with args.out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream,values[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(values)
