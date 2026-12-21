#pragma once

#include "fpproc.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace xfemm_test {
struct FullRingTraction {
    double fx = 0., fy = 0., torque = 0.;
};

// Integrate T*n in Cartesian axes on the full air circle. Sampling the
// reconstructed AGE field evaluates the same stress as the harmonic API,
// but does not use any of that API's force/torque formulas.
inline FullRingTraction integrateFullRingTraction(FPProc &post, const std::string &gap,
                                         double radius, int samples, bool inAge)
{
    using namespace femm;
    const auto check = [](bool ok, const char *message) {
        if (!ok) throw std::runtime_error(message);
    };
    constexpr double pi = 3.14159265358979323846;
    constexpr double mu0 = 4. * pi * 1e-7;
    const double factor = 2. * pi * radius * post.Depth / (mu0 * samples);
    FullRingTraction force;
    for (int j = 0; j < samples; ++j) {
        const auto degrees = (j + .5) * 360. / samples;
        const double angle = degrees * pi / 180.;
        const double c = std::cos(angle), s = std::sin(angle);
        double br, bt;
        if (inAge) {
            CComplex radial, tangent;
            check(post.getAGEflux(gap, degrees, radial, tangent) == FPProcError::NoError,
                  "AGE force quadrature has no field");
            br = radial.re;
            bt = tangent.re;
        } else {
            CMPointVals point;
            check(post.GetPointValues(radius * c, radius * s, point),
                  "force diagnostic contour is outside the mesh");
            br = c * point.B1.re + s * point.B2.re;
            bt = c * point.B2.re - s * point.B1.re;
        }
        const double normal = (br * br - bt * bt) / 2.;
        const double tangent = br * bt;
        force.fx += factor * (normal * c - tangent * s);
        force.fy += factor * (normal * s + tangent * c);
        force.torque += factor * radius * tangent;
    }
    return force;
}

} // namespace xfemm_test
