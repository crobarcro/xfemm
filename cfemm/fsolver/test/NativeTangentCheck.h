#ifndef XFEMM_TEST_NATIVE_TANGENT_CHECK_H
#define XFEMM_TEST_NATIVE_TANGENT_CHECK_H

#include "fsolver.h"
#include "femmconstants.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace xfemm_test {

struct TangentCheck {
    double fluxDensity, relativeMu, incrementalMu;
    double muError = 0., matrixError = 0., loadError = 0.;
};

// Independent isotropic P1 assembly in metres. Differentiate H(|B|) B/|B|
// in the direction of B and transverse to it. No native stiffness, batch,
// GetBHProps, or numerical solution of a second Newton trajectory is used.
// Fixtures have no mixed boundary or magnet source on the steel triangles.
// source is the integrated current contribution at each corner.
inline TangentCheck checkTangent(const femm::mesh::LogicalMeshView &view,
                                 const femm::NativeTangentSample &sample,
                                 const femm::CMMaterialProp &law, double source = 0.)
{
    const auto nodes = view.elementNodes(sample.element);
    double x[3], y[3], u[3];
    view.elementCoordinates(sample.element, x, y);
    for (int j = 0; j < 3; ++j)
        u[j] = sample.field[sample.permutation.empty() ? nodes[j] : sample.permutation.at(nodes[j])];

    const double dx1 = x[1]-x[0], dx2 = x[2]-x[0], dy1 = y[1]-y[0], dy2 = y[2]-y[0];
    const double det = dx1*dy2 - dx2*dy1;
    if (!(det > 0.))
        throw std::runtime_error("invalid tangent reference triangle");
    const double gx[] = {(dy1-dy2)/det, dy2/det, -dy1/det};
    const double gy[] = {(dx2-dx1)/det, -dx2/det, dx1/det};
    const double ux = gx[1]*(u[1]-u[0]) + gx[2]*(u[2]-u[0]);
    const double uy = gy[1]*(u[1]-u[0]) + gy[2]*(u[2]-u[0]);
    // Rotation from grad(A) to B preserves lengths and dot products.
    const double norm = std::hypot(ux, uy);
    const double B = 100.*muo*norm;
    const double parallel = law.GetdHdB(B).Re();
    const double transverse = B ? law.GetH(B)/B : parallel;
    if (!(parallel > 0. && transverse > 0.))
        throw std::runtime_error("non-positive steel reluctivity");
    TangentCheck result{B, 1./(muo*transverse), 1./(muo*parallel)};
    const auto error = [](double value, double expected) {
        const double scaled = std::abs(value-expected)/(1.+std::abs(expected));
        if (!std::isfinite(scaled))
            throw std::runtime_error("non-finite tangent comparison");
        return scaled;
    };
    result.muError = error(sample.relativeMu, result.relativeMu);
    const double weight = .5*det*muo;
    const double delta = parallel - transverse;
    double projection[3];
    for (int j = 0; j < 3; ++j)
        projection[j] = norm ? (gx[j]*ux + gy[j]*uy)/norm : 0.;
    int index = 0;
    for (int j = 0; j < 3; ++j) {
        const double load = source + weight*delta*projection[j]*norm;
        result.loadError = std::max(result.loadError, error(sample.rhs[j], load));
        for (int k = j; k < 3; ++k) {
            const double tangent = weight*(transverse*(gx[j]*gx[k] + gy[j]*gy[k])
                                          + delta*projection[j]*projection[k]);
            result.matrixError = std::max(result.matrixError, error(sample.upper[index++], tangent));
        }
    }
    return result;
}

} // namespace xfemm_test
#endif
