// PETSc caches Vec norms. Reusing storage must not reuse the previous RHS norm.
#include "linsolve/PetscLinearSystemBackend.h"
#include <petscsys.h>
#include <cmath>
#include <cstdio>

namespace {
bool checkScaling()
{
    femm::PetscLinearSystemBackend<double> system;
    if (!system.create(2, 1)) return false;
    system.put(1., 0, 0);
    system.put(2., 1, 1);
    // One CG step from zero on diag(1,2) with b=(s,s) leaves (s/3,-s/3).
    femm::SolveOptions options;
    options.tolerance = .5;
    for (double scale : {1., 8., .125}) {
        system.rhs()[0] = system.rhs()[1] = scale;
        const auto report = system.solve(options);
        if (!report.converged || report.iterations != 1 ||
            !(std::abs(report.relative_residual - 1./3.) < 1.e-12)) {
            std::fprintf(stderr, "RHS scale %g, iterations %d, relative residual %.17g\n",
                         scale, report.iterations, report.relative_residual);
            return false;
        }
    }
    return true;
}
}

int main(int argc, char **argv)
{
    if (PetscInitialize(&argc, &argv, nullptr, nullptr)) return 1;
    const bool ok = checkScaling();
    return PetscFinalize() || !ok;
}
