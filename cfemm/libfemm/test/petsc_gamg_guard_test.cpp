// Exercise the real backend and read back the interval PETSc actually used.
#include "linsolve/PetscLinearSystemBackend.h"
#include <petscsys.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>

#if PETSC_VERSION_GE(3,22,0)
namespace {
using System = femm::PetscLinearSystemBackend<double>;
constexpr int n = 384;
constexpr const char *view = "gamg-guard-test.txt";

// A symmetric circulant with diagonal 1 and two neighbours on each
// side. For c = 0.4 its spectrum is in [0.1, 2.6] and the bound is tight.
bool check(System &system, double c, double expected, bool automatic = false)
{
    system.wipe();
    for (int i = 0; i < n; ++i) {
        system.put(1., i, i);
        system.put(c, i, (i+1)%n);
        system.put(c, i, (i+2)%n);
        system.rhs()[i] = i%11 - 5;
    }
    femm::SolveOptions options;
    options.tolerance = 1.e-12;
    if (!system.solve(options).converged) return false;
    for (int i = 0; i < n; ++i) {
        const auto &x = system.solution();
        const double b = x[i]+c*(x[(i+n-2)%n]+x[(i+n-1)%n]+x[(i+1)%n]+x[(i+2)%n]);
        if (!(std::abs(b-system.rhs()[i]) < 1.e-8)) return false;
    }

    // PETSc lists levels from coarse to fine. The last range is the finest.
    std::ifstream input(view);
    std::string line;
    double lo = 0., hi = 0.;
    while (std::getline(input, line))
        std::sscanf(line.c_str(), " eigenvalue targets used: min %lf, max %lf", &lo, &hi);
    const bool match = std::abs(hi-expected) < 1.e-5 && std::abs(lo-expected/11.) < 1.e-5;
    if (!(lo > 0. && hi > lo) || match == automatic ||
        (automatic && std::abs(hi-1.8) < 1.e-5)) {
        std::fprintf(stderr, "Unexpected Chebyshev interval [%g, %g], expected %s%g\n",
                     lo, hi, automatic ? "automatic, not " : "", expected);
        return false;
    }
    return true;
}

bool run()
{
    if (PetscOptionsSetValue(nullptr, "-ksp_view", "ascii:gamg-guard-test.txt")) return false;
    System system;
    if (!system.enableReusableMultigrid() || !system.create(n, 0)) return false;
    if (!check(system, .4, 2.6) || !check(system, .2, 1.8)) return false;
    if (PetscOptionsSetValue(nullptr, "-xfemm_gamg_guard", "false") ||
        !check(system, .4, 2.6, true)) return false;
    if (PetscOptionsClearValue(nullptr, "-xfemm_gamg_guard") ||
        !check(system, .4, 2.6)) return false;
    if (!system.create(n, 0) || !check(system, .2, 1.8, true)) return false;
    if (!check(system, .4, 2.6)) return false;
    if (PetscOptionsSetValue(nullptr, "-mg_levels_ksp_chebyshev_eigenvalues", "0.25,2.75") ||
        !check(system, .4, 2.75)) return false;
    if (PetscOptionsClearValue(nullptr, "-mg_levels_ksp_chebyshev_eigenvalues") ||
        PetscOptionsSetValue(nullptr, "-pc_type", "gamg")) return false;
    // Explicit GAMG without interpolation reuse also uses the guard.
    System ordinary;
    if (!ordinary.create(n, 0) || !check(ordinary, .4, 2.6)) return false;
    if (PetscOptionsSetValue(nullptr, "-pc_gamg_esteig_ksp_max_it", "30") ||
        !check(ordinary, .4, 2.6, true)) return false;
    return true;
}
}
#endif

int main(int argc, char **argv)
{
#if PETSC_VERSION_GE(3,22,0)
    if (PetscInitialize(&argc, &argv, nullptr, nullptr)) return 1;
    const bool ok = run();
    std::remove(view);
    return PetscFinalize() || !ok;
#else
    (void)argc;
    (void)argv;
    return 77;
#endif
}
