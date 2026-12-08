#include "linsolve/PetscLinearSystemBackend.h"

#include <petscsys.h>
#include <cstdio>

namespace {

constexpr int n = 2048;

bool check_case(int bandwidth, bool antiperiodic)
{
    PetscLogDouble before = 0;
    PetscLogDouble after = 0;

    femm::PetscLinearSystemBackend<double> matrix;
    if (PetscMallocGetCurrentUsage(&before) || !matrix.create(n, bandwidth) ||
        PetscMallocGetCurrentUsage(&after))
        return false;

    // Track PETSc allocations, not platform-specific process RSS. A dense
    // band here costs tens of MiB; this allowance also covers solver setup.
    const auto bytes = after - before;
    if (bytes <= 0 || bytes > 4 * 1024 * 1024)
    {
        std::fprintf(stderr, "Unexpected PETSc setup allocation: %.0f bytes\n", bytes);
        return false;
    }

    const int end = n - 1;
    for (int i = 0; i < n; ++i) matrix.put(4.0, i, i);
    for (int i = 1; i <= 32; ++i) matrix.put(2.0, 0, i);
    matrix.put(6.0, end, end - 1);
    matrix.put(0.5, 0, end);
    if (matrix.get(end, 0) != 0.5 || matrix.get(32, 0) != 2.0)
        return false;

    // Both ends have different neighbours. The row union introduces further
    // entries after final assembly, including into the reflected columns.
    matrix.constrain_periodic(0, end, antiperiodic);
    const double sign = antiperiodic ? -1.0 : 1.0;
    return matrix.get(0, 32) == 1.0 &&
           matrix.get(32, end) == sign &&
           matrix.get(0, end - 1) == sign * 3.0 &&
           matrix.get(end - 1, end) == 3.0;
}

} // namespace

int main(int argc, char **argv)
{
    if (PetscInitialize(&argc, &argv, nullptr, nullptr)) return 1;
    // Exercise both a maximal span and the absence of a bandwidth hint.
    const bool ok = check_case(n - 1, false) && check_case(0, true);
    if (!ok) std::fprintf(stderr, "PETSc sparse allocation regression failed\n");
    const auto finalizeError = PetscFinalize();
    return ok && !finalizeError ? 0 : 1;
}
