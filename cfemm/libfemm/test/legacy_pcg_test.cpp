#include "linsolve/LegacyLinearSystemBackend.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool selectStorage(const char *storage)
{
#ifdef _WIN32
    return _putenv_s("XFEMM_LEGACY_PCG_STORAGE", storage ? storage : "") == 0;
#else
    if (!storage)
        return unsetenv("XFEMM_LEGACY_PCG_STORAGE") == 0;
    return setenv("XFEMM_LEGACY_PCG_STORAGE", storage, 1) == 0;
#endif
}

bool checkPacking()
{
    CBigLinProb system;
    if (!system.Create(2, 0))
        return false;
    system.Precision = 1.e-12;
    system.Put(2., 0, 0);
    system.Put(-1., 0, 1);
    system.Put(2., 1, 1);
    const char *modes[] = {nullptr, "packed", "linked"};
    for (const char *mode : modes) {
        if (!selectStorage(mode))
            return false;
        const bool expectPacked = !mode || std::string(mode) == "packed";
        system.b[0] = system.b[1] = 1.;
        if (!system.PCGSolve(0) || system.usedPackedRows() != expectPacked)
            return false;
        system.V[0] = system.V[1] = 1.;
        if (!system.PCGSolve(1) || system.usedPackedRows())
            return false;
        system.b[0] = system.b[1] = 0.;
        if (!system.PCGSolve(1) || system.usedPackedRows())
            return false;
    }
    return true;
}

// Compare the native segment operation to the scalar Dirichlet oracle,
// including the order of shifts on shared neighbours and overlapping rows.
bool checkPrescriptions(int band, bool anti)
{
    constexpr int n = 19;
    femm::LegacyLinearSystemBackend<double> scalar, batch;
    if (!scalar.create(n, band, n) || !batch.create(n, band, n))
        return false;
    const auto equal = [&] {
        for (int i = 0; i < n; ++i) {
            if (scalar.rhs()[i] != batch.rhs()[i])
                return false;
            for (int j = 0; j < n; ++j)
                if (scalar.get(i, j, 0) != batch.get(i, j, 0))
                    return false;
        }
        return true;
    };
    for (int step = 0; step < 2; ++step) {
        for (auto *system : {&scalar, &batch}) {
            system->wipe();
            for (int i = 0; i < n; ++i) {
                system->rhs()[i] = .1 * i - .7;
                system->put(20. + i, i, i, 0);
                for (int span : {1, 2, 5, 6, 18})
                    if (i + span < n)
                        system->put(-.1 * (i + 1), i, i + span, 0);
            }
            system->put(0., 0, 2, 0);
            if (step)
                system->put(.75, 4, 7, 0); // new incoming entry after wipe
            system->set_value(6, .75); // point value before segment endpoints
        }
        batch.set_values({});
        const std::vector<std::pair<int, double>> values = {
            {7, 1.25}, {6, -.5}, {0, 3.}, {7, -4.}, {18, 0.}, {13, .3}, {13, .3}};
        for (const auto &v : values)
            scalar.set_value(v.first, v.second);
        batch.set_values(values);
        if (!equal() || batch.rhs()[7] != -4. * 27. || batch.get(7, 7, 0) != 27.)
            return false;
        scalar.constrain_periodic(4, 16, anti);
        batch.constrain_periodic(4, 16, anti);
        if (!equal())
            return false;
        scalar.set_value(16, .875);
        batch.set_values({{16, .875}});
        if (!equal())
            return false;
    }
    return true;
}

bool compareStorage()
{
    CBigLinProb system;
    constexpr int n = 127;
    if (!system.Create(n, 0))
        return false;
    system.Precision = 1.e-12;
    system.Lambda = 1.27;
    std::vector<double> exact(n), seed(n), reference(n);
    for (int i = 0; i < n; ++i) {
        exact[i] = std::sin(0.2 * i);
        seed[i] = 0.5 * exact[i];
        if (i + 17 < n)
            system.Put(-0.5, i + 17, i);
        if (i + 1 < n)
            system.Put(-1., i, i + 1);
        system.Put(4., i, i);
    }
    const auto compare = [&](int warm, int limit, bool expected) {
        system.MultA(exact.data(), system.b);
        int steps = 0, packedSteps = 0;
        std::copy(seed.begin(), seed.end(), system.V);
        if (!selectStorage("linked") || system.PCGSolve(warm, limit, &steps) != expected)
            return false;
        std::copy(system.V, system.V + n, reference.begin());
        std::copy(seed.begin(), seed.end(), system.V);
        if (!selectStorage("packed") || system.PCGSolve(warm, limit, &packedSteps) != expected ||
            steps != packedSteps)
            return false;
        for (int i = 0; i < n; ++i) {
            if (!(std::abs(system.V[i] - reference[i]) < 1.e-13) ||
                (expected && !(std::abs(system.V[i] - exact[i]) < 1.e-10)))
                return false;
        }
        return true;
    };
    if (!compare(0, 0, true) || !compare(1, 1, false))
        return false;

    // Reassemble on the same object, including a new edge and a stored zero.
    system.Put(7., 12, 12);
    system.Put(0., 9, 10);
    system.AddTo(0.75, 3, n - 1);
    if (!compare(1, 0, true))
        return false;
    for (int i = 0; i < n; ++i)
        for (CEntry *entry = system.M[i]; entry; entry = entry->next)
            entry->x = -entry->x;
    return compare(1, 0, true);
}

} // namespace


int checkSeeds()
{
    femm::LegacyLinearSystemBackend<double> system;
    if (!system.create(1, 0, 1))
        return 1;
    system.put(2., 0, 0, 0);
    system.set_precision(1e-8);
    femm::SolveOptions options;
    options.warm_start = true;
    const auto check = [&](double rhs, double seed, double expected, int steps) {
        system.rhs()[0] = rhs;
        system.solution()[0] = seed;
        const auto result = system.solve(options);
        if (result.converged && result.iterations == steps && system.solution()[0] == expected)
            return true;
        std::cerr << "rhs=" << rhs << " seed=" << seed << " got x=" << system.solution()[0]
                  << " steps=" << result.iterations << " converged=" << result.converged << '\n';
        return false;
    };

    if (!check(2., 1., 1., 0) || !check(0., 1., 0., 0) ||
        !check(2., 1. + 1e-10, 1. + 1e-10, 0) || !check(2., 0.75, 1., 1))
        return 1;

    // The FEMM weighted-stress mask uses a negative-definite operator.
    system.put(-2., 0, 0, 0);
    return check(-2., 0., 1., 1) && check(-2., 1., 1., 0) ? 0 : 1;
}

int main()
{
    for (int band : {0, 1, 5, 19})
        if (!checkPrescriptions(band, false) || !checkPrescriptions(band, true)) {
            std::cerr << "Ordered prescribed values differ at bandwidth " << band << '\n';
            return 1;
        }
    if (!selectStorage("linked") || checkSeeds() || !selectStorage("packed") || checkSeeds())
        return 1;
    if (!checkPacking() || !compareStorage()) {
        std::cerr << "Legacy PCG storage comparison failed\n";
        return 1;
    }
    return 0;
}
