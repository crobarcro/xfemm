#include "linsolve/LegacyLinearSystemBackend.h"

#include <iostream>

int main()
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
