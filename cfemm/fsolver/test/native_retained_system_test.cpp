#include "NativeRetainedSystem.h"
#include "linsolve/backend_factory.h"

#include <cmath>
#include <iostream>

namespace {

using namespace femm;

NativeLocalBlock tile(double load)
{
    return {1, {0, 1}, {{load, {{0, 2.}, {1, -1.}}}, {0., {{1, 2.}}}}};
}

void check(bool condition)
{
    if (!condition)
        throw std::runtime_error("incorrect retained system");
}

void close(double a, double b)
{
    check(std::abs(a - b) < 1.e-11);
}

NativeRetainedResult solve(NativeRetainedSystem &system)
{
    auto backend = create_backend<double>(default_backend_kind());
    check(bool(backend));
    auto result = system.solve(*backend, 1.e-13);
    check(result.residual < 1.e-11);
    return result;
}

void shared(bool swap)
{
    NativeRetainedSystem system(3, {2});
    system.addBlock(5, tile(swap ? 0. : 2.), {2});
    system.addBlock(9, tile(swap ? 2. : 0.), {2});
    const auto result = solve(system);
    check(result.fullRows == std::vector<int>{2} && result.upperEntries == 1);
    close(result.values.at(0), 1. / 3.);
}

void signedPair(bool anti)
{
    NativeRetainedSystem system(5, {3, 0, 2});
    system.addBlock(5, tile(2.), {3});
    system.addBlock(9, tile(0.), {0});
    // Global element touching the prescribed node. A second coupling
    // joins the two signed endpoints directly. Add a canonical point load.
    system.add(2, 2, 1.);
    system.add(3, 2, -1.);
    system.add(3, 3, 1.);
    system.add(0, 0, .25);
    system.add(3, 3, .25);
    system.add(3, 0, -.25);
    system.addLoad(0, 1.);
    system.prescribe(2, 2.);
    system.prescribe(2, 2.);
    system.constrain(3, 0, anti);
    const auto result = solve(system);
    check(result.fullRows == std::vector<int>({0, 2, 3}));
    // Substitute x0 = sign*x3 in the original five equations. Summing
    // the two free equations with this sign gives (4.5 - sign/2)x3 = 3 + sign.
    close(result.values.at(0), anti ? -.4 : 1.);
    close(result.values.at(1), 2.);
    close(result.values.at(2), anti ? .4 : 1.);
}

template<class F>
void reject(F operation)
{
    try {
        operation();
    } catch (const std::invalid_argument &) {
        return;
    }
    throw std::runtime_error("invalid retained assembly accepted");
}

} // namespace

int main()
{
    try {
        shared(false);
        shared(true);
        signedPair(false);
        signedPair(true);
        NativeRetainedSystem anchor(2, {1});
        auto floating = tile(0.);
        floating.rows[0].upper[0].second = floating.rows[1].upper[0].second = 1.;
        anchor.addBlock(3, floating, {1});
        anchor.prescribe(1, 3.);
        close(solve(anchor).values.at(0), 3.);
        reject([] { NativeRetainedSystem bad(2, {1, 1}); });
        reject([&] { anchor.add(0, 1, 2.); });
        reject([&] { anchor.constrain(1, 0, false); });
        reject([&] { anchor.prescribe(1, 4.); });
        reject([&] { anchor.addBlock(4, tile(0.), {}); });
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
