#include "NativeRetainedSystem.h"
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
#include "NativeTraceCholesky.h"
#endif
#include "mesh/ElementPartition.h"
#include "linsolve/backend_factory.h"

#include <cmath>
#include <iostream>
#include <limits>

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

NativeRetainedResult solve(NativeRetainedSystem &system, std::vector<double> &x, int dimension,
                           trace::Direct *direct = nullptr)
{
    auto backend = create_backend<double>(default_backend_kind());
    check(bool(backend));
    auto field = create_backend<double>(default_backend_kind());
    check(field && field->create(dimension, 0));
    auto result = system.solve(*backend, 1.e-13, field.get(), nullptr, direct);
    check(result.direct.factors == (direct ? 1u : 0u));
    x.assign(field->solution().begin(), field->solution().end());
    check(result.recovered && result.residual < 1.e-11);
    return result;
}

void shared(bool swap, NativeRecovery policy)
{
    NativeRetainedSystem system(3, {2}, policy);
    system.addBlock(5, tile(swap ? 0. : 2.), {2}, {0});
    system.addBlock(9, tile(swap ? 2. : 0.), {2}, {1});
    std::vector<double> x;
    const auto result = solve(system, x, 3);
    check(result.recoveryPayloadBytes > 0);
    close(x[swap ? 1 : 0], 7. / 6.);
    close(x[swap ? 0 : 1], 1. / 6.);
    close(x[2], 1. / 3.);
    check(result.fullRows == std::vector<int>{2} && result.upperEntries == 1);
    close(result.values.at(0), 1. / 3.);
}

void signedPair(bool anti, NativeRecovery policy, trace::Direct *direct = nullptr)
{
    NativeRetainedSystem system(5, {3, 0, 2}, policy);
    system.addBlock(5, tile(2.), {3}, {4});
    system.addBlock(9, tile(0.), {0}, {1});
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
    std::vector<double> x;
    const auto result = solve(system, x, 5, direct);
    close(x[4], anti ? 1.2 : 1.5);
    close(x[1], anti ? -.2 : .5);
    close(x[2], 2.);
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

// An identity preconditioner is deliberately poor for the new coupled
// tangent. Applying it directly would return b instead of (1,2,-1).
void poorLaggedFactors()
{
    auto field = create_backend<double>(default_backend_kind());
    check(field && field->create(3, 0));
    for (int i = 0; i < 3; ++i)
        field->put(1., i, i);
    NativeLaggedNewton lagged(*field, {1, mesh::ElementPartition::Global, 2});
    field->put(4096., 0, 0);
    field->put(-2., 0, 1);
    field->put(3., 1, 1);
    field->put(-1., 1, 2);
    field->put(2., 2, 2);
    auto &b = field->rhs();
    b[0] = 4092.;
    b[1] = 5.;
    b[2] = -4.;
    auto &x = field->solution();
    std::fill(x.begin(), x.end(), 7.);
    try {
        lagged.solve(*field, 1.e-13, nullptr, 1);
        check(false);
    } catch (const std::runtime_error &e) {
        check(std::string(e.what()).find("iteration limit") != std::string::npos);
    }
    for (double v : x)
        close(v, 7.);
    const auto report = lagged.solve(*field, 1.e-13);
    check(report.iterations >= 3 && report.residual < 1.e-12);
    close(x[0], 1.);
    close(x[1], 2.);
    close(x[2], -1.);
    int discarded = 0;
    const std::vector<std::size_t> owners{1, mesh::ElementPartition::Global, 2};
    const auto refreshed = lagged.solveNext(*field, 1.e-13, owners, discarded, 1);
    check(discarded == 1 && refreshed.iterations == 2 && refreshed.implicit.applications == 3);
    check(refreshed.implicit.preconditionerSolves == 2 && refreshed.implicit.localSolves == 8);
    close(x[0], 1.);
    close(x[1], 2.);
    close(x[2], -1.);
    check(lagged.solveNext(*field, 1.e-13, owners, discarded).iterations == 1 && discarded == 0);
    const std::vector<double> exact{1., 2., -1.};
    check(lagged.solve(*field, 1.e-13, &exact).iterations == 0);
    std::fill(b.begin(), b.end(), 0.);
    check(lagged.solve(*field, 1.e-13, &exact).iterations == 0);
    for (double v : x)
        close(v, 0.);
    field->put(-4096., 0, 0);
    b[0] = 1.;
    try {
        lagged.solve(*field, 1.e-13);
        check(false);
    } catch (const std::runtime_error &e) {
        check(std::string(e.what()).find("non-SPD") != std::string::npos);
    }
}

// Two cubic interior laws, one shared trace t and a prescribed d=1.25.
// F = (2a+a^3-t-d-.75, 4t-a-b-4, 3b+b^3-t+5, 2(d-1.25)).
// After imposing d the exact root is (1,1,-1,1.25).
void analyticalNewton()
{
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
    femm::trace::Direct amd;
#endif
    NativeSymbolicCache cache, serialPatterns;
    const auto global = mesh::ElementPartition::Global;
    std::unique_ptr<NativeLaggedNewton> lagged;
    std::vector<double> u{.5, -.25, .25, 0.};
    for (int step = 0; step < 10; ++step) {
        const double a = u[0], b = u[2];
        const double aa = 2. + 3.*a*a, bb = 3. + 3.*b*b;
        const double fa = .75 + 2.*a*a*a, fb = -5. + 2.*b*b*b;
        const double t = (4. + (fa + 1.25)/aa + fb/bb) / (4. - 1./aa - 1./bb);
        const std::vector<double> expected{(fa + 1.25 + t)/aa, t, (fb + t)/bb, 1.25};
        auto next = u;
        for (bool correction : {false, true}) {
            auto field = create_backend<double>(default_backend_kind());
            auto trace = create_backend<double>(default_backend_kind());
            check(field && trace && field->create(4, 0));
            field->set_precision(1.e-13);
            field->put(aa, 0, 0);
            field->put(-1., 0, 1);
            field->put(-1., 0, 3);
            field->put(4., 1, 1);
            field->put(-1., 1, 2);
            field->put(bb, 2, 2);
            field->put(2., 3, 3);
            auto &rhs = field->rhs();
            rhs[0] = fa;
            rhs[1] = 4.;
            rhs[2] = fb;
            field->set_value(3, 1.25);
            if (correction) {
                // Include the prescribed increment on the first iteration.
                field->for_each_matrix_entry([&](int i, int j, double value) {
                    rhs[i] -= value * u[j];
                    if (i != j)
                        rhs[j] -= value * u[i];
                });
                close(rhs[3], 2.*(1.25 - u[3]));
            }
            auto &x = field->solution();
            if (!lagged)
                lagged = std::make_unique<NativeLaggedNewton>(*field, std::vector<std::size_t>{7, global, 9, global});
            const auto pcg = lagged->solve(*field, 1.e-13, correction ? nullptr : &u);
            check(pcg.residual < 1.e-11 && pcg.implicit.preconditionerSolves == std::size_t(pcg.iterations));
            for (int j = 0; j < 4; ++j)
                close(x[j], expected[j] - (correction ? u[j] : 0.));
            const auto result = NativeRetainedSystem::solveNewtonStep(
                *field, *trace, {7, global, 9, global}, 1.e-13, &serialPatterns);
            const auto &t = result.reuse.phases;
            // Extraction precedes the existing local clock. These other
            // intervals are disjoint subsets of it, even on symbolic hits.
            check(t.extraction >= 0. && t.forwardEntries == 0 && t.gram == 0.);
            check(t.insertion + t.staging + t.load + t.panel + t.update +
                  result.reuse.factorSeconds <= result.schurSeconds + 1.e-10);
            check(result.recovered && result.reuse.factorBuilds == 2 &&
                  !result.reuse.factorHits && result.residual < 1.e-11);
            std::vector<double> recovered(x.begin(), x.end());
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
            auto direct = create_backend<double>(default_backend_kind());
            const auto chol = NativeRetainedSystem::solveNewtonStep(
                *field, *direct, {7, global, 9, global}, 1.e-13, nullptr, nullptr, nullptr, false, &amd);
            check(chol.recovered && chol.direct.factors == 1 && !chol.iterations &&
                  chol.direct.analyses == (step == 0 && !correction ? 1u : 0u) &&
                  chol.direct.slots && chol.residual < 1.e-11 && chol.interiorResidual < 1.e-11);
            for (int j = 0; j < 4; ++j) {
                close(x[j], expected[j] - (correction ? u[j] : 0.));
                close(x[j], recovered[j]);
            }
#endif
            auto paired = create_backend<double>(default_backend_kind());
            const auto parallel = NativeRetainedSystem::solveNewtonStep(
                *field, *paired, {7, global, 9, global}, 1.e-13, &cache, nullptr, nullptr, true);
            check(parallel.recovered && parallel.reuse.workers.pairs == 1 &&
                  parallel.reuse.symbolicHits == (step || correction ? 2u : 0u) &&
                  parallel.reuse.factorBuilds == 2 && parallel.values == result.values &&
                  std::equal(recovered.begin(), recovered.end(), x.begin()));
            for (int i = 0; i < 2; ++i) {
                check(trace->rhs()[i] == paired->rhs()[i]);
                for (int j = i; j < 2; ++j)
                    check(trace->get(i, j) == paired->get(i, j));
            }
            check(field->solve({}).converged);
            for (int j = 0; j < 4; ++j) {
                close(recovered[j], x[j]);
                close(recovered[j], expected[j] - (correction ? u[j] : 0.));
                const double raw = recovered[j] + (correction ? u[j] : 0.);
                const double relaxed = step < 2 ? .5*(raw + u[j]) : raw;
                if (correction)
                    close(relaxed, next[j]);
                else
                    next[j] = relaxed;
            }
        }
        u = next;
    }
    close(u[0], 1.);
    close(u[1], 1.);
    close(u[2], -1.);
    close(u[3], 1.25);
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
    // An indefinite trace must fail even if an iterative solve might return
    // a zero vector for this load. Never substitute PCG or a diagonal shift.
    NativeRetainedSystem indefinite(2, {0, 1});
    indefinite.add(0, 0, 1.);
    indefinite.add(1, 1, -1.);
    auto invalid = create_backend<double>(default_backend_kind());
    try {
        indefinite.solve(*invalid, 1.e-13, nullptr, nullptr, &amd);
        check(false);
    } catch (const std::runtime_error &e) {
        check(std::string(e.what()).find("CHOLMOD factorization failed") != std::string::npos);
    }
#endif

    auto field = create_backend<double>(default_backend_kind());
    auto trace = create_backend<double>(default_backend_kind());
    check(field && trace && field->create(3, 0));
    field->put(-1., 0, 1);
    reject([&] { NativeRetainedSystem::solveNewtonStep(*field, *trace, {1, 2, global}, 1.e-12); });
    reject([&] { NativeRetainedSystem::solveNewtonStep(*field, *trace, {1, global}, 1.e-12); });
}

// O2. Odd owner count, non-contiguous labels and either lane failing.
// A failed build must leave the caller's pattern cache untouched.
void pairedNewton()
{
    const auto global = mesh::ElementPartition::Global;
    const std::vector<std::size_t> owners{7, 12, 19, global};
    NativeSymbolicCache cache;
    const auto run = [&](int bad) {
        auto field = create_backend<double>(default_backend_kind());
        auto trace = create_backend<double>(default_backend_kind());
        check(field && trace && field->create(4, 0));
        for (int i = 0; i < 3; ++i) {
            field->put(i == bad ? -2. : 2., i, i);
            field->put(-1., i, 3);
            field->rhs()[i] = 1.;
        }
        field->put(4., 3, 3);
        field->rhs()[3] = 1.;
        auto r = NativeRetainedSystem::solveNewtonStep(
            *field, *trace, owners, 1.e-13, &cache, nullptr, nullptr, true);
        check(r.reuse.workers.pairs == 1 && r.reuse.factorBuilds == 3);
        for (int i = 0; i < 4; ++i)
            close(field->solution()[i], 1.);
        return r.reuse.symbolicHits;
    };
    for (int bad : {0, 1, 2}) {
        try {
            run(bad);
            check(false);
        } catch (const std::runtime_error &e) {
            check(std::string(e.what()).find("domain " + std::to_string(owners[bad]) + ":") !=
                  std::string::npos);
        }
    }
    check(run(-1) == 0);
    check(run(-1) == 3);
}

// M4. F = (2x-t-1, 4t-x-y-4, 3y+y^3-t+5). Only y changes
// tangent. The hybrid solve eliminates x and retains both t and y.
void analyticalHybrid()
{
    constexpr auto g = mesh::ElementPartition::Global;
    NativeBlockCache linear;
    std::vector<double> u{0., 0., -.25};
    for (int step = 0; step < 8; ++step) {
        const double y = u[2], d = 3. + 3.*y*y, f = -5. + 2.*y*y*y;
        const double t = (4.5 + f/d)/(3.5 - 1./d);
        const std::vector<double> exact{.5*(1. + t), t, (t + f)/d};
        for (bool correction : {false, true}) {
            auto field = create_backend<double>(default_backend_kind());
            check(field && field->create(3, 0));
            field->set_precision(1.e-13);
            field->put(2., 0, 0);
            field->put(-1., 0, 1);
            field->put(4., 1, 1);
            field->put(-1., 1, 2);
            field->put(d, 2, 2);
            auto &rhs = field->rhs();
            rhs[0] = correction ? 1. - 2.*u[0] + u[1] : 1.;
            rhs[1] = correction ? 4. + u[0] - 4.*u[1] + y : 4.;
            rhs[2] = correction ? -5. - 3.*y - y*y*y + u[1] : f;
            check(field->solve({}).converged);
            const auto &x = field->solution();
            for (int j = 0; j < 3; ++j)
                close(x[j], exact[j] - (correction ? u[j] : 0.));
            for (bool hybrid : {false, true}) {
                auto trace = create_backend<double>(default_backend_kind());
                check(bool(trace));
                const auto result = NativeRetainedSystem::solveNewtonStep(
                    *field, *trace, {0, g, hybrid ? g : 1}, 1.e-13, nullptr, hybrid ? &linear : nullptr);
                const auto &r = result.reuse;
                const bool hit = hybrid && (step || correction);
                check(result.recovered && result.fullRows.size() == (hybrid ? 2u : 1u));
                check(r.loadBuilds == (hybrid ? 1u : 2u) && r.factorHits == hit &&
                      r.schurHits == hit && r.factorBuilds + r.factorHits == r.loadBuilds);
                for (int j = 0; j < 3; ++j)
                    close(x[j], exact[j] - (correction ? u[j] : 0.));
            }
        }
        u = exact;
    }
    close(u[0], 1.);
    close(u[1], 1.);
    close(u[2], -1.);
}

using Source = NativeReuseStatistics::Source;

void implicitActions()
{
    // Two private rows, two traces in reverse solver order. Kii^-1 =
    // [3 1; 1 2]/5, Kib = [-1 0; 0 -2], Kbb = [4 -1; -1 5].
    NativeLocalBlock block{2, {0, 1, 2, 3}, {
        {1., {{0, 2.}, {1, -1.}, {2, -1.}}},
        {-2., {{1, 3.}, {3, -2.}}},
        {3., {{2, 4.}, {3, -1.}}},
        {4., {{3, 5.}}}
    }};
    NativeLocalSchur local(7, block, 32, true);
    check(!local.packedBytes() && !local.panelBytes());
    close(local.load()[0], 3.2);
    close(local.load()[1], 2.8);
    NativeBlockCache cache;
    for (int step = 0; step < 3; ++step) {
        NativeRetainedSystem reference(4, {1, 3}, NativeRecovery::KeepFactors);
        NativeRetainedSystem test(4, {1, 3}, NativeRecovery::Implicit, &cache);
        for (auto *s : {&reference, &test})
            s->addBlock(7, block, {3, 1}, {0, 2});
        reject([&] { test.apply({1.}); });
        for (const std::vector<double> &v : std::vector<std::vector<double>>{
                 {1., 0.}, {0., 1.}, {2.5, -1.25}, {0., 0.}}) {
            const auto expected = reference.apply(v);
            const auto y = test.apply(v);
            close(y[0], expected[0]);
            close(y[1], expected[1]);
            if (!step) {
                close(y[0], 3.4 * v[0] - 1.4 * v[1]);
                close(y[1], 3.4 * v[1] - 1.4 * v[0]);
            }
        }
        for (auto *s : {&reference, &test})
            s->prescribe(1, -1.);
        std::vector<double> a, b;
        solve(reference, a, 4);
        const auto result = solve(test, b, 4);
        for (int i = 0; i < 4; ++i)
            close(a[i], b[i]);
        const auto &r = result.reuse;
        check(!r.schurBytes && !r.schurBuilds && !r.schurHits && r.factorHits == (step == 1));
        check(r.decisions.at(7).factor == (step == 1 ? Source::SameOwner : Source::Built));
        check(r.decisions.at(7).schur == Source::NotRequested);
        check(result.implicit.applications == 3 && result.implicit.localSolves == 3 &&
              result.implicit.preconditionerSolves == 1);
        test.commitReuse();
        block.rows[0].upper.back().second -= .25;
        block.rows[2].upper.front().second += 1.;
        block.rows[0].rhs += 1.;
        if (step)
            block.rows[0].upper.front().second += 1.;
    }

    NativeRetainedSystem seams(3, {0, 1, 2}, NativeRecovery::Implicit);
    seams.constrain(0, 1, false);
    seams.constrain(1, 2, true);
    std::vector<double> x;
    reject([&] { solve(seams, x, 3); });
    NativeRetainedSystem zero(2, {1}, NativeRecovery::Implicit);
    zero.addBlock(1, tile(0.), {1}, {0});
    check(!solve(zero, x, 2).iterations);
    close(x[0], 0.);
    zero.prescribe(1, 3.);
    check(!solve(zero, x, 2).iterations);
    close(x[0], 1.5);
}

void reuseOperators()
{
    NativeBlockCache cache;
    const auto compare = [&](const NativeLocalBlock &a, const NativeLocalBlock &b,
                             Source factor, Source schur, Source second) {
        const int factorMisses = factor == Source::Built;
        const int schurMisses = schur == Source::Built;
        const int within = second == Source::WithinSolve;
        std::vector<double> control, actual;
        for (bool enabled : {false, true}) {
            NativeRetainedSystem s(3, {2}, NativeRecovery::KeepFactors, enabled ? &cache : nullptr);
            s.addBlock(3, a, {2}, {1});
            s.addBlock(9, b, {2}, {0});
            const auto result = solve(s, enabled ? actual : control, 3);
            const auto &r = result.reuse;
            check(r.loadBuilds == 2 && r.factorBuilds + r.factorHits == 2 &&
                  r.schurBuilds + r.schurHits == 2);
            if (enabled) {
                check(r.decisions.size() == 2 && r.decisions.at(3).factor == factor &&
                      r.decisions.at(3).schur == schur && r.decisions.at(9).factor == second &&
                      r.decisions.at(9).schur == second);
                check(int(r.factorBuilds) == factorMisses && int(r.schurBuilds) == schurMisses);
                check(int(r.withinSolveHits) == within && r.keyBytes && r.factorBytes && r.schurBytes);
                for (std::size_t i = 0; i < control.size(); ++i)
                    close(actual[i], control[i]);
                s.commitReuse();
            } else
                check(!r.factorHits && !r.schurHits && !r.keyBytes);
        }
    };
    auto a = tile(2.), b = tile(0.);
    b.nodes = {17, 31};
    std::reverse(b.rows[0].upper.begin(), b.rows[0].upper.end());
    compare(a, b, Source::Built, Source::Built, Source::WithinSolve);
    a.rows[0].rhs = -1.;
    b.rows[1].rhs = 4.;
    compare(a, b, Source::SameOwner, Source::SameOwner, Source::WithinSolve);
    // Changing just Kbb, then Kib, must keep the interior factor.
    a.rows[1].upper.front().second += .5;
    compare(a, b, Source::SameOwner, Source::Built, Source::SameOwner);
    a.rows[0].upper[1].second = -.75;
    compare(a, b, Source::SameOwner, Source::Built, Source::SameOwner);
    // Even one representable increment is a miss. Nothing is rounded.
    a.rows[0].upper[0].second = std::nextafter(2., 3.);
    compare(a, b, Source::Built, Source::Built, Source::SameOwner);

    // A failed generation must not replace the last successful one.
    NativeRetainedSystem failed(3, {2}, NativeRecovery::KeepFactors, &cache);
    failed.addBlock(3, tile(3.), {2}, {1});
    auto invalid = b;
    invalid.rows[0].rhs = std::numeric_limits<double>::infinity();
    reject([&] { failed.addBlock(9, invalid, {2}, {0}); });
    invalid = b;
    invalid.rows[0].upper.front().second = std::numeric_limits<double>::quiet_NaN();
    reject([&] { failed.addBlock(9, invalid, {2}, {0}); });
    try {
        failed.commitReuse();
        throw std::runtime_error("published failed assembly");
    } catch (const std::logic_error &) {}
    compare(a, b, Source::SameOwner, Source::SameOwner, Source::SameOwner);
    // Swapping the operators between owners reuses both from the previous
    // generation, but neither owner retained its own factor.
    compare(b, a, Source::OtherOwner, Source::OtherOwner, Source::OtherOwner);
    reject([&] { NativeRetainedSystem bad(2, {1}, NativeRecovery::Refactor, &cache); });
}

} // namespace

int main()
{
    try {
        reuseOperators();
        analyticalNewton();
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
        trace::Direct direct;
        signedPair(false, NativeRecovery::KeepFactors, &direct);
        signedPair(true, NativeRecovery::KeepFactors, &direct);
#endif
        pairedNewton();
        poorLaggedFactors();
        analyticalHybrid();
        implicitActions();
        std::vector<double> x;
        for (auto policy : {NativeRecovery::KeepFactors, NativeRecovery::Refactor, NativeRecovery::Implicit}) {
            shared(false, policy);
            shared(true, policy);
            signedPair(false, policy);
            signedPair(true, policy);
            NativeRetainedSystem isolated(2, {0}, policy);
            isolated.addBlock(0, {1, {1}, {{6., {{0, 2.}}}}}, {}, {1});
            isolated.add(0, 0, 1.);
            isolated.addLoad(0, 1.);
            solve(isolated, x, 2);
            close(x[1], 3.);
            reject([&] { solve(isolated, x, 3); });
            reject([&] { isolated.addBlock(4, tile(0.), {0}); });
            for (int row : {-1, 0, 1, 3}) {
                NativeRetainedSystem bad(3, {0}, policy);
                bad.addBlock(0, tile(1.), {0}, {1});
                bad.addBlock(1, tile(1.), {0}, {row});
                reject([&] { solve(bad, x, 3); });
            }
        }
        NativeRetainedSystem missing(3, {0}, NativeRecovery::KeepFactors);
        missing.addBlock(0, tile(1.), {0}, {1});
        reject([&] { solve(missing, x, 3); });
        NativeRetainedSystem anchor(2, {1}, NativeRecovery::KeepFactors);
        auto floating = tile(0.);
        floating.rows[0].upper[0].second = floating.rows[1].upper[0].second = 1.;
        anchor.addBlock(3, floating, {1}, {0});
        anchor.prescribe(1, 3.);
        close(solve(anchor, x, 2).values.at(0), 3.);
        close(x[0], 3.);
        reject([&] { solve(anchor, x, 3); });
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
