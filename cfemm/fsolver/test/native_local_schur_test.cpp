#include "NativeLocalSchur.h"

#include <cmath>
#include <iostream>
#include <string>

namespace {

using femm::NativeLocalBlock;
using femm::NativeLocalSchur;

void check(bool ok, const char *message)
{
    if (!ok)
        throw std::runtime_error(message);
}

void close(double actual, double expected)
{
    check(std::abs(actual - expected) < 1.e-13, "incorrect local Schur result");
}

NativeLocalBlock tile(std::size_t node, double load)
{
    return {1, {node, 2}, {{load, {{0, 2.}, {1, -1.}}}, {0., {{1, 2.}}}}};
}

void twoDomains(bool swap)
{
    const double f0 = swap ? 0. : 2.;
    const double f1 = 2. - f0;
    const NativeLocalSchur a(0, tile(0, f0)), b(1, tile(1, f1));
    close(a.coefficient(0, 0), 1.5);
    close(b.coefficient(0, 0), 1.5);
    close(a.load()[0], f0 / 2);
    close(b.load()[0], f1 / 2);
    const double s = a.coefficient(0, 0) + b.coefficient(0, 0);
    const double g = a.load()[0] + b.load()[0];
    close(g / s, 1. / 3.);
    for (double z : {g / s, 1.}) {
        const double x = a.solveInterior({f0 + z})[0];
        const double y = b.solveInterior({f1 + z})[0];
        close(x, (swap ? 0. : 1.) + (z == 1. ? .5 : 1. / 6.));
        close(y, (swap ? 1. : 0.) + (z == 1. ? .5 : 1. / 6.));
        close(2 * x - z, f0);
        close(2 * y - z, f1);
        close(4 * z - x - y, s * z - g);
        close(s * z - g, z == 1. ? 2. : 0.);
    }
}

void panels()
{
    // The centre (row 0) has higher degree than either leaf. Kib = -I.
    NativeLocalBlock block{3, {1, 3, 5, 0, 2, 4}, {
        {-1., {{3, -1.}, {2, -1.}, {0, 4.}, {1, -1.}}},
        { 3., {{1, 2.}, {4, -1.}}},
        { 5., {{2, 2.}, {5, -1.}}},
        { 4., {{3, 3.}, {4, -1.}}},
        {-5., {{4, 3.}}},
        { 6., {{5, 3.}}}
    }};
    const double expected[3][3] = {{32., -14., -2.}, {-14., 29., -1.}, {-2., -1., 29.}};
    for (unsigned width : {1u, 2u, 32u}) {
        NativeLocalSchur s(7, block, width);
        check(s.factorEntries() == 5, "unexpected sparse fill");
        check(s.packedBytes() == 6 * sizeof(double), "wrong packed size");
        check(s.panelBytes() == 3 * std::min(width, 3u) * sizeof(double), "panel bound");
        close(s.load()[0], 5.);
        close(s.load()[1], -3.);
        close(s.load()[2], 9.);
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j)
                close(s.coefficient(i, j), expected[i][j] / 12.);
    }
}

void sparseFill()
{
    // Eliminating any corner of this cycle connects its two neighbours.
    NativeLocalBlock block{4, {0, 1, 2, 3}, {
        {0., {{0, 3.}, {1, -1.}, {3, -1.}}},
        {0., {{1, 3.}, {2, -1.}}},
        {0., {{2, 3.}, {3, -1.}}},
        {0., {{3, 3.}}}
    }};
    NativeLocalSchur s(4, block);
    check(s.factorEntries() == 9, "missing fill edge");
    const auto x = s.solveInterior({-3., 2., 3., 8.});
    for (unsigned i = 0; i < 4; ++i)
        close(x[i], i + 1.);
}

void symbolicReuse()
{
    // Four-cycle with fill, a trace, and a disconnected private row.
    NativeLocalBlock b{5, {1, 2, 3, 4, 5, 0}, {
        {1., {{0, 4.}, {1, -1.}, {3, -.5}, {5, -1.}}},
        {2., {{1, 3.}, {2, -1.}}},
        {3., {{2, 5.}, {3, -1.}}},
        {4., {{3, 4.}, {5, -1.}}},
        {5., {{4, 2.}}}, {6., {{5, 5.}}}
    }};
    femm::NativeSymbolicCache cache;
    const auto compare = [&](bool hit) {
        NativeLocalSchur fresh(9, b), replay(9, b, 32, false, &cache);
        check(replay.symbolicHit() == hit && replay.symbolicBytes(), "wrong symbolic reuse");
        check(fresh.factorEntries() == replay.factorEntries(), "different symbolic fill");
        close(fresh.coefficient(0, 0), replay.coefficient(0, 0));
        close(fresh.load()[0], replay.load()[0]);
        const auto a = fresh.solveInterior({1., 2., 3., 4., 5.});
        const auto x = replay.solveInterior({1., 2., 3., 4., 5.});
        for (std::size_t i = 0; i < x.size(); ++i)
            close(a[i], x[i]);
    };
    compare(false);
    b.rows[0].upper[0].second = 8.;
    b.rows[0].upper[1].second = .75;
    b.rows[0].upper[3].second = 0.; // Kib does not define Kii fill
    b.rows[2].rhs = -1.;
    std::reverse(b.rows[0].upper.begin(), b.rows[0].upper.end());
    compare(true);
    b.rows[4].upper[0].second = 0.;
    bool rejected = false;
    try {
        NativeLocalSchur bad(9, b, 32, false, &cache);
    } catch (const std::runtime_error &e) {
        rejected = std::string(e.what()).find("non-SPD") != std::string::npos;
    }
    check(rejected, "symbolic hit skipped numerical pivot check");
    b.rows[4].upper[0].second = 1.;
    compare(true);
    b.rows[1].upper[1].first = 3; // same size and edge count, new graph
    compare(false);
    b.rows[1].upper[1].second = 0.;
    compare(false);
    compare(true);
    b.nodes[4] = 6; // same graph in different full rows
    compare(false);
}

void edgeCases()
{
    auto block = tile(0, 2.);
    block.interior = 0;
    NativeLocalSchur direct(0, block);
    check(!direct.factorEntries() && !direct.panelBytes(), "unexpected interior storage");
    close(direct.coefficient(0, 0), 2.);
    close(direct.coefficient(1, 0), -1.);
    close(direct.coefficient(1, 1), 2.);
    close(direct.load()[0], 2.);
    close(direct.load()[1], 0.);
    block.interior = 2;
    NativeLocalSchur isolated(0, block);
    check(isolated.load().empty() && !isolated.packedBytes(), "unexpected trace storage");
    const auto q = isolated.solveInterior({2., 0.});
    close(q[0], 4. / 3.);
    close(q[1], 2. / 3.);

    // An anchored component and a floating pair. No diagonal repair.
    NativeLocalBlock disconnected{3, {1, 9, 12, 4}, {
        {0., {{0, 2.}, {3, -1.}}}, {0., {{1, 1.}, {2, -1.}}},
        {0., {{2, 1.}}}, {0., {{3, 2.}}}
    }};
    for (double last : {1., .5}) {
        disconnected.rows[2].upper[0].second = last;
        try {
            NativeLocalSchur bad(17, disconnected);
        } catch (const std::runtime_error &e) {
            std::string message(e.what());
            check(message.find("domain 17") != std::string::npos &&
                  message.find("component at node 9 (2 rows)") != std::string::npos &&
                  message.find("gauge") != std::string::npos, "missing pivot diagnostic");
            continue;
        }
        throw std::runtime_error("accepted singular or indefinite interior");
    }
}

} // namespace

int main()
{
    try {
        twoDomains(false);
        twoDomains(true);
        panels();
        sparseFill();
        symbolicReuse();
        edgeCases();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
