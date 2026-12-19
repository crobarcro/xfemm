#include "NativeRetainedSystem.h"

#include <chrono>
#include <cmath>
#include <limits>
#include <set>

namespace femm {

using RetainedClock = std::chrono::steady_clock;

NativeRetainedSystem::NativeRetainedSystem(std::size_t fieldCount, std::vector<int> retainedRows,
                                           NativeRecovery recovery)
    : policy(recovery), full(std::move(retainedRows)), compact(fieldCount, -1), upper(full.size()), load(full.size())
{
    if (full.empty() || full.size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("invalid retained system dimension");
    std::sort(full.begin(), full.end());
    for (std::size_t i = 0; i < full.size(); ++i) {
        const int r = full[i];
        if (r < 0 || static_cast<std::size_t>(r) >= fieldCount || compact[r] != -1)
            throw std::invalid_argument("invalid or repeated retained row");
        compact[r] = static_cast<int>(i);
    }
}

int NativeRetainedSystem::index(int row) const
{
    if (row < 0 || static_cast<std::size_t>(row) >= compact.size() || compact[row] < 0)
        throw std::invalid_argument("global contribution outside retained rows");
    return compact[row];
}

void NativeRetainedSystem::add(int row, int column, double value)
{
    const int a = index(row), b = index(column);
    upper[std::min(a, b)].emplace_back(std::max(a, b), value);
}

void NativeRetainedSystem::addLoad(int row, double value)
{
    load[index(row)] += value;
}

void NativeRetainedSystem::addBlock(std::size_t domain, const NativeLocalBlock &block,
                                    const std::vector<int> &trace, std::vector<int> privateRows)
{
    const auto start = RetainedClock::now();
    NativeLocalSchur schur(domain, block);
    if (trace.size() != schur.load().size())
        throw std::invalid_argument("incomplete Schur trace");
    if (recovering() && privateRows.size() != block.interior)
        throw std::invalid_argument("incomplete private row map");
    for (std::size_t j = 0; j < trace.size(); ++j) {
        addLoad(trace[j], schur.load()[j]);
        for (std::size_t i = 0; i <= j; ++i)
            add(trace[i], trace[j], schur.coefficient(i, j));
    }
    if (recovering() && block.interior) {
        RecoveryBlock saved;
        saved.domain = domain;
        saved.rows = std::move(privateRows);
        const auto n = block.interior;
        if (policy == NativeRecovery::KeepFactors) {
            schur.releaseTrace();
            saved.factor = std::make_unique<NativeLocalSchur>(std::move(schur));
        } else {
            // Store only Kii. Refactoring this trace-free block never
            // forms a second Schur complement or a dense recovery matrix.
            saved.interior.interior = n;
            saved.interior.nodes.assign(block.nodes.begin(), block.nodes.begin() + n);
            saved.interior.rows.resize(n);
        }
        saved.rhs.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            saved.rhs.push_back(block.rows[i].rhs);
            for (const auto &entry : block.rows[i].upper) {
                if (entry.first >= n)
                    saved.coupling.push_back({i, trace[entry.first - n], entry.second});
                else if (!saved.factor)
                    saved.interior.rows[i].upper.push_back(entry);
            }
        }
        recoveryBlocks.push_back(std::move(saved));
    }
    schurSeconds += std::chrono::duration<double>(RetainedClock::now() - start).count();
}

void NativeRetainedSystem::prescribe(int row, double value)
{
    const auto entry = fixed.emplace(index(row), value);
    if (!std::isfinite(value) || entry.first->second != value)
        throw std::invalid_argument("invalid or conflicting retained prescribed value");
}

void NativeRetainedSystem::constrain(int a, int b, bool anti)
{
    if (a == b)
        throw std::invalid_argument("self-paired retained row");
    pairs.emplace_back(index(a), index(b), anti);
}

// Signed averaging couples both endpoints to the union of their
// neighbours. AIJ discards unused capacity at final assembly, so insert
// these structural zeros before the first constraint flushes the matrix.
// Track adjacency only for participating rows, in constraint order.
void NativeRetainedSystem::reserveSignedEdges()
{
    if (pairs.empty())
        return;
    std::vector<bool> paired(full.size());
    for (const auto &pair : pairs)
        paired[std::get<0>(pair)] = paired[std::get<1>(pair)] = true;
    std::vector<std::set<int>> adjacent(full.size());
    for (int i = 0; i < static_cast<int>(full.size()); ++i)
        for (const auto &entry : upper[i]) {
            if (paired[i])
                adjacent[i].insert(entry.first);
            if (paired[entry.first])
                adjacent[entry.first].insert(i);
        }
    const auto extend = [&](int a, int b) {
        for (int j : adjacent[b]) {
            if (j == a || j == b || !adjacent[a].insert(j).second)
                continue;
            upper[std::min(a, j)].emplace_back(std::max(a, j), 0.);
            if (paired[j])
                adjacent[j].insert(a);
        }
    };
    for (const auto &pair : pairs) {
        extend(std::get<0>(pair), std::get<1>(pair));
        extend(std::get<1>(pair), std::get<0>(pair));
    }
}

NativeRetainedResult NativeRetainedSystem::solve(LinearSystemBackend<double> &backend,
                                                  double precision,
                                                  LinearSystemBackend<double> *field)
{
    if (recovering() != bool(field) || field == &backend)
        throw std::invalid_argument("recovery needs a separate full system");
    const auto assemblyStart = RetainedClock::now();
    reserveSignedEdges();
    // Coalesce overlaps in insertion order. Count each symmetric partner
    // for AIJ preallocation, before the backend applies signed constraints.
    std::vector<int> sizes(full.size());
    for (std::size_t i = 0; i < upper.size(); ++i) {
        auto &row = upper[i];
        std::stable_sort(row.begin(), row.end(), [](const auto &a, const auto &b) {
            return a.first < b.first;
        });
        std::size_t used = 0;
        for (const auto &entry : row) {
            if (used && row[used - 1].first == entry.first) {
                row[used - 1].second += entry.second;
            } else {
                row[used++] = entry;
                ++sizes[i];
                if (static_cast<int>(i) != entry.first)
                    ++sizes[entry.first];
            }
        }
        row.resize(used);
    }
    if (!backend.createWithRowSizes(sizes))
        throw std::runtime_error("could not allocate retained system");
    backend.set_precision(precision);
    for (std::size_t i = 0; i < full.size(); ++i) {
        if (!std::isfinite(load[i]))
            throw std::invalid_argument("non-finite retained load");
        backend.rhs()[i] = load[i];
        // Insert from the end so the legacy sorted lists grow at the head.
        for (auto it = upper[i].rbegin(); it != upper[i].rend(); ++it) {
            if (!std::isfinite(it->second))
                throw std::invalid_argument("non-finite retained matrix");
            backend.put(it->second, static_cast<int>(i), it->first);
        }
    }
    for (const auto &entry : fixed) {
        const int row = entry.first;
        backend.set_value(row, entry.second);
        // A component anchored only at its sole trace node can have S=0.
        // After shifting the free loads use the exact equation z_r = value.
        backend.put(1., row, row);
        backend.rhs()[row] = entry.second;
    }
    for (const auto &pair : pairs)
        backend.constrain_periodic(std::get<0>(pair), std::get<1>(pair), std::get<2>(pair));

    NativeRetainedResult result;
    result.schurSeconds = schurSeconds;
    const auto start = RetainedClock::now();
    result.assemblySeconds = std::chrono::duration<double>(start - assemblyStart).count();
    const auto report = backend.solve({});
    result.solveSeconds = std::chrono::duration<double>(RetainedClock::now() - start).count();
    if (!report.converged)
        throw std::runtime_error("retained linear solve failed");
    result.iterations = report.iterations;
    result.fullRows = full;
    const auto &x = backend.solution();
    result.values.assign(x.begin(), x.end());

    // Check the actual constrained equations independently of the backend's
    // (possibly preconditioned) stopping criterion.
    const auto &rhs = backend.rhs();
    std::vector<double> residual(rhs.begin(), rhs.end());
    backend.for_each_matrix_entry([&](int i, int j, double value) {
        if (value != 0.)
            ++result.upperEntries;
        residual[i] -= value * x[j];
        if (i != j)
            residual[j] -= value * x[i];
    });
    double r2 = 0., b2 = 0.;
    for (std::size_t i = 0; i < full.size(); ++i) {
        if (!std::isfinite(x[i]))
            throw std::runtime_error("non-finite retained solution");
        r2 += residual[i] * residual[i];
        b2 += rhs[i] * rhs[i];
    }
    result.residual = std::sqrt(r2) / (b2 > 0. ? std::sqrt(b2) : 1.);
    if (!std::isfinite(b2) || !std::isfinite(result.residual) || result.residual > 1.e-5)
        throw std::runtime_error("retained equation residual exceeds tolerance");
    if (field)
        recover(result, *field);
    return result;
}

void NativeRetainedSystem::recover(NativeRetainedResult &result,
                                   LinearSystemBackend<double> &field) const
{
    const auto start = RetainedClock::now();
    auto &x = field.solution();
    if (x.size() != compact.size())
        throw std::invalid_argument("wrong full field dimension");
    std::vector<bool> assigned(x.size());
    for (std::size_t i = 0; i < full.size(); ++i) {
        x[full[i]] = result.values[i];
        assigned[full[i]] = true;
    }
    for (const auto &block : recoveryBlocks) {
        auto rhs = block.rhs;
        for (const auto &entry : block.coupling)
            rhs[entry.local] -= entry.value * x[entry.traceRow];
        auto &bytes = result.recoveryPayloadBytes;
        bytes += rhs.size() * sizeof(double) + block.rows.size() * sizeof(int)
               + block.coupling.size() * sizeof(RecoveryBlock::Coupling);
        if (block.factor) {
            bytes += block.factor->factorBytes();
            rhs = block.factor->solveInterior(std::move(rhs));
        } else {
            bytes += block.interior.nodes.size() * sizeof(mesh::MeshIndex);
            for (const auto &row : block.interior.rows)
                bytes += sizeof(row) + row.upper.size() * sizeof(row.upper.front());
            NativeLocalSchur factor(block.domain, block.interior);
            rhs = factor.solveInterior(std::move(rhs));
        }
        for (std::size_t i = 0; i < rhs.size(); ++i) {
            const int r = block.rows[i];
            if (r < 0 || static_cast<std::size_t>(r) >= x.size() || assigned[r])
                throw std::invalid_argument("invalid or multiply owned private row");
            if (!std::isfinite(rhs[i]))
                throw std::runtime_error("non-finite recovered field");
            x[r] = rhs[i];
            assigned[r] = true;
        }
    }
    if (std::find(assigned.begin(), assigned.end(), false) != assigned.end())
        throw std::invalid_argument("incomplete recovered field");
    result.recovered = true;
    result.recoverySeconds = std::chrono::duration<double>(RetainedClock::now() - start).count();
}

} // namespace femm
