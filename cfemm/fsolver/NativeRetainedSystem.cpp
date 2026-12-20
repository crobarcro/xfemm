#include "NativeRetainedSystem.h"
#include "mesh/ElementPartition.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <tuple>

namespace femm {

using RetainedClock = std::chrono::steady_clock;

NativeRetainedSystem::NativeRetainedSystem(std::size_t fieldCount, std::vector<int> retainedRows,
                                           NativeRecovery recovery, NativeBlockCache *cache)
    : policy(recovery), previous(cache), full(std::move(retainedRows)),
      compact(fieldCount, -1), upper(full.size()), load(full.size())
{
    if (cache && policy != NativeRecovery::KeepFactors && policy != NativeRecovery::Implicit)
        throw std::invalid_argument("numeric reuse requires kept factors");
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

void NativeBlockCache::Key::finishRow()
{
    // Local row order is private then trace. Assembly insertion order is
    // irrelevant, but every structural entry (including zero) is checked.
    const auto first = entries.begin() + (ends.empty() ? 0 : ends.back());
    std::sort(first, entries.end());
    for (auto it = first; it != entries.end(); ++it)
        if (it != first && (it - 1)->first == it->first)
            throw std::invalid_argument("duplicate local coefficient");
    ends.push_back(entries.size());
}

NativeBlockCache::Operator NativeBlockCache::acquire(
    std::size_t domain, const NativeLocalBlock &block, const NativeBlockCache &previous,
    NativeReuseStatistics &stats, std::vector<double> &load, bool implicit)
{
    Key interior, trace;
    const auto n = block.interior;
    const auto count = block.rows.size();
    if (n > count || block.nodes.size() != count)
        throw std::invalid_argument("invalid cached block dimensions");
    interior.ends.reserve(n);
    // Implicit entries cache only Kii. An empty trace key cannot match
    // an explicit entry, which always has one end offset per local row.
    if (!implicit)
        trace.ends.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        for (const auto &entry : block.rows[i].upper) {
            if (entry.first < i || entry.first >= count || !std::isfinite(entry.second))
                throw std::invalid_argument("invalid cached coefficient");
            if (entry.first < n || !implicit)
                (entry.first < n ? interior : trace).entries.push_back(entry);
        }
        if (i < n)
            interior.finishRow();
        if (!implicit)
            trace.finishRow();
    }

    // Search this assembly first, then the last successful assembly.
    // Map equivalence compares the complete finite sparse rows exactly.
    auto inserted = groups.emplace(std::move(interior), Traces{});
    const auto &key = inserted.first->first;
    auto &current = inserted.first->second;
    const auto old = previous.groups.find(key);
    Operator op;
    const auto here = current.find(trace);
    if (here != current.end()) {
        op = here->second;
        ++stats.withinSolveHits;
    } else if (old != previous.groups.end()) {
        const auto match = old->second.find(trace);
        if (match != old->second.end())
            op = match->second;
    }

    if (op) {
        ++stats.factorHits;
        if (!implicit)
            ++stats.schurHits;
        load = op->condenseLoad(block);
    } else {
        std::shared_ptr<const NativeLocalSchur::Factor> factor;
        if (!current.empty())
            factor = current.begin()->second->numeric;
        else if (old != previous.groups.end() && !old->second.empty())
            factor = old->second.begin()->second->numeric;
        if (factor)
            ++stats.factorHits;
        else
            ++stats.factorBuilds;
        if (!implicit)
            ++stats.schurBuilds;
        auto built = std::shared_ptr<NativeLocalSchur>(
            new NativeLocalSchur(domain, block, 32, std::move(factor), implicit));
        stats.factorSeconds += built->factorSeconds();
        load.swap(built->reduced);
        op = std::move(built);
    }
    if (inserted.second) {
        stats.keyBytes += key.bytes();
        stats.factorBytes += op->factorBytes();
        stats.factorEntries += op->factorEntries();
    }
    if (here == current.end()) {
        stats.keyBytes += trace.bytes();
        stats.schurBytes += op->packedBytes();
        current.emplace(std::move(trace), op);
    }
    return op;
}

void NativeRetainedSystem::commitReuse()
{
    if (previous) {
        if (!recovered)
            throw std::logic_error("cannot publish unverified local operators");
        *previous = std::move(next);
        previous = nullptr;
    }
}

void NativeRetainedSystem::addBlock(std::size_t domain, const NativeLocalBlock &block,
                                    const std::vector<int> &trace, std::vector<int> privateRows)
{
    const auto start = RetainedClock::now();
    if (block.interior > block.rows.size() || trace.size() != block.rows.size() - block.interior)
        throw std::invalid_argument("incomplete Schur trace");
    if (recovering() && privateRows.size() != block.interior)
        throw std::invalid_argument("incomplete private row map");
    std::shared_ptr<const NativeLocalSchur> schur;
    std::shared_ptr<NativeLocalSchur> fresh;
    std::vector<double> projected;
    const bool implicit = policy == NativeRecovery::Implicit;
    if (previous && block.interior) {
        schur = next.acquire(domain, block, *previous, reuse, projected, implicit);
    } else {
        fresh = std::make_shared<NativeLocalSchur>(domain, block, 32, implicit, symbolicCache);
        schur = fresh;
        if (block.interior) {
            ++reuse.factorBuilds;
            if (fresh->symbolicHit())
                ++reuse.symbolicHits;
            else
                ++reuse.symbolicBuilds;
            reuse.symbolicBytes += fresh->symbolicBytes();
            reuse.factorEntries += fresh->factorEntries();
            reuse.factorSeconds += fresh->factorSeconds();
            if (!implicit)
                ++reuse.schurBuilds;
        }
    }
    ++reuse.loadBuilds;
    const auto &rhs = fresh ? fresh->load() : projected;
    for (std::size_t j = 0; j < trace.size(); ++j) {
        addLoad(trace[j], rhs[j]);
        if (implicit) {
            for (const auto &entry : block.rows[block.interior + j].upper)
                add(trace[j], trace[entry.first - block.interior], entry.second);
        } else {
            for (std::size_t i = 0; i <= j; ++i)
                add(trace[i], trace[j], schur->coefficient(i, j));
        }
    }
    if (recovering() && block.interior) {
        RecoveryBlock saved;
        saved.domain = domain;
        saved.rows = std::move(privateRows);
        const auto n = block.interior;
        if (implicit || policy == NativeRecovery::KeepFactors) {
            if (fresh)
                fresh->releaseTrace();
            saved.factor = std::move(schur);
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

// Split the *current constrained equations*, including the actual RHS chosen
// by Newton. All fixed, signed and AGE support rows are retained. The full
// trace principal block and trace RHS enter once, globally. Local blocks
// contribute only the interior elimination terms. This also handles a seam
// that acquired a new neighbour during signed averaging.
NativeRetainedResult NativeRetainedSystem::solveNewtonStep(
    LinearSystemBackend<double> &field, LinearSystemBackend<double> &trace,
    const std::vector<std::size_t> &owners, double precision, NativeSymbolicCache *symbolic,
    NativeBlockCache *linear, const std::vector<double> *fullSeed)
{
    if (symbolic && linear)
        throw std::invalid_argument("conflicting Newton reuse policies");
    if (field.dimension() <= 0 || owners.size() != static_cast<std::size_t>(field.dimension()))
        throw std::invalid_argument("incomplete Newton row ownership");
    constexpr auto global = mesh::ElementPartition::Global;
    struct Domain {
        NativeLocalBlock block;
        std::vector<int> rows, boundary;
        std::vector<std::tuple<std::size_t, int, double>> coupling;
    };
    std::map<std::size_t, Domain> domains;
    std::vector<std::size_t> local(owners.size());
    std::vector<int> retained;
    for (int row = 0; row < field.dimension(); ++row) {
        if (owners[row] == global) {
            retained.push_back(row);
        } else {
            auto &d = domains[owners[row]];
            local[row] = d.rows.size();
            d.rows.push_back(row);
            d.block.rows.push_back({field.rhs()[row], {}});
        }
    }
    NativeRetainedSystem system(owners.size(), std::move(retained), NativeRecovery::KeepFactors, linear);
    system.symbolicCache = symbolic;
    for (int row : system.full)
        system.addLoad(row, field.rhs()[row]);
    // Constrained trace entries and loads are already complete. Leave
    // local trace blocks and loads zero so addBlock contributes only
    // the elimination terms. Resolve the actual post-constraint stencil.
    bool crossesDomains = false;
    field.for_each_matrix_entry([&](int i, int j, double value) {
        if (value == 0.)
            return;
        if (owners[i] == global && owners[j] == global) {
            system.add(i, j, value);
            return;
        }
        if (owners[i] == global)
            std::swap(i, j);
        auto &d = domains.at(owners[i]);
        if (owners[j] == global) {
            d.boundary.push_back(j);
            d.coupling.emplace_back(local[i], j, value);
        } else if (owners[i] != owners[j]) {
            // PETSc must restore the borrowed matrix row before failing.
            crossesDomains = true;
        } else {
            d.block.rows[local[i]].upper.emplace_back(local[j], value);
        }
    });
    if (crossesDomains)
        throw std::invalid_argument("Newton edge joins two private domains");
    for (auto &item : domains) {
        auto &d = item.second;
        auto &b = d.block;
        std::sort(d.boundary.begin(), d.boundary.end());
        d.boundary.erase(std::unique(d.boundary.begin(), d.boundary.end()), d.boundary.end());
        b.interior = d.rows.size();
        b.nodes.assign(d.rows.begin(), d.rows.end());
        b.nodes.insert(b.nodes.end(), d.boundary.begin(), d.boundary.end());
        b.rows.resize(b.nodes.size());
        for (const auto &entry : d.coupling)
            b.rows[std::get<0>(entry)].upper.emplace_back(
                b.index(std::get<1>(entry), true), std::get<2>(entry));
        system.addBlock(item.first, b, d.boundary, std::move(d.rows));
        d = {};
    }
    auto result = system.solve(trace, precision, &field, fullSeed);
    // Only the next step of this attempt can see the operators. A failed
    // full residual check aborts the attempt and discards the cache.
    system.commitReuse();
    return result;
}

NativeRetainedResult NativeRetainedSystem::solve(LinearSystemBackend<double> &backend,
                                                  double precision,
                                                  LinearSystemBackend<double> *field,
                                                  const std::vector<double> *fullSeed)
{
    if (fullSeed && (!field || fullSeed->size() != compact.size() ||
        !std::all_of(fullSeed->begin(), fullSeed->end(), [](double v) { return std::isfinite(v); })))
        throw std::invalid_argument("invalid full seed for retained solve");
    if (recovering() != bool(field) || field == &backend)
        throw std::invalid_argument("recovery needs a separate full system");
    const auto assemblyStart = RetainedClock::now();
    if (policy != NativeRecovery::Implicit)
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
    const auto upperBytes = [&]() {
        std::size_t bytes = upper.size() * sizeof(upper.front());
        for (const auto &row : upper)
            bytes += row.capacity() * sizeof(row.front());
        return bytes;
    };
    if (policy == NativeRecovery::Implicit) {
        const auto start = RetainedClock::now();
        auto result = solveImplicit(precision, fullSeed);
        result.upperBytes = upperBytes();
        result.assemblySeconds = std::chrono::duration<double>(start - assemblyStart).count();
        recover(result, *field);
        recovered = true;
        return result;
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
    result.upperBytes = upperBytes();
    result.reuse = reuse;
    result.schurSeconds = schurSeconds;
    const auto start = RetainedClock::now();
    result.assemblySeconds = std::chrono::duration<double>(start - assemblyStart).count();
    SolveOptions options;
    if (fullSeed) {
        options.warm_start = true;
        for (std::size_t i = 0; i < full.size(); ++i)
            backend.solution()[i] = (*fullSeed)[full[i]];
    }
    const auto report = backend.solve(options);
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
    if (field) {
        recover(result, *field);
        recovered = true;
    }
    return result;
}

std::vector<double> NativeRetainedSystem::apply(const std::vector<double> &x) const
{
    if (x.size() != full.size())
        throw std::invalid_argument("incorrect trace vector length");
    NativeImplicitStatistics stats;
    std::vector<double> y;
    multiply(x, y, stats);
    return y;
}

void NativeRetainedSystem::multiply(const std::vector<double> &x, std::vector<double> &y,
                                     NativeImplicitStatistics &stats) const
{
    const auto start = RetainedClock::now();
    y.assign(x.size(), 0.);
    for (std::size_t i = 0; i < upper.size(); ++i)
        for (const auto &entry : upper[i]) {
            const auto j = static_cast<std::size_t>(entry.first);
            y[i] += entry.second * x[j];
            if (i != j)
                y[j] += entry.second * x[i];
        }

    // The sparse trace part includes Kbb, global elements and AGE.
    // Subtract each Kib^T Kii^-1 Kib action using the recovery data.
    if (policy == NativeRecovery::Implicit) {
        std::vector<double> work;
        for (const auto &block : recoveryBlocks) {
            if (block.coupling.empty())
                continue;
            work.assign(block.rows.size(), 0.);
            for (const auto &e : block.coupling)
                work[e.local] += e.value * x[compact[e.traceRow]];
            work = block.factor->solveInterior(std::move(work));
            ++stats.localSolves;
            for (const auto &e : block.coupling)
                y[compact[e.traceRow]] -= e.value * work[e.local];
        }
    }
    ++stats.applications;
    stats.applySeconds += std::chrono::duration<double>(RetainedClock::now() - start).count();
}

// Diagnostic PCG for the real SPD path only. Use a sparse factor of the
// uncondensed trace principal submatrix as a preconditioner. No backend
// matrix entries or Schur columns are requested by this solver.
NativeRetainedResult NativeRetainedSystem::solveImplicit(double precision,
                                                           const std::vector<double> *fullSeed) const
{
    if (!(precision > 0. && precision < 1.))
        throw std::invalid_argument("invalid implicit solve precision");
    const auto start = RetainedClock::now();
    NativeRetainedResult result;
    result.reuse = reuse;
    result.schurSeconds = schurSeconds;
    result.fullRows = full;
    auto &stats = result.implicit;

    // x = fixed + P u. Ordinary disjoint seam pairs have a single free
    // coordinate with signs (+1,+/-1). Reject ambiguous signed chains.
    const int n = static_cast<int>(full.size());
    std::vector<int> parent(n), sign(n, 1), column(n, -1);
    std::iota(parent.begin(), parent.end(), 0);
    std::vector<bool> paired(n);
    std::vector<double> known(n);
    for (const auto &entry : fixed)
        known[entry.first] = entry.second;
    for (const auto &pair : pairs) {
        const int a = std::get<0>(pair), b = std::get<1>(pair);
        sign[b] = std::get<2>(pair) ? -1 : 1;
        if (paired[a] || paired[b] || fixed.count(a) != fixed.count(b) ||
            known[a] != sign[b] * known[b])
            throw std::invalid_argument("implicit solve requires disjoint compatible seam pairs");
        paired[a] = paired[b] = true;
        parent[b] = a;
    }
    int m = 0;
    for (int i = 0; i < n; ++i)
        if (parent[i] == i && !fixed.count(i))
            column[i] = m++;
    for (int i = 0; i < n; ++i)
        column[i] = column[parent[i]];

    NativeLocalBlock trace;
    trace.interior = m;
    trace.nodes.resize(m);
    trace.rows.resize(m);
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(load[i]))
            throw std::invalid_argument("non-finite implicit load");
        const int a = column[i];
        if (a >= 0)
            trace.nodes[a] = full[i];
        for (const auto &entry : upper[i]) {
            if (!std::isfinite(entry.second))
                throw std::invalid_argument("non-finite implicit matrix");
            result.upperEntries += entry.second != 0.;
            const int j = entry.first, b = column[j];
            if (a >= 0 && b >= 0) {
                // Both symmetric entries contribute to a collapsed diagonal.
                const int scale = (i != j && a == b) ? 2 : 1;
                trace.rows[std::min(a, b)].add(std::max(a, b),
                    scale * sign[i] * sign[j] * entry.second);
            }
        }
    }
    NativeLocalSchur preconditioner(0, trace);
    trace = {};
    stats.preconditionerBytes = preconditioner.factorBytes();
    std::size_t largest = 0;
    for (const auto &block : recoveryBlocks)
        largest = std::max(largest, block.rows.size());
    stats.workspaceBytes = (3 * n + 6 * m + largest) * sizeof(double) + 3 * n * sizeof(int);
    stats.setupSeconds = std::chrono::duration<double>(RetainedClock::now() - start).count();

    using Vector = std::vector<double>;
    Vector expanded(n), action(n), rhs(m), x(m), direction(m), product(m);
    const auto project = [&](const Vector &input, Vector &output) {
        std::fill(output.begin(), output.end(), 0.);
        for (int i = 0; i < n; ++i)
            if (column[i] >= 0)
                output[column[i]] += sign[i] * input[i];
    };
    const auto applyFree = [&](const Vector &v) {
        for (int i = 0; i < n; ++i)
            expanded[i] = column[i] < 0 ? 0. : sign[i] * v[column[i]];
        multiply(expanded, action, stats);
        project(action, product);
    };
    const auto dot = [](const Vector &a, const Vector &b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
    };
    if (std::any_of(known.begin(), known.end(), [](double v) { return v != 0.; }))
        multiply(known, action, stats);
    for (int i = 0; i < n; ++i)
        action[i] = load[i] - action[i];
    project(action, rhs);
    Vector residual = rhs;
    const double b2 = dot(rhs, rhs);
    // Gather one representative per free coordinate. Prescriptions and
    // signed copies are always reconstructed from the current equations.
    if (fullSeed && b2 > 0.) {
        for (int i = 0; i < n; ++i)
            if (parent[i] == i && column[i] >= 0)
                x[column[i]] = (*fullSeed)[full[i]];
        applyFree(x);
        for (int i = 0; i < m; ++i)
            residual[i] -= product[i];
    }
    double previousDot = 0.;
    while (dot(residual, residual) > precision * precision * b2) {
        if (result.iterations >= 10000)
            throw std::runtime_error("implicit trace PCG iteration limit exceeded");
        const auto before = RetainedClock::now();
        auto z = preconditioner.solveInterior(residual);
        ++stats.preconditionerSolves;
        stats.preconditionerSeconds += std::chrono::duration<double>(RetainedClock::now() - before).count();
        const double rho = dot(residual, z);
        const double beta = result.iterations ? rho / previousDot : 0.;
        for (int i = 0; i < m; ++i)
            direction[i] = z[i] + beta * direction[i];
        previousDot = rho;
        applyFree(direction);
        const double curvature = dot(direction, product);
        if (!(rho > 0. && curvature > 0.) || !std::isfinite(rho) || !std::isfinite(curvature))
            throw std::runtime_error("non-SPD implicit trace PCG step");
        const double alpha = rho / curvature;
        for (int i = 0; i < m; ++i) {
            x[i] += alpha * direction[i];
            residual[i] -= alpha * product[i];
        }
        ++result.iterations;
    }
    // Reapply the actual constrained operator independently of the recurrence.
    applyFree(x);
    for (int i = 0; i < m; ++i)
        residual[i] = rhs[i] - product[i];
    result.residual = std::sqrt(dot(residual, residual)) / (b2 > 0. ? std::sqrt(b2) : 1.);
    if (!std::isfinite(b2) || !std::isfinite(result.residual) || result.residual > 1.e-5)
        throw std::runtime_error("implicit trace residual exceeds tolerance");
    for (int i = 0; i < n; ++i)
        expanded[i] += known[i];
    result.values = std::move(expanded);
    result.solveSeconds = std::chrono::duration<double>(RetainedClock::now() - start).count();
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
            if (!previous)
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
