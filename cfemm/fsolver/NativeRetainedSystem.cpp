#include "NativeRetainedSystem.h"
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
#include "NativeTraceCholesky.h"
#endif
#include "mesh/ElementPartition.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <future>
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
    using Source = NativeReuseStatistics::Source;
    const auto last = previous.owners.find(domain);
    Source source = Source::Built;
    const auto here = current.find(trace);
    if (here != current.end()) {
        op = here->second;
        source = Source::WithinSolve;
        ++stats.withinSolveHits;
    } else if (old != previous.groups.end()) {
        const auto match = old->second.find(trace);
        if (match != old->second.end()) {
            op = match->second;
            source = last != previous.owners.end() && last->second == op
                ? Source::SameOwner : Source::OtherOwner;
        }
    }

    const auto schurSource = implicit ? Source::NotRequested : source;
    if (op) {
        ++stats.factorHits;
        if (!implicit)
            ++stats.schurHits;
        load = op->condenseLoad(block);
    } else {
        std::shared_ptr<const NativeLocalSchur::Factor> factor;
        if (!current.empty()) {
            factor = current.begin()->second->numeric;
            source = Source::WithinSolve;
        } else if (old != previous.groups.end() && !old->second.empty()) {
            factor = old->second.begin()->second->numeric;
            source = last != previous.owners.end() && last->second->numeric == factor
                ? Source::SameOwner : Source::OtherOwner;
        }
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
    owners[domain] = op;
    stats.decisions[domain] = {source, schurSource};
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
    insertBlock(domain, block, trace, std::move(privateRows), nullptr);
}

void NativeRetainedSystem::insertBlock(std::size_t domain, const NativeLocalBlock &block,
                                       const std::vector<int> &trace, std::vector<int> privateRows,
                                       std::shared_ptr<NativeLocalSchur> fresh)
{
    const auto start = RetainedClock::now();
    if (block.interior > block.rows.size() || trace.size() != block.rows.size() - block.interior)
        throw std::invalid_argument("incomplete Schur trace");
    if (recovering() && privateRows.size() != block.interior)
        throw std::invalid_argument("incomplete private row map");
    std::shared_ptr<const NativeLocalSchur> schur;
    std::vector<double> projected;
    const bool implicit = policy == NativeRecovery::Implicit;
    if (previous && block.interior) {
        schur = next.acquire(domain, block, *previous, reuse, projected, implicit);
    } else {
        if (!fresh) {
            // Serial Newton only. Parallel build times are reported per lane.
            NativeLocalTimings phases;
            fresh = std::make_shared<NativeLocalSchur>(domain, block, 32, implicit,
                                                       symbolicCache, symbolicCache ? &phases : nullptr);
            reuse.phases += phases;
        }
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
    if (observeSchur)
        observeSchur(domain, block, *schur);
    ++reuse.loadBuilds;
    const auto insertion = RetainedClock::now();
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
    const auto staging = RetainedClock::now();
    reuse.phases.insertion += std::chrono::duration<double>(staging - insertion).count();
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
    const auto end = RetainedClock::now();
    reuse.phases.staging += std::chrono::duration<double>(end - staging).count();
    schurSeconds += std::chrono::duration<double>(end - start).count();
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

// Experimental immutable row indexing. Only ownership is reused, never
// the sparsity, constraints, coefficients, boundary list or RHS. In
// particular, a newly active AGE entry still takes the normal trace path.
struct NewtonRowPlan {
    std::vector<std::size_t> owners;
    std::vector<int> retained;
    std::vector<std::size_t> local;
    std::map<std::size_t, std::vector<int>> rows;

    explicit NewtonRowPlan(const std::vector<std::size_t> &key)
        : owners(key), local(key.size())
    {
        for (std::size_t i = 0; i < key.size(); ++i) {
            if (key[i] == mesh::ElementPartition::Global) {
                retained.push_back(static_cast<int>(i));
            } else {
                auto &domain = rows[key[i]];
                local[i] = domain.size();
                domain.push_back(static_cast<int>(i));
            }
        }
    }

    std::size_t payload() const {
        std::size_t bytes = (owners.capacity()+local.capacity())*sizeof(std::size_t) +
                            retained.capacity()*sizeof(int);
        for (const auto &d : rows) bytes += d.second.capacity()*sizeof(int);
        return bytes;
    }
};

// Split the *current constrained equations*, including the actual RHS chosen
// by Newton. All fixed, signed and AGE support rows are retained. The full
// trace principal block and trace RHS enter once, globally. Local blocks
// contribute only the interior elimination terms. This also handles a seam
// that acquired a new neighbour during signed averaging.
NativeRetainedSystem NativeRetainedSystem::extractNewton(
    LinearSystemBackend<double> &field, const std::vector<std::size_t> &owners,
    NativeSymbolicCache *symbolic, NativeBlockCache *linear, bool twoWorkers,
    const NativeSchurObserver &observe)
{
    const auto extraction = RetainedClock::now();
    if (observe && linear)
        throw std::invalid_argument("local capture requires exact Newton");
    if ((symbolic || twoWorkers) && linear)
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
    const auto study = symbolic ? symbolic->study : GramStudy::Off;
    const bool indexed = study == GramStudy::Indexed || study == GramStudy::Combined;
    bool rebuilt = false;
    std::vector<Domain *> destinations;
    std::vector<int> retained;
    std::vector<std::size_t> localRows;
    if (indexed) {
        auto &plan = symbolic->rowPlan;
        if (!plan || plan->owners != owners) {
            plan = std::make_shared<const NewtonRowPlan>(owners);
            rebuilt = true;
        }
        retained = plan->retained;
        destinations.resize(owners.size());
        for (const auto &entry : plan->rows) {
            auto &d = domains[entry.first];
            d.rows = entry.second;
            d.block.rows.resize(d.rows.size());
            for (int row : d.rows) {
                destinations[row] = &d;
                auto &r = d.block.rows[plan->local[row]];
                r.rhs = field.rhs()[row];
                // A planar triangular mesh averages three upper neighbours.
                // This is a capacity hint. Rows may grow without limit.
                r.upper.reserve(4);
            }
        }
    } else {
        localRows.resize(owners.size());
        for (int row = 0; row < field.dimension(); ++row) {
            if (owners[row] == global) {
                retained.push_back(row);
            } else {
                auto &d = domains[owners[row]];
                localRows[row] = d.rows.size();
                d.rows.push_back(row);
                d.block.rows.push_back({field.rhs()[row], {}});
                if (study == GramStudy::Reserve) d.block.rows.back().upper.reserve(4);
            }
        }
    }
    const auto &local = indexed ? symbolic->rowPlan->local : localRows;
    NativeRetainedSystem system(owners.size(), std::move(retained), NativeRecovery::KeepFactors, linear);
    system.symbolicCache = symbolic;
    system.observeSchur = observe;
    for (int row : system.full)
        system.addLoad(row, field.rhs()[row]);
    auto &phases = system.reuse.phases;
    if (indexed) {
        phases.layoutBuilds = rebuilt;
        phases.layoutHits = !rebuilt;
        phases.layoutBytes = symbolic->rowPlan->payload();
    }
    const auto scatter = RetainedClock::now();
    phases.layout = std::chrono::duration<double>(scatter - extraction).count();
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
        auto &d = indexed ? *destinations[i] : domains.at(owners[i]);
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
    // Extraction precedes the existing local clock. Include constrained
    // trace entries, private blocks and per-domain boundary indexing.
    phases.scatter = std::chrono::duration<double>(RetainedClock::now() - scatter).count();
    phases.extraction = phases.layout + phases.scatter;
    const auto prepare = [&](Domain &d) {
        const auto begin = RetainedClock::now();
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
        const double elapsed = std::chrono::duration<double>(RetainedClock::now() - begin).count();
        phases.boundary += elapsed;
        phases.extraction += elapsed;
    };

    // Each lane owns its map of immutable pattern handles. Only the caller
    // touches the trace, statistics and recovery list, in original owner
    // order. At most two dense local corrections are live at once.
    NativeSymbolicCache helper;
    if (twoWorkers && symbolic)
        helper = *symbolic;
    using Owner = decltype(domains)::iterator;
    const auto build = [](Owner entry, NativeSymbolicCache *cache, double &seconds) {
        const auto start = RetainedClock::now();
        auto result = std::make_shared<NativeLocalSchur>(entry->first, entry->second.block,
                                                         32, false, cache);
        seconds = std::chrono::duration<double>(RetainedClock::now() - start).count();
        return result;
    };
    const auto insert = [&](Owner entry, std::shared_ptr<NativeLocalSchur> ready) {
        auto &d = entry->second;
        system.insertBlock(entry->first, d.block, d.boundary, std::move(d.rows), std::move(ready));
        d = {};
    };
    for (auto it = domains.begin(); it != domains.end();) {
        auto first = it++;
        prepare(first->second);
        if (!twoWorkers || it == domains.end()) {
            insert(first, nullptr);
            continue;
        }
        auto second = it++;
        prepare(second->second);
        const auto start = RetainedClock::now();
        double callerTime = 0., helperTime = 0.;
        // launch::async prohibits deferred execution. If the caller throws,
        // the future joins before the input blocks or timers go out of scope.
        auto pending = std::async(std::launch::async, build, second,
                                  symbolic ? &helper : nullptr, std::ref(helperTime));
        auto left = build(first, symbolic, callerTime);
        auto right = pending.get();
        if (symbolic)
            symbolic->domains[second->first] = helper.domains.at(second->first);
        system.schurSeconds += std::chrono::duration<double>(RetainedClock::now() - start).count();
        auto &workers = system.reuse.workers;
        ++workers.pairs;
        workers.callerSeconds += callerTime;
        workers.helperSeconds += helperTime;
        workers.imbalanceSeconds += std::abs(callerTime - helperTime);
        insert(first, std::move(left));
        insert(second, std::move(right));
    }
    return system;
}

NativeRetainedResult NativeRetainedSystem::solveNewtonStep(
    LinearSystemBackend<double> &field, LinearSystemBackend<double> &trace,
    const std::vector<std::size_t> &owners, double precision, NativeSymbolicCache *symbolic,
    NativeBlockCache *linear, const std::vector<double> *fullSeed, bool twoWorkers, trace::Direct *cholesky,
    const NativeSchurObserver &observe)
{
    if (cholesky && (linear || fullSeed))
        throw std::invalid_argument("direct trace requires exact Newton without a linear seed");
    // Do not publish half a pair if either factorisation or recovery fails.
    NativeSymbolicCache staged;
    if (twoWorkers && symbolic)
        staged = *symbolic;
    auto system = extractNewton(field, owners, twoWorkers && symbolic ? &staged : symbolic,
                                linear, twoWorkers, observe);
    auto result = system.solve(trace, precision, &field, fullSeed, cholesky);
    // Only the next step of this attempt can see the operators. A failed
    // full residual check aborts the attempt and discards the cache.
    system.commitReuse();
    if (twoWorkers && symbolic)
        *symbolic = std::move(staged);
    return result;
}

std::vector<int> NativeRetainedSystem::coalesceUpper()
{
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
    return sizes;
}

#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
// Read the constrained backend, preserving structural zeros. Sorted upper
// CSR is lower CSC, so CHOLMOD needs no explicit transpose or expansion.
static NativeTraceStatistics solveDirect(trace::Direct &solver, LinearSystemBackend<double> &backend,
                                         const std::vector<int> &rows, const std::vector<int> &sizes)
{
    const auto start = RetainedClock::now();
    trace::Pattern pattern;
    pattern.rows = rows;
    pattern.offsets.resize(rows.size() + 1);
    const auto capacity = (std::accumulate(sizes.begin(), sizes.end(), std::size_t{}) + rows.size()) / 2;
    pattern.columns.reserve(capacity);
    trace::Values values;
    values.reserve(capacity);
    int lastRow = -1, lastColumn = -1;
    backend.for_each_matrix_entry([&](int row, int col, double value) {
        if (row < 0 || col < row || col >= static_cast<int>(rows.size()) || row < lastRow ||
            (row == lastRow && col <= lastColumn) || !std::isfinite(value) ||
            values.size() >= std::numeric_limits<int>::max())
            throw std::runtime_error("invalid upper triangle for Newton Cholesky");
        lastRow = row;
        lastColumn = col;
        ++pattern.offsets[row + 1];
        pattern.columns.push_back(col);
        values.push_back(value);
    });
    std::partial_sum(pattern.offsets.begin(), pattern.offsets.end(), pattern.offsets.begin());
    for (std::size_t i = 0; i < rows.size(); ++i)
        if (pattern.offsets[i] == pattern.offsets[i+1] || pattern.columns[pattern.offsets[i]] != int(i))
            throw std::runtime_error("missing Newton Cholesky diagonal");
    const auto &rhs = backend.rhs();
    trace::Values b(rhs.begin(), rhs.end());
    NativeTraceStatistics stats;
    stats.conversionSeconds = trace::seconds(start);
    const auto result = solver.solve(pattern, values, b.data());
    std::copy(result.x.begin(), result.x.end(), backend.solution().begin());
    stats.analyses = result.analyses;
    stats.factors = 1;
    stats.slots = result.factorSlots;
    stats.analysisSeconds = result.setup;
    stats.factorSeconds = result.factor;
    stats.solveSeconds = result.solve;
    return stats;
}
#endif

NativeRetainedResult NativeRetainedSystem::solve(LinearSystemBackend<double> &backend,
                                                  double precision,
                                                  LinearSystemBackend<double> *field,
                                                  const std::vector<double> *fullSeed,
                                                  trace::Direct *cholesky)
{
    if (cholesky && (policy == NativeRecovery::Implicit || fullSeed))
        throw std::invalid_argument("incompatible direct interface options");
    if (fullSeed && (!field || fullSeed->size() != compact.size() ||
        !std::all_of(fullSeed->begin(), fullSeed->end(), [](double v) { return std::isfinite(v); })))
        throw std::invalid_argument("invalid full seed for retained solve");
    if (recovering() != bool(field) || field == &backend)
        throw std::invalid_argument("recovery needs a separate full system");
    const auto assemblyStart = RetainedClock::now();
    if (policy != NativeRecovery::Implicit)
        reserveSignedEdges();
    const auto sizes = coalesceUpper();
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
    if (cholesky) {
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
        result.direct = solveDirect(*cholesky, backend, full, sizes);
#else
        throw std::runtime_error("Newton Cholesky unavailable");
#endif
    } else {
        const auto report = backend.solve(options);
        if (!report.converged)
            throw std::runtime_error("retained linear solve failed");
        result.iterations = report.iterations;
    }
    result.solveSeconds = std::chrono::duration<double>(RetainedClock::now() - start).count();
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

namespace {
struct PCGIterationLimit : std::runtime_error {
    PCGIterationLimit() : std::runtime_error("native PCG iteration limit exceeded") {}
};
} // namespace

// L8 and M6 both require a fixed SPD preconditioner per linear solve.
// Recompute the true residual with the supplied current action at exit.
template<class Multiply, class Precondition>
static void checkedPCG(const std::vector<double> &rhs, std::vector<double> &x,
                       std::vector<double> &product, bool seeded, double precision, int limit,
                       Multiply multiply, Precondition precondition, NativeRetainedResult &result)
{
    using Vector = std::vector<double>;
    const auto dot = [](const Vector &a, const Vector &b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
    };
    Vector residual = rhs, direction(x.size());
    const double b2 = dot(rhs, rhs);
    if (seeded && b2 > 0.) {
        multiply(x);
        for (std::size_t i = 0; i < x.size(); ++i)
            residual[i] -= product[i];
    } else {
        std::fill(x.begin(), x.end(), 0.);
    }
    double previousDot = 0.;
    while (dot(residual, residual) > precision * precision * b2) {
        if (result.iterations >= limit)
            throw PCGIterationLimit();
        auto z = precondition(residual);
        const double rho = dot(residual, z);
        const double beta = result.iterations ? rho / previousDot : 0.;
        for (std::size_t i = 0; i < x.size(); ++i)
            direction[i] = z[i] + beta * direction[i];
        previousDot = rho;
        multiply(direction);
        const double curvature = dot(direction, product);
        if (!(rho > 0. && curvature > 0.) || !std::isfinite(rho) || !std::isfinite(curvature))
            throw std::runtime_error("non-SPD native PCG step");
        const double alpha = rho / curvature;
        for (std::size_t i = 0; i < x.size(); ++i) {
            x[i] += alpha * direction[i];
            residual[i] -= alpha * product[i];
        }
        ++result.iterations;
    }
    // Reapply the actual constrained operator independently of the recurrence.
    multiply(x);
    for (std::size_t i = 0; i < x.size(); ++i)
        residual[i] = rhs[i] - product[i];
    result.residual = std::sqrt(dot(residual, residual)) / (b2 > 0. ? std::sqrt(b2) : 1.);
    if (!std::isfinite(b2) || !std::isfinite(result.residual) || result.residual > 1.e-5)
        throw std::runtime_error("native PCG residual exceeds tolerance");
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
    Vector expanded(n), action(n), rhs(m), x(m), product(m);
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
    if (std::any_of(known.begin(), known.end(), [](double v) { return v != 0.; }))
        multiply(known, action, stats);
    for (int i = 0; i < n; ++i)
        action[i] = load[i] - action[i];
    project(action, rhs);
    // Gather one representative per free coordinate.
    if (fullSeed)
        for (int i = 0; i < n; ++i)
            if (parent[i] == i && column[i] >= 0)
                x[column[i]] = (*fullSeed)[full[i]];
    const auto precondition = [&](const Vector &residual) {
        const auto before = RetainedClock::now();
        auto z = preconditioner.solveInterior(residual);
        ++stats.preconditionerSolves;
        stats.preconditionerSeconds += std::chrono::duration<double>(RetainedClock::now() - before).count();
        return z;
    };
    checkedPCG(rhs, x, product, fullSeed != nullptr, precision, 10000, applyFree, precondition, result);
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

NativeLaggedNewton::NativeLaggedNewton(LinearSystemBackend<double> &first,
                                       const std::vector<std::size_t> &owners)
    : blocks(NativeRetainedSystem::extractNewton(first, owners, nullptr, nullptr))
{
    if (!domains())
        throw std::invalid_argument("lagged Newton requires private rows");
    blocks.coalesceUpper();
    NativeLocalBlock schur;
    schur.interior = blocks.full.size();
    schur.nodes.assign(blocks.full.begin(), blocks.full.end());
    schur.rows.resize(schur.interior);
    for (std::size_t i = 0; i < schur.interior; ++i)
        schur.rows[i].upper.assign(blocks.upper[i].begin(), blocks.upper[i].end());
    trace = std::make_unique<NativeLocalSchur>(mesh::ElementPartition::Global, schur);
    bytes = trace->factorBytes();
    blocks.upper.clear();
    blocks.load.clear();
    for (auto &block : blocks.recoveryBlocks) {
        block.rhs.clear();
        bytes += block.factor->factorBytes();
    }
}

// Apply the inverse of the frozen block matrix to the current residual.
// Both triangular sweeps use the same frozen coupling and private factors.
std::vector<double> NativeLaggedNewton::apply(const std::vector<double> &r) const
{
    std::vector<double> reduced, work, z(r.size());
    reduced.reserve(blocks.full.size());
    for (int row : blocks.full)
        reduced.push_back(r[row]);
    for (const auto &block : blocks.recoveryBlocks) {
        work.resize(block.rows.size());
        for (std::size_t i = 0; i < work.size(); ++i)
            work[i] = r[block.rows[i]];
        work = block.factor->solveInterior(std::move(work));
        for (const auto &e : block.coupling)
            reduced[blocks.compact[e.traceRow]] -= e.value * work[e.local];
    }
    reduced = trace->solveInterior(std::move(reduced));
    for (std::size_t i = 0; i < reduced.size(); ++i)
        z[blocks.full[i]] = reduced[i];
    for (const auto &block : blocks.recoveryBlocks) {
        work.resize(block.rows.size());
        for (std::size_t i = 0; i < work.size(); ++i)
            work[i] = r[block.rows[i]];
        for (const auto &e : block.coupling)
            work[e.local] -= e.value * z[e.traceRow];
        work = block.factor->solveInterior(std::move(work));
        for (std::size_t i = 0; i < work.size(); ++i)
            z[block.rows[i]] = work[i];
    }
    return z;
}

NativeRetainedResult NativeLaggedNewton::solveNext(LinearSystemBackend<double> &current, double precision,
                                                   const std::vector<std::size_t> &owners,
                                                   int &discarded, int trialLimit)
{
    if (trialLimit < 1 || trialLimit >= 4000)
        throw std::invalid_argument("invalid lagged PCG trial limit");
    discarded = 0;
    const auto trial = RetainedClock::now();
    try {
        return solve(current, precision, nullptr, trialLimit);
    } catch (const PCGIterationLimit &) {
        // Never change the preconditioner inside a CG recurrence. No trial
        // field was published. Start from zero on the same equation.
        discarded = trialLimit;
    }
    const auto refresh = RetainedClock::now();
    *this = NativeLaggedNewton(current, owners);
    const auto ready = RetainedClock::now();
    auto result = solve(current, precision, nullptr, 4000 - discarded);
    result.implicit.discardedSeconds = std::chrono::duration<double>(refresh - trial).count();
    result.implicit.setupSeconds = std::chrono::duration<double>(ready - refresh).count();
    result.iterations += discarded;
    result.implicit.applications += discarded;
    result.implicit.preconditionerSolves += discarded;
    result.implicit.localSolves += 2 * domains() * discarded;
    return result;
}

NativeRetainedResult NativeLaggedNewton::solve(LinearSystemBackend<double> &current, double precision,
                                               const std::vector<double> *seed, int maxIterations) const
{
    const auto n = blocks.compact.size();
    if (current.dimension() != static_cast<int>(n) || !(precision > 0. && precision < 1.) ||
        maxIterations <= 0 || (seed && (seed->size() != n ||
        !std::all_of(seed->begin(), seed->end(), [](double x) { return std::isfinite(x); }))))
        throw std::invalid_argument("invalid lagged Newton solve");

    // Snapshot the current upper triangle once per step, including signed
    // constraints and AGE entries. Never use the frozen matrix for J*p.
    struct Entry { int i, j; double value; };
    const auto snapshot = RetainedClock::now();
    std::vector<Entry> entries;
    current.for_each_matrix_entry([&](int i, int j, double value) {
        if (value != 0.)
            entries.push_back({i, j, value});
    });
    using Vector = std::vector<double>;
    Vector rhs(current.rhs().begin(), current.rhs().end()), product(n), x(n);
    if (seed)
        x = *seed;
    NativeRetainedResult result;
    result.fullRows = blocks.full;
    auto &stats = result.implicit;
    stats.snapshotSeconds = std::chrono::duration<double>(RetainedClock::now() - snapshot).count();
    stats.preconditionerBytes = bytes;
    const auto multiply = [&](const Vector &v) {
        std::fill(product.begin(), product.end(), 0.);
        for (const auto &e : entries) {
            product[e.i] += e.value * v[e.j];
            if (e.i != e.j)
                product[e.j] += e.value * v[e.i];
        }
        ++stats.applications;
    };
    const auto precondition = [&](const Vector &r) {
        ++stats.preconditionerSolves;
        stats.localSolves += 2 * domains();
        return apply(r);
    };
    checkedPCG(rhs, x, product, seed != nullptr, precision, maxIterations, multiply, precondition, result);
    // Publish only after checking the current equations, even on a zero RHS.
    std::copy(x.begin(), x.end(), current.solution().begin());
    return result;
}

} // namespace femm
