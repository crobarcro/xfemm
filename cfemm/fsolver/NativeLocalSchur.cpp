#include "NativeLocalSchur.h"
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
#include "NativeLocalCholesky.h"
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <sstream>

namespace femm {
namespace {

std::size_t offset(std::size_t column)
{
    return column * (column + 1) / 2;
}

void checkFinite(const std::vector<double> &values)
{
    for (double value : values)
        if (!std::isfinite(value))
            throw std::runtime_error("non-finite local Schur result");
}

// Only rebuild the original interior graph on failure. The active graph
// may have already lost all but the last vertex of a floating component.
[[noreturn]] void failedPivot(std::size_t domain, const NativeLocalBlock &block,
                              std::size_t p, double diagonal)
{
    std::vector<std::vector<std::size_t>> graph(block.interior);
    for (std::size_t i = 0; i < block.interior; ++i)
        for (const auto &entry : block.rows[i].upper)
            if (entry.first < block.interior && entry.first != i && entry.second != 0.) {
                graph[i].push_back(entry.first);
                graph[entry.first].push_back(i);
            }
    std::set<std::size_t> component{p};
    std::vector<std::size_t> queue{p};
    for (std::size_t k = 0; k < queue.size(); ++k)
        for (auto j : graph[queue[k]])
            if (component.insert(j).second)
                queue.push_back(j);

    std::ostringstream reason;
    reason << "domain " << domain << ": singular or non-SPD interior component at node "
           << block.nodes[*component.begin()] << " (" << component.size()
           << " rows), pivot " << diagonal << " at node " << block.nodes[p]
           << ". Check connectivity, retained constraints and gauge.";
    throw std::runtime_error(reason.str());
}

void checkPivot(std::size_t domain, const NativeLocalBlock &block,
                std::size_t row, double diagonal, double original)
{
    if (!std::isfinite(diagonal) || diagonal <= 64 * std::numeric_limits<double>::epsilon() * std::abs(original))
        failedPivot(domain, block, row, diagonal);
}

} // namespace

NativeSymbolicCache::Pattern::Pattern(const NativeLocalBlock &block)
    : nodes(block.nodes.begin(), block.nodes.begin() + block.interior)
{
    // Match the original minimum-degree graph exactly, including its
    // exclusion of zero off-diagonals. Ignore enumeration order and Kib.
    for (std::size_t i = 0; i < block.interior; ++i) {
        const auto start = edges.size();
        for (const auto &entry : block.rows[i].upper)
            if (entry.first != i && entry.first < block.interior && entry.second != 0.)
                edges.emplace_back(i, entry.first);
        std::sort(edges.begin() + start, edges.end());
    }
}

std::size_t NativeSymbolicCache::Pattern::bytes() const
{
    return nodes.size()*sizeof(mesh::MeshIndex) + edges.size()*sizeof(edges.front()) +
           (order.size() + offsets.size() + rows.size())*sizeof(std::size_t);
}

NativeLocalSchur::Factor::Factor(std::size_t domain, const NativeLocalBlock &block)
{
    const auto n = block.interior;
    std::vector<double> diagonal(n);
    std::vector<std::map<std::size_t, double>> edges(n);
    std::set<std::pair<std::size_t, std::size_t>> degree;
    for (std::size_t i = 0; i < n; ++i) {
        for (const auto &entry : block.rows[i].upper) {
            const auto j = entry.first;
            if (j == i)
                diagonal[i] = entry.second;
            else if (j < n && entry.second != 0.)
                edges[i][j] = edges[j][i] = entry.second;
        }
        degree.emplace(edges[i].size(), i);
    }

    // Exact minimum degree with deterministic ties. Keep structural fill
    // even if numerical cancellation occurs during the rank-one update.
    const auto original = diagonal;
    pivots.reserve(n);
    while (!degree.empty()) {
        const auto p = degree.begin()->second;
        degree.erase(degree.begin());
        const double d = diagonal[p];
        checkPivot(domain, block, p, d, original[p]);
        pivots.push_back({p, lower.size(), d});
        for (const auto &edge : edges[p]) {
            const auto i = edge.first;
            degree.erase({edges[i].size(), i});
            edges[i].erase(p);
        }
        for (auto it = edges[p].begin(); it != edges[p].end(); ++it) {
            const auto i = it->first;
            const double l = it->second / d;
            lower.emplace_back(i, l);
            diagonal[i] -= l * it->second;
            for (auto next = std::next(it); next != edges[p].end(); ++next) {
                const auto j = next->first;
                edges[j][i] = (edges[i][j] -= l * next->second);
            }
        }
        for (const auto &edge : edges[p])
            degree.emplace(edges[edge.first].size(), edge.first);
        edges[p].clear();
    }
}

// Numerical refactorisation on a verified graph. The filled lower array
// doubles as the active matrix. Each pair lives in the earlier pivot's
// column. Binary search avoids storing an index per elimination operation.
NativeLocalSchur::Factor::Factor(std::size_t domain, const NativeLocalBlock &block,
                                 const NativeSymbolicCache::Pattern &pattern)
{
    const auto n = block.interior;
    std::vector<std::size_t> rank(n);
    std::vector<double> diagonal(n);
    pivots.reserve(n);
    lower.reserve(pattern.rows.size());
    for (auto row : pattern.rows)
        lower.emplace_back(row, 0.);
    for (std::size_t k = 0; k < n; ++k)
        rank[pattern.order[k]] = k;
    const auto slot = [&](std::size_t i, std::size_t j) -> double & {
        if (rank[i] > rank[j])
            std::swap(i, j);
        const auto first = pattern.rows.begin() + pattern.offsets[rank[i]];
        const auto last = pattern.rows.begin() + pattern.offsets[rank[i] + 1];
        const auto pos = std::lower_bound(first, last, j);
        if (pos == last || *pos != j)
            throw std::logic_error("missing symbolic factor entry");
        return lower[pos - pattern.rows.begin()].second;
    };
    for (std::size_t i = 0; i < n; ++i)
        for (const auto &entry : block.rows[i].upper) {
            if (entry.first == i)
                diagonal[i] = entry.second;
            else if (entry.first < n && entry.second != 0.)
                slot(i, entry.first) = entry.second;
        }

    const auto original = diagonal;
    for (std::size_t k = 0; k < n; ++k) {
        const auto p = pattern.order[k];
        const double d = diagonal[p];
        checkPivot(domain, block, p, d, original[p]);
        pivots.push_back({p, pattern.offsets[k], d});
        const auto end = pattern.offsets[k + 1];
        // Preserve the fresh path's rank-one update order. Entries after
        // t in this column still contain their unscaled matrix values.
        for (auto t = pattern.offsets[k]; t < end; ++t) {
            const auto i = lower[t].first;
            const double l = lower[t].second / d;
            diagonal[i] -= l * lower[t].second;
            for (auto u = t + 1; u < end; ++u)
                slot(i, lower[u].first) -= l * lower[u].second;
            lower[t].second = l;
        }
    }
}

// Row-major panel, addressed by original local row throughout LDL^T.
void NativeLocalSchur::solvePanel(std::vector<double> &values, std::size_t width) const
{
    const auto &pivots = numeric->pivots;
    const auto &lower = numeric->lower;
    const auto end = [&](std::size_t k) {
        return k + 1 == pivots.size() ? lower.size() : pivots[k + 1].offset;
    };
    const auto subtract = [&](std::size_t i, std::size_t j, double l) {
        for (std::size_t c = 0; c < width; ++c)
            values[i * width + c] -= l * values[j * width + c];
    };
    for (std::size_t k = 0; k < pivots.size(); ++k) {
        const auto &p = pivots[k];
        for (auto t = p.offset; t < end(k); ++t)
            subtract(lower[t].first, p.row, lower[t].second);
    }
    for (std::size_t k = pivots.size(); k-- > 0;) {
        const auto &p = pivots[k];
        for (std::size_t c = 0; c < width; ++c)
            values[p.row * width + c] /= p.diagonal;
        for (auto t = p.offset; t < end(k); ++t)
            subtract(p.row, lower[t].first, lower[t].second);
    }
    checkFinite(values);
}

std::vector<double> NativeLocalSchur::solveInterior(std::vector<double> rhs) const
{
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
    if (local) return local->solve(std::move(rhs));
#endif
    if (rhs.size() != numeric->pivots.size())
        throw std::invalid_argument("wrong local interior RHS size");
    solvePanel(rhs, 1);
    return rhs;
}

NativeLocalSchur::NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                                   std::size_t panelWidth, bool implicit, NativeSymbolicCache *symbolic,
                                   NativeLocalTimings *timings)
    : NativeLocalSchur(domain, block, panelWidth, nullptr, implicit, symbolic, timings)
{}

std::vector<double> NativeLocalSchur::condenseLoad(const NativeLocalBlock &block) const
{
    const auto n = block.interior;
    const auto b = block.rows.size() - n;
    std::vector<double> q(n), load(b);
    for (std::size_t i = 0; i < block.rows.size(); ++i) {
        const double value = block.rows[i].rhs;
        if (!std::isfinite(value))
            throw std::invalid_argument("non-finite local load");
        (i < n ? q[i] : load[i - n]) = value;
    }
    if (n && b) {
        solvePanel(q, 1);
        for (std::size_t i = 0; i < n; ++i)
            for (const auto &entry : block.rows[i].upper)
                if (entry.first >= n)
                    load[entry.first - n] -= entry.second * q[i];
        checkFinite(load);
    }
    return load;
}

NativeLocalSchur::NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                                   std::size_t panelWidth, std::shared_ptr<const Factor> existing,
                                   bool implicit, NativeSymbolicCache *symbolic,
                                   NativeLocalTimings *timings)
    : numeric(std::move(existing))
{
    const auto n = block.interior;
    const auto count = block.rows.size();
    if (!panelWidth || n > count || block.nodes.size() != count)
        throw std::invalid_argument("invalid local block dimensions or panel width");
    const auto b = count - n;
    if (!implicit && b && b >= std::numeric_limits<std::size_t>::max() / b)
        throw std::length_error("local Schur block too large");
    traceSize = implicit ? 0 : b;
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
    if (symbolic && symbolic->gram) {
        if (implicit || numeric)
            throw std::logic_error("sparse Gram requires explicit Newton elimination");
        NativeLocalTimings elapsed;
        local = std::make_shared<NativeLocalCholesky>(CHOLMOD_METIS, true);
        auto &analysis = symbolic->analyses[domain];
        auto result = local->condense(block, 0, packed, reduced, elapsed, &analysis, symbolic->study);
        reusedPattern = !result.analyses;
        patternBytes = analysis->bytes();
        factorTime = result.setup + result.factor;
        if (timings) {
            elapsed.analysis = result.setup;
            elapsed.numeric = result.factor;
            *timings = elapsed;
        }
        localEntries = result.factorEntries;
        // Stored simplicial values, row indices and column metadata.
        localBytes = result.factorSlots * (sizeof(double) + sizeof(int)) + (6*n + 5)*sizeof(int);
        return;
    }
#endif
    packed.resize(offset(traceSize));
    std::vector<std::vector<Entry>> coupling(traceSize);
    for (std::size_t i = 0; i < count; ++i) {
        const auto &row = block.rows[i];
        for (const auto &entry : row.upper) {
            const auto j = entry.first;
            if (j < i || j >= count || !std::isfinite(entry.second))
                throw std::invalid_argument("invalid local upper triangle");
            if (implicit)
                continue;
            if (i >= n)
                packed[offset(j - n) + i - n] = entry.second;
            else if (j >= n)
                coupling[j - n].emplace_back(i, entry.second);
        }
    }

    if (!numeric) {
        const auto start = std::chrono::steady_clock::now();
        if (symbolic && n) {
            NativeSymbolicCache::Pattern key(block);
            const auto it = symbolic->domains.find(domain);
            if (it != symbolic->domains.end() && it->second->nodes == key.nodes &&
                it->second->edges == key.edges) {
                numeric = std::make_shared<Factor>(domain, block, *it->second);
                reusedPattern = true;
                patternBytes = it->second->bytes();
            } else {
                // A miss uses the original combined symbolic/numeric
                // algorithm. Save only its structural output.
                numeric = std::make_shared<Factor>(domain, block);
                key.order.reserve(n);
                key.offsets.reserve(n + 1);
                key.rows.reserve(numeric->lower.size());
                for (const auto &pivot : numeric->pivots) {
                    key.order.push_back(pivot.row);
                    key.offsets.push_back(pivot.offset);
                }
                key.offsets.push_back(numeric->lower.size());
                for (const auto &entry : numeric->lower)
                    key.rows.push_back(entry.first);
                patternBytes = key.bytes();
                symbolic->domains[domain] = std::make_shared<const NativeSymbolicCache::Pattern>(std::move(key));
            }
        } else {
            numeric = std::make_shared<Factor>(domain, block);
        }
        factorTime = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
    using Clock = std::chrono::steady_clock;
    Clock::time_point start;
    if (timings) start = Clock::now();
    reduced = condenseLoad(block);
    if (timings) timings->load = std::chrono::duration<double>(Clock::now() - start).count();
    if (implicit || !n || !b)
        return;

    // S = Kbb - Kib^T solve(Kii, Kib). Discard each solved panel.
    std::vector<double> work;
    if (std::min(b, panelWidth) > work.max_size() / n)
        throw std::length_error("local Schur panel too large");
    panelSize = n * std::min(b, panelWidth);
    work.reserve(panelSize);
    for (std::size_t first = 0; first < b;) {
        const auto width = std::min(panelWidth, b - first);
        work.assign(n * width, 0.);
        for (std::size_t c = 0; c < width; ++c)
            for (const auto &entry : coupling[first + c])
                work[entry.first * width + c] = entry.second;
        if (timings) start = Clock::now();
        solvePanel(work, width);
        if (timings) {
            const auto now = Clock::now();
            timings->panel += std::chrono::duration<double>(now - start).count();
            start = now;
        }
        for (std::size_t c = 0; c < width; ++c)
            for (std::size_t i = 0; i <= first + c; ++i)
                for (const auto &entry : coupling[i])
                    packed[offset(first + c) + i] -= entry.second * work[entry.first * width + c];
        if (timings) timings->update += std::chrono::duration<double>(Clock::now() - start).count();
        first += width;
    }
    checkFinite(packed);
}

double NativeLocalSchur::coefficient(std::size_t i, std::size_t j) const
{
    if (i >= traceSize || j >= traceSize)
        throw std::out_of_range("invalid local trace index");
    return packed[offset(std::max(i, j)) + std::min(i, j)];
}

} // namespace femm
