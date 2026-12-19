#include "NativeLocalSchur.h"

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

} // namespace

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
        if (!std::isfinite(d) || d <= 64 * std::numeric_limits<double>::epsilon() * std::abs(original[p]))
            failedPivot(domain, block, p, d);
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
    if (rhs.size() != numeric->pivots.size())
        throw std::invalid_argument("wrong local interior RHS size");
    solvePanel(rhs, 1);
    return rhs;
}

NativeLocalSchur::NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                                   std::size_t panelWidth, bool implicit)
    : NativeLocalSchur(domain, block, panelWidth, nullptr, implicit)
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
                                   bool implicit)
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
        numeric = std::make_shared<Factor>(domain, block);
        factorTime = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
    reduced = condenseLoad(block);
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
        solvePanel(work, width);
        for (std::size_t c = 0; c < width; ++c)
            for (std::size_t i = 0; i <= first + c; ++i)
                for (const auto &entry : coupling[i])
                    packed[offset(first + c) + i] -= entry.second * work[entry.first * width + c];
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
