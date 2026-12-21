#include "NativePartitionChanges.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace femm {
namespace detail {
namespace {
using Domain = NativePartitionChanges::Domain;

// Match L7's exact sparse upper triangle, including structural zeros.
// Compare columns separately from coefficients for symbolic dependencies.
void compareBlock(NativeLocalBlock &block, const NativeLocalBlock *old, Domain &change)
{
    change.layout = !old || block.interior != old->interior || block.nodes != old->nodes;
    if (change.layout) {
        change.interiorPattern = change.ii = change.ib = change.bb = true;
        change.interiorLoad = change.traceLoad = true;
    }
    for (std::size_t i = 0; i < block.rows.size(); ++i) {
        auto &row = block.rows[i];
        auto &entries = row.upper;
        if (!std::isfinite(row.rhs))
            throw std::invalid_argument("nonfinite partition load");
        for (const auto &entry : entries)
            if (entry.first < i || entry.first >= block.rows.size() || !std::isfinite(entry.second))
                throw std::invalid_argument("invalid partition coefficient");
        std::sort(entries.begin(), entries.end());
        if (change.layout)
            continue;
        const auto &prior = old->rows[i];
        if (prior.rhs != row.rhs)
            (i < block.interior ? change.interiorLoad : change.traceLoad) = true;
        const auto split = [&](const auto &rowEntries) {
            return std::lower_bound(rowEntries.begin(), rowEntries.end(), block.interior,
                [](const auto &entry, std::size_t column) { return entry.first < column; });
        };
        const auto &previous = prior.upper;
        if (i >= block.interior) {
            change.bb |= previous != entries;
            continue;
        }
        const auto a = split(previous), b = split(entries);
        change.interiorPattern |= !std::equal(previous.cbegin(), a, entries.cbegin(), b,
            [](const auto &x, const auto &y) { return x.first == y.first; });
        change.ii |= !std::equal(previous.cbegin(), a, entries.cbegin(), b);
        change.ib |= !std::equal(a, previous.cend(), b, entries.cend());
    }
}
} // namespace

NativePartitionChanges NativePartitionSnapshot::compare(
    const mesh::ElementPartition &plan, const NativePartitionSnapshot *previous)
{
    NativePartitionChanges result;
    result.cold = !previous || !plan.compatible(*previous->view);
    std::vector<unsigned char> moved;
    if (!result.cold) {
        const auto &before = previous->view->identities();
        const auto &after = view->identities();
        result.interfaceChanged = before.interfaceTopology != after.interfaceTopology ||
            before.interfaceData != after.interfaceData || angles != previous->angles;
        result.pointLoadsChanged = pointLoads != previous->pointLoads;
        result.prescribedChanged = prescribed != previous->prescribed;
        if (view != previous->view) {
            moved.resize(view->nodeCount());
            for (mesh::MeshIndex i = 0; i < moved.size(); ++i) {
                double x, y, u, v;
                previous->view->nodeCoordinates(i, x, y);
                view->nodeCoordinates(i, u, v);
                moved[i] = x != u || y != v;
                result.movedNodes += moved[i];
            }
        }
    }
    for (auto &item : blocks) {
        auto &domain = result.domains[item.first];
        if (result.movedNodes)
            for (auto node : item.second.nodes)
                domain.movedNodes += moved.at(node);
        compareBlock(item.second, result.cold ? nullptr : &previous->blocks.at(item.first), domain);
    }
    // A welded corner has one canonical position but affects every incident
    // owner, including explicitly uncondensed air. Walk actual element ranges.
    if (result.movedNodes) {
        for (const auto &range : plan.ranges()) {
            auto &domain = result.domains.at(range.owner);
            if (!domain.movedNodes) continue;
            for (auto e = range.first; e < range.end; ++e) {
                const auto nodes = view->elementNodes(e);
                if (moved[nodes[0]] || moved[nodes[1]] || moved[nodes[2]])
                    ++domain.touchedElements;
            }
        }
    }
    return result;
}

} // namespace detail
} // namespace femm
