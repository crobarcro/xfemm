#ifndef FEMM_MESH_ELEMENTPARTITION_H
#define FEMM_MESH_ELEMENTPARTITION_H

#include "LogicalMeshView.h"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace femm {
namespace mesh {

/** Complete, disjoint ownership of volume triangles in logical element order.
 * Domains may contain several ranges, including parts of different instances.
 * Only an explicit Global range leaves elements in the uncondensed system.
 * Boundary and AGE contributions are outside this volume partition. */
class ElementPartition {
public:
    static constexpr std::size_t Global = InvalidMeshIndex;

    struct Range {
        MeshIndex first;
        MeshIndex end; // exclusive
        std::size_t owner;
    };

    ElementPartition(const LogicalMeshView &view, std::vector<Range> ranges)
        : m_keys(view.identities()), m_count(view.elementCount())
    {
        if (!view.valid())
            throw std::invalid_argument("partition requires a valid logical view");
        std::sort(ranges.begin(), ranges.end(),
                  [](const Range &a, const Range &b) { return a.first < b.first; });
        MeshIndex cursor = 0;
        for (const auto &range : ranges) {
            if (range.first >= range.end || range.end > m_count)
                throw std::invalid_argument("invalid partition element range");
            if (range.first < cursor)
                throw std::invalid_argument("duplicate element ownership");
            if (range.first > cursor)
                throw std::invalid_argument("missing element ownership");
            if (!m_ranges.empty() && m_ranges.back().owner == range.owner)
                m_ranges.back().end = range.end;
            else
                m_ranges.push_back(range);
            cursor = range.end;
        }
        if (cursor != m_count)
            throw std::invalid_argument("missing trailing element ownership");
    }

    static ElementPartition byInstance(const LogicalMeshView &view,
                                       const std::vector<std::size_t> &owners)
    {
        if (!view.valid() || owners.size() != view.instanceCount())
            throw std::invalid_argument("expected an owner for each instance");
        std::vector<Range> ranges;
        for (std::size_t i = 0; i < owners.size(); ++i) {
            const auto first = view.elementFor(i, 0);
            const auto end = i + 1 == owners.size() ? view.elementCount() : view.elementFor(i + 1, 0);
            if (first != end)
                ranges.push_back({first, end, owners[i]});
        }
        return ElementPartition(view, std::move(ranges));
    }

    bool compatible(const LogicalMeshView &view) const {
        return view.valid() && m_count == view.elementCount() && m_keys.sameOrdering(view.identities());
    }

    const std::vector<Range> &ranges() const { return m_ranges; }

    std::size_t owner(MeshIndex element) const {
        if (element >= m_count)
            throw std::out_of_range("invalid partition element");
        return std::upper_bound(m_ranges.begin(), m_ranges.end(), element,
            [](MeshIndex e, const Range &r) { return e < r.end; })->owner;
    }

private:
    MeshIdentities m_keys;
    MeshIndex m_count;
    std::vector<Range> m_ranges;
};

} // namespace mesh
} // namespace femm
#endif
