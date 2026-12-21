#ifndef FEMM_NATIVELOCALBLOCK_H
#define FEMM_NATIVELOCALBLOCK_H

#include "mesh/RawMesh.h"

#include <algorithm>
#include <stdexcept>
#include <utility>
#include <vector>

namespace femm {

// Unconstrained symmetric upper triangle. Logical IDs are sorted within
// each part, private rows first, then retained (including prescribed) rows.
struct NativeLocalBlock {
    struct Row {
        double rhs = 0.;
        std::vector<std::pair<std::size_t, double>> upper;

        void add(std::size_t column, double value)
        {
            for (auto &entry : upper) {
                if (entry.first == column) {
                    entry.second += value;
                    return;
                }
            }
            upper.emplace_back(column, value);
        }
    };

    std::size_t interior = 0;
    std::vector<mesh::MeshIndex> nodes;
    std::vector<Row> rows;

    std::size_t index(mesh::MeshIndex node, bool retained) const
    {
        const auto split = nodes.begin() + interior;
        const auto end = retained ? nodes.end() : split;
        const auto it = std::lower_bound(retained ? split : nodes.begin(), end, node);
        if (it == end || *it != node)
            throw std::logic_error("missing local field row");
        return it - nodes.begin();
    }
};

} // namespace femm
#endif
