#ifndef XFEMM_NATIVE_DOF_PARTITION_H
#define XFEMM_NATIVE_DOF_PARTITION_H

#include "CBoundaryProp.h"
#include "CPointProp.h"
#include "mesh/ElementPartition.h"

#include <cstdint>
#include <stdexcept>
#include <vector>

namespace femm {

/** Per-analysis ownership of welded logical DOFs. Only the partition
 * experiment allocates these arrays. Reclassify against the current
 * resolved interface and boundary data even if the volume ranges survive. */
class NativeDofPartition {
public:
    enum Reason : std::uint8_t {
        Shared = 1, GlobalElement = 2, SignedPair = 4, AirGap = 8,
        Prescribed = 16, PointSource = 32
    };

    NativeDofPartition(const mesh::LogicalMeshView &view, const mesh::ElementPartition &plan,
                       const std::vector<CMPointProp> &points,
                       const std::vector<CMBoundaryProp> &lines)
        : m_owner(view.nodeCount(), mesh::ElementPartition::Global), m_reasons(view.nodeCount())
    {
        using mesh::ElementPartition;
        if (!plan.compatible(view))
            throw std::invalid_argument("element partition does not match logical connectivity");

        // An incidence scan also catches domains touching only at a corner.
        for (const auto &range : plan.ranges()) {
            for (auto e = range.first; e < range.end; ++e) {
                const auto nodes = view.elementNodes(e);
                const auto markers = view.elementEdgeMarkers(e);
                for (int j = 0; j < 3; ++j) {
                    const auto node = nodes[j];
                    auto &owner = m_owner.at(node);
                    if (range.owner == ElementPartition::Global)
                        retain(node, GlobalElement);
                    else if (owner == ElementPartition::Global)
                        owner = range.owner;
                    else if (owner != range.owner)
                        retain(node, Shared);

                    // Native marker encoding. Mixed edges remain local.
                    if (markers[j] > -2)
                        continue;
                    const auto side = static_cast<std::size_t>(-(markers[j] + 2));
                    if (side >= lines.size())
                        throw std::invalid_argument("unknown partition boundary marker");
                    const auto format = lines[side].BdryFormat;
                    if (format == 0) {
                        retain(node, Prescribed);
                        retain(nodes[(j + 1) % 3], Prescribed);
                    } else if (format != 2 && (format < 4 || format > 7)) {
                        throw std::invalid_argument("unsupported partition boundary condition");
                    }
                }
            }
        }
        for (const auto &pair : view.periodicConstraints()) {
            retain(pair.first, SignedPair);
            retain(pair.second, SignedPair);
        }
        // Include dormant support, even zero-weight samples. A later AGE
        // update may slide onto either ring anywhere around the machine.
        for (const auto &gap : view.airGaps()) {
            for (const auto &sample : gap.innerRing)
                retain(sample.node, AirGap);
            for (const auto &sample : gap.outerRing)
                retain(sample.node, AirGap);
            for (auto node : gap.nodeIndices)
                retain(node, AirGap);
            for (const auto &quad : gap.quadraturePoints)
                for (auto node : quad.nodes)
                    retain(node, AirGap);
        }
        for (mesh::MeshIndex node = 0; node < view.nodeCount(); ++node) {
            if (m_owner[node] == ElementPartition::Global && !(m_reasons[node] & GlobalElement))
                throw std::invalid_argument("unreferenced partition field node");
            const auto marker = view.nodeBoundaryMarker(node);
            if (marker > 1) {
                const auto index = static_cast<std::size_t>(marker - 2);
                if (index >= points.size())
                    throw std::invalid_argument("unknown partition point marker");
                const auto &source = points[index].J;
                retain(node, source.re == 0. && source.im == 0. ? Prescribed : PointSource);
            }
            if (m_reasons[node]) {
                m_owner[node] = ElementPartition::Global;
                ++m_retained;
            }
        }
    }

    std::size_t retainedCount() const { return m_retained; }
    std::size_t interiorCount() const { return m_owner.size() - m_retained; }
    std::uint8_t reasons(mesh::MeshIndex node) const { return m_reasons.at(node); }
    /** Global for retained nodes, otherwise the unique volume owner. */
    std::size_t owner(mesh::MeshIndex node) const { return m_owner.at(node); }

private:
    void retain(mesh::MeshIndex node, Reason reason) { m_reasons.at(node) |= reason; }
    std::vector<std::size_t> m_owner;
    std::vector<std::uint8_t> m_reasons;
    std::size_t m_retained = 0;
};

} // namespace femm
#endif
