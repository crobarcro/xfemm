#ifndef FEMM_NATIVEPARTITIONCHANGES_H
#define FEMM_NATIVEPARTITIONCHANGES_H

#include "NativeLocalBlock.h"
#include "mesh/ElementPartition.h"

#include <map>
#include <memory>
#include <string>

namespace femm {

/** Exact changes since the last successful diagnostic solve with this plan.
 * Keys are volume owners, including ElementPartition::Global if present.
 * Global rows have no private factor. A cold report marks dependencies
 * invalid and has no motion counts. */
struct NativePartitionChanges {
    struct Domain {
        std::size_t movedNodes = 0, touchedElements = 0;
        // layout covers both the gather map and the private/trace split.
        bool layout = false, interiorPattern = false;
        bool ii = false, ib = false, bb = false;
        bool interiorLoad = false, traceLoad = false;

        bool factorInvalid() const { return layout || ii; }
        bool schurInvalid() const { return factorInvalid() || ib || bb; }
        // Before global constraints. A change confined to Kbb leaves
        // fb - Kbi inv(Kii) fi unchanged.
        bool loadInvalid() const { return factorInvalid() || ib || interiorLoad || traceLoad; }
    };
    bool cold = true, interfaceChanged = true, pointLoadsChanged = true, prescribedChanged = true;
    std::size_t movedNodes = 0;
    std::map<std::size_t, Domain> domains;
};

namespace detail {
// Opt-in scratch only. Take ownership of the sparse L3 blocks after
// scatter. No expanded connectivity or per-element history is needed.
struct NativePartitionSnapshot {
    std::shared_ptr<const mesh::LogicalMeshView> view;
    std::map<std::size_t, NativeLocalBlock> blocks;
    std::map<std::string, std::pair<double, double>> angles;
    std::vector<std::pair<int, double>> pointLoads, prescribed;
    NativePartitionChanges compare(const mesh::ElementPartition &plan,
                                   const NativePartitionSnapshot *previous);
};
} // namespace detail
} // namespace femm
#endif
