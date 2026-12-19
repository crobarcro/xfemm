#ifndef FEMM_NATIVERETAINEDSYSTEM_H
#define FEMM_NATIVERETAINEDSYSTEM_H

#include "NativeLocalSchur.h"
#include "linsolve/LinearSystemBackend.h"

#include <map>
#include <memory>
#include <tuple>

namespace femm {

enum class NativeRecovery { None, KeepFactors, Refactor };

// Values are unscaled trace unknowns. The recovered field, if requested,
// goes directly into the full system in its own solver ordering.
struct NativeRetainedResult {
    std::vector<int> fullRows;
    std::vector<double> values;
    std::size_t upperEntries = 0;
    bool recovered = false;
    std::size_t recoveryPayloadBytes = 0;
    double recoverySeconds = 0., checkSeconds = 0.;
    double interiorResidual = 0., fullResidual = 0.;
    int iterations = 0;
    double residual = 0., assemblySeconds = 0., solveSeconds = 0., schurSeconds = 0.;
};

// The caller maps logical nodes to full solver rows. Only this class
// translates full rows to the compact numbering used by the second solve.
class NativeRetainedSystem {
public:
    NativeRetainedSystem(std::size_t fieldCount, std::vector<int> retainedRows,
                         NativeRecovery recovery = NativeRecovery::None);
    bool recovering() const { return policy != NativeRecovery::None; }
    void add(int row, int column, double value);
    void addLoad(int row, double value);
    void addBlock(std::size_t domain, const NativeLocalBlock &block,
                  const std::vector<int> &trace, std::vector<int> privateRows = {});
    void prescribe(int row, double value);
    void constrain(int a, int b, bool anti);
    NativeRetainedResult solve(LinearSystemBackend<double> &backend, double precision,
                               LinearSystemBackend<double> *field = nullptr);

private:
    struct RecoveryBlock {
        struct Coupling {
            std::size_t local;
            int traceRow;
            double value;
        };
        std::size_t domain;
        std::vector<int> rows;
        std::vector<double> rhs;
        std::vector<Coupling> coupling;
        std::unique_ptr<NativeLocalSchur> factor;
        NativeLocalBlock interior;
    };
    NativeRecovery policy;
    std::vector<RecoveryBlock> recoveryBlocks;
    void recover(NativeRetainedResult &result, LinearSystemBackend<double> &field) const;
    int index(int row) const;
    void reserveSignedEdges();
    std::vector<int> full, compact;
    std::vector<std::vector<std::pair<int, double>>> upper;
    std::vector<double> load;
    std::map<int, double> fixed;
    std::vector<std::tuple<int, int, bool>> pairs;
    double schurSeconds = 0.;
};

} // namespace femm
#endif
