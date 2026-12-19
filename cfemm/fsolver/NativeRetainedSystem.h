#ifndef FEMM_NATIVERETAINEDSYSTEM_H
#define FEMM_NATIVERETAINEDSYSTEM_H

#include "NativeLocalBlock.h"
#include "linsolve/LinearSystemBackend.h"

#include <map>
#include <tuple>

namespace femm {

// Diagnostic only. Values are unscaled solver unknowns, never a full field.
struct NativeRetainedResult {
    std::vector<int> fullRows;
    std::vector<double> values;
    std::size_t upperEntries = 0;
    int iterations = 0;
    double residual = 0., assemblySeconds = 0., solveSeconds = 0., schurSeconds = 0.;
};

// The caller maps logical nodes to full solver rows. Only this class
// translates full rows to the compact numbering used by the second solve.
class NativeRetainedSystem {
public:
    NativeRetainedSystem(std::size_t fieldCount, std::vector<int> retainedRows);
    void add(int row, int column, double value);
    void addLoad(int row, double value);
    void addBlock(std::size_t domain, const NativeLocalBlock &block,
                  const std::vector<int> &trace);
    void prescribe(int row, double value);
    void constrain(int a, int b, bool anti);
    NativeRetainedResult solve(LinearSystemBackend<double> &backend, double precision);

private:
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
