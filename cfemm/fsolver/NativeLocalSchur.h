#ifndef FEMM_NATIVELOCALSCHUR_H
#define FEMM_NATIVELOCALSCHUR_H

#include "NativeLocalBlock.h"

namespace femm {

// Diagnostic real SPD interior factorisation. All indices presented to the
// caller stay in the original local order, independent of pivot order.
class NativeLocalSchur {
public:
    NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                     std::size_t panelWidth = 32);

    double coefficient(std::size_t i, std::size_t j) const;
    const std::vector<double> &load() const { return reduced; }
    std::vector<double> solveInterior(std::vector<double> rhs) const;

    // After scattering S and g, only the triangular solve is needed.
    void releaseTrace() {
        std::vector<double>().swap(packed);
        std::vector<double>().swap(reduced);
    }
    std::size_t factorBytes() const {
        return pivots.size() * sizeof(Pivot) + lower.size() * sizeof(Entry);
    }
    std::size_t factorEntries() const { return pivots.size() + lower.size(); }
    std::size_t packedBytes() const { return packed.size() * sizeof(double); }
    std::size_t panelBytes() const { return panelSize * sizeof(double); }
    double factorSeconds() const { return factorTime; }

private:
    struct Pivot {
        std::size_t row, offset;
        double diagonal;
    };
    using Entry = std::pair<std::size_t, double>;
    std::vector<Pivot> pivots;
    std::vector<Entry> lower;
    std::vector<double> packed, reduced;
    std::size_t panelSize = 0;
    double factorTime = 0.;

    void factor(std::size_t domain, const NativeLocalBlock &block);
    void solvePanel(std::vector<double> &values, std::size_t width) const;
};

} // namespace femm
#endif
