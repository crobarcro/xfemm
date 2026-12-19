#ifndef FEMM_NATIVELOCALSCHUR_H
#define FEMM_NATIVELOCALSCHUR_H

#include "NativeLocalBlock.h"

#include <memory>

namespace femm {

// Diagnostic real SPD interior factorisation. All indices presented to the
// caller stay in the original local order, independent of pivot order.
class NativeLocalSchur {
public:
    NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                     std::size_t panelWidth = 32, bool implicit = false);

    double coefficient(std::size_t i, std::size_t j) const;
    const std::vector<double> &load() const { return reduced; }
    std::vector<double> solveInterior(std::vector<double> rhs) const;

    // After scattering S and g, only the triangular solve is needed.
    void releaseTrace() {
        traceSize = 0;
        std::vector<double>().swap(packed);
        std::vector<double>().swap(reduced);
    }
    std::size_t factorBytes() const {
        return numeric->pivots.size() * sizeof(Pivot) + numeric->lower.size() * sizeof(Entry);
    }
    std::size_t factorEntries() const { return numeric->pivots.size() + numeric->lower.size(); }
    std::size_t packedBytes() const { return packed.size() * sizeof(double); }
    std::size_t panelBytes() const { return panelSize * sizeof(double); }
    double factorSeconds() const { return factorTime; }

private:
    struct Pivot {
        std::size_t row, offset;
        double diagonal;
    };
    using Entry = std::pair<std::size_t, double>;
    struct Factor {
        Factor(std::size_t domain, const NativeLocalBlock &block);
        std::vector<Pivot> pivots;
        std::vector<Entry> lower;
    };
    std::shared_ptr<const Factor> numeric;
    std::size_t traceSize = 0;
    std::vector<double> packed, reduced;
    std::size_t panelSize = 0;
    double factorTime = 0.;

    // Only the cache may supply an already verified Kii factor.
    friend class NativeBlockCache;
    NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                     std::size_t panelWidth, std::shared_ptr<const Factor> existing, bool implicit);
    std::vector<double> condenseLoad(const NativeLocalBlock &block) const;
    void solvePanel(std::vector<double> &values, std::size_t width) const;
};

} // namespace femm
#endif
