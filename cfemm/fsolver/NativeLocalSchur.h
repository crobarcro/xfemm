#ifndef FEMM_NATIVELOCALSCHUR_H
#define FEMM_NATIVELOCALSCHUR_H

#include "NativeLocalBlock.h"

#include <map>
#include <memory>

namespace femm {

class NativeLocalCholesky;
struct NewtonRowPlan;

// Opt-in diagnostics for the exact, serial sparse Gram path only.
enum class GramStudy { Off, Split, Reach, Runs, Reserve, Indexed, Combined, FusedReach, TwoPass };
namespace trace { struct Analysis; }

// M3 keeps one immutable symbolic LDL^T plan per private domain. No
// coefficients, loads, trace couplings or numerical factors survive here.
class NativeSymbolicCache {
    friend class NativeLocalSchur;
    friend class NativeRetainedSystem;
    friend class FSolverAnalysisBackend;
    bool gram = false;
    GramStudy study = GramStudy::Off;
    std::shared_ptr<const NewtonRowPlan> rowPlan;
    std::map<std::size_t, std::shared_ptr<const trace::Analysis>> analyses;
    struct Pattern {
        std::vector<mesh::MeshIndex> nodes;
        std::vector<std::pair<std::size_t, std::size_t>> edges;
        // Filled columns in pivot order, with rows in original local order.
        std::vector<std::size_t> order, offsets, rows;

        explicit Pattern(const NativeLocalBlock &block);
        std::size_t bytes() const;
    };
    std::map<std::size_t, std::shared_ptr<const Pattern>> domains;
};

// Local solve and replay breakdown. Panel solve excludes scattering the sparse
// coupling, and update includes only the packed Schur subtraction.
struct NativeLocalTimings {
    double load = 0., panel = 0., update = 0.;
    double conversion = 0., gram = 0.;
    std::size_t forwardEntries = 0;
    double analysis = 0., numeric = 0.;
    double extraction = 0., insertion = 0., staging = 0.;
    double forward = 0., product = 0., layout = 0., scatter = 0., boundary = 0.;
    std::size_t visits = 0, products = 0, layoutBuilds = 0, layoutHits = 0, layoutBytes = 0;

    NativeLocalTimings &operator+=(const NativeLocalTimings &other) {
        load += other.load;
        panel += other.panel;
        update += other.update;
        conversion += other.conversion;
        gram += other.gram;
        forward += other.forward;
        product += other.product;
        layout += other.layout;
        scatter += other.scatter;
        boundary += other.boundary;
        visits += other.visits;
        products += other.products;
        layoutBuilds += other.layoutBuilds;
        layoutHits += other.layoutHits;
        if (other.layoutBytes > layoutBytes) layoutBytes = other.layoutBytes;
        forwardEntries += other.forwardEntries;
        analysis += other.analysis;
        numeric += other.numeric;
        extraction += other.extraction;
        insertion += other.insertion;
        staging += other.staging;
        return *this;
    }
};

// Diagnostic real SPD interior factorisation. All indices presented to the
// caller stay in the original local order, independent of pivot order.
class NativeLocalSchur {
public:
    NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                     std::size_t panelWidth = 32, bool implicit = false,
                     NativeSymbolicCache *symbolic = nullptr, NativeLocalTimings *timings = nullptr);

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
        if (local) return localBytes;
        return numeric->pivots.size() * sizeof(Pivot) + numeric->lower.size() * sizeof(Entry);
    }
    std::size_t factorEntries() const { return local ? localEntries : numeric->pivots.size() + numeric->lower.size(); }
    std::size_t packedBytes() const { return packed.size() * sizeof(double); }
    std::size_t panelBytes() const { return panelSize * sizeof(double); }
    bool symbolicHit() const { return reusedPattern; }
    std::size_t symbolicBytes() const { return patternBytes; }
    double factorSeconds() const { return factorTime; }

private:
    struct Pivot {
        std::size_t row, offset;
        double diagonal;
    };
    using Entry = std::pair<std::size_t, double>;
    struct Factor {
        Factor(std::size_t domain, const NativeLocalBlock &block);
        Factor(std::size_t domain, const NativeLocalBlock &block,
               const NativeSymbolicCache::Pattern &pattern);
        std::vector<Pivot> pivots;
        std::vector<Entry> lower;
    };
    std::shared_ptr<const Factor> numeric;
    std::shared_ptr<NativeLocalCholesky> local;
    std::size_t localBytes = 0, localEntries = 0;
    std::size_t traceSize = 0;
    std::vector<double> packed, reduced;
    std::size_t panelSize = 0;
    bool reusedPattern = false;
    std::size_t patternBytes = 0;
    double factorTime = 0.;

    // Only the cache may supply an already verified Kii factor.
    friend class NativeBlockCache;
    NativeLocalSchur(std::size_t domain, const NativeLocalBlock &block,
                     std::size_t panelWidth, std::shared_ptr<const Factor> existing, bool implicit,
                     NativeSymbolicCache *symbolic = nullptr, NativeLocalTimings *timings = nullptr);
    std::vector<double> condenseLoad(const NativeLocalBlock &block) const;
    void solvePanel(std::vector<double> &values, std::size_t width) const;
};

} // namespace femm
#endif
