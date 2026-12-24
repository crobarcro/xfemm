#ifndef FEMM_NATIVERETAINEDSYSTEM_H
#define FEMM_NATIVERETAINEDSYSTEM_H

#include "NativeLocalSchur.h"
#include "linsolve/LinearSystemBackend.h"

#include <functional>
#include <map>
#include <memory>
#include <tuple>

namespace femm {

enum class NativeRecovery { None, KeepFactors, Refactor, Implicit };

// O2 diagnostics. Per-lane times include private factor and Schur work,
// not serial insertion. The caller runs the first lane.
struct NativePairStatistics {
    std::size_t pairs = 0;
    double callerSeconds = 0., helperSeconds = 0., imbalanceSeconds = 0.;
};

struct NativeReuseStatistics {
    NativePairStatistics workers;
    NativeLocalTimings phases;
    // Actual lookup source for each cached, nonempty interior. Owner IDs
    // explain hits but never participate in numerical equivalence.
    enum class Source { Built, SameOwner, OtherOwner, WithinSolve, NotRequested };
    struct Decision {
        Source factor, schur;
    };
    std::map<std::size_t, Decision> decisions;
    std::size_t factorBuilds = 0, factorHits = 0;
    std::size_t symbolicBuilds = 0, symbolicHits = 0, symbolicBytes = 0;
    std::size_t schurBuilds = 0, schurHits = 0, withinSolveHits = 0;
    std::size_t loadBuilds = 0, factorEntries = 0;
    double factorSeconds = 0.;
    std::size_t keyBytes = 0, factorBytes = 0, schurBytes = 0;
};

// One generation of exact local operators. No global IDs, RHS or trace
// solutions survive a solve. Kii and the remaining entries have separate
// keys so a change to a trace coupling need not invalidate the factor.
class NativeBlockCache {
    friend class NativeRetainedSystem;
    struct Key {
        std::vector<std::size_t> ends;
        std::vector<std::pair<std::size_t, double>> entries;
        bool operator<(const Key &other) const {
            return std::tie(ends, entries) < std::tie(other.ends, other.entries);
        }
        std::size_t bytes() const {
            return ends.size() * sizeof(std::size_t) + entries.size() * sizeof(entries.front());
        }
        void finishRow();
    };
    using Operator = std::shared_ptr<const NativeLocalSchur>;
    using Traces = std::map<Key, Operator>;
    std::map<Key, Traces> groups;
    // Aliases into this generation only. A shared factor can have several
    // distinct trace operators and each can serve multiple owners.
    std::map<std::size_t, Operator> owners;
    Operator acquire(std::size_t domain, const NativeLocalBlock &block,
                     const NativeBlockCache &previous, NativeReuseStatistics &stats,
                     std::vector<double> &load, bool implicit);
};

// Values are unscaled trace unknowns. The recovered field, if requested,
// goes directly into the full system in its own solver ordering.
struct NativeImplicitStatistics {
    std::size_t applications = 0, localSolves = 0, preconditionerSolves = 0;
    std::size_t preconditionerBytes = 0, workspaceBytes = 0;
    double applySeconds = 0., preconditionerSeconds = 0., setupSeconds = 0.;
    double discardedSeconds = 0., snapshotSeconds = 0.;
};

namespace trace { class Direct; }

// Exact Newton diagnostic. The block and its elimination terms are
// borrowed until the observer returns, before scattering into the trace.
using NativeSchurObserver = std::function<void(std::size_t, const NativeLocalBlock &,
                                               const NativeLocalSchur &)>;

struct NativeTraceStatistics {
    std::size_t analyses = 0, factors = 0, slots = 0;
    double conversionSeconds = 0., analysisSeconds = 0., factorSeconds = 0., solveSeconds = 0.;
};

struct NativeRetainedResult {
    NativeTraceStatistics direct;
    NativeImplicitStatistics implicit;
    std::size_t upperBytes = 0;
    std::vector<int> fullRows;
    std::vector<double> values;
    std::size_t upperEntries = 0;
    NativeReuseStatistics reuse;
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
                         NativeRecovery recovery = NativeRecovery::None,
                         NativeBlockCache *cache = nullptr);
    // Publish only after the original constrained equations pass.
    void commitReuse();
    bool recovering() const { return policy != NativeRecovery::None; }
    void add(int row, int column, double value);
    void addLoad(int row, double value);
    void addBlock(std::size_t domain, const NativeLocalBlock &block,
                  const std::vector<int> &trace, std::vector<int> privateRows = {});
    // Unconstrained operator in sorted retained order, for action checks.
    std::vector<double> apply(const std::vector<double> &x) const;
    void prescribe(int row, double value);
    void constrain(int a, int b, bool anti);
    // M1 diagnostic. Owners use full solver order and ElementPartition::Global.
    // Recover the solution of the given RHS (field or increment) into field.
    // For hybrid solves, linear is scratch space local to one Newton
    // attempt. Only exact private operators may survive between steps.
    static NativeRetainedResult solveNewtonStep(
        LinearSystemBackend<double> &field, LinearSystemBackend<double> &trace,
        const std::vector<std::size_t> &owners, double precision,
        NativeSymbolicCache *symbolic = nullptr, NativeBlockCache *linear = nullptr,
        const std::vector<double> *fullSeed = nullptr, bool twoWorkers = false,
        trace::Direct *cholesky = nullptr, const NativeSchurObserver &observe = {});
    NativeRetainedResult solve(LinearSystemBackend<double> &backend, double precision,
                               LinearSystemBackend<double> *field = nullptr,
                               const std::vector<double> *fullSeed = nullptr,
                               trace::Direct *cholesky = nullptr);

private:
    friend class NativeLaggedNewton;
    static NativeRetainedSystem extractNewton(LinearSystemBackend<double> &field,
        const std::vector<std::size_t> &owners, NativeSymbolicCache *symbolic, NativeBlockCache *linear,
        bool twoWorkers = false, const NativeSchurObserver &observe = {});
    void insertBlock(std::size_t domain, const NativeLocalBlock &block,
                     const std::vector<int> &trace, std::vector<int> privateRows,
                     std::shared_ptr<NativeLocalSchur> fresh);
    std::vector<int> coalesceUpper();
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
        std::shared_ptr<const NativeLocalSchur> factor;
        NativeLocalBlock interior;
    };
    NativeRecovery policy;
    NativeSchurObserver observeSchur;
    NativeBlockCache *previous;
    NativeSymbolicCache *symbolicCache = nullptr; // only the Newton extraction path
    bool recovered = false;
    NativeBlockCache next;
    NativeReuseStatistics reuse;
    std::vector<RecoveryBlock> recoveryBlocks;
    void recover(NativeRetainedResult &result, LinearSystemBackend<double> &field) const;
    int index(int row) const;
    void reserveSignedEdges();
    void multiply(const std::vector<double> &x, std::vector<double> &y,
                  NativeImplicitStatistics &stats) const;
    NativeRetainedResult solveImplicit(double precision, const std::vector<double> *fullSeed) const;
    std::vector<int> full, compact;
    std::vector<std::vector<std::pair<int, double>>> upper;
    std::vector<double> load;
    std::map<int, double> fixed;
    std::vector<std::tuple<int, int, bool>> pairs;
    double schurSeconds = 0.;
};

// Diagnostic full-space PCG. Construct once per Newton attempt from its
// first constrained tangent. Refresh only between PCG runs. No saved
// load or field participates in apply().
class NativeLaggedNewton {
public:
    NativeLaggedNewton(LinearSystemBackend<double> &first, const std::vector<std::size_t> &owners);
    NativeRetainedResult solve(LinearSystemBackend<double> &current, double precision,
                               const std::vector<double> *seed = nullptr, int maxIterations = 4000) const;
    // Bound a stale preconditioner trial. A restart uses the remaining
    // iteration budget with fresh factors and a new Krylov space.
    static constexpr int TrialLimit = 128;
    NativeRetainedResult solveNext(LinearSystemBackend<double> &current, double precision,
                                   const std::vector<std::size_t> &owners, int &discarded,
                                   int trialLimit = TrialLimit);
    std::size_t domains() const { return blocks.recoveryBlocks.size(); }
    std::size_t factorBytes() const { return bytes; }

private:
    std::vector<double> apply(const std::vector<double> &residual) const;
    NativeRetainedSystem blocks;
    std::unique_ptr<NativeLocalSchur> trace;
    std::size_t bytes = 0;
};

} // namespace femm
#endif
