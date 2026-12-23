#ifndef XFEMM_FSOLVERANALYSISBACKEND_H
#define XFEMM_FSOLVERANALYSISBACKEND_H

#include "AnalysisSession.h"
#include "NativePartitionChanges.h"
#include "fsolver.h"

#include <atomic>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>

namespace femm {

enum class BackendKind;

/** AnalysisSession adapter for the legacy magnetic FSolver engine.
 *
 * The imported mesh and its Cuthill--McKee numbering are owned by this
 * backend. Coordinate and interface changes can reuse numbering. The
 * optional linear partition diagnostic can share exact local operators.
 * Global linear systems are still rebuilt for every solve.
 */
class FSolverAnalysisBackend final : public AnalysisSolverBackend {
public:
    FSolverAnalysisBackend();
    ~FSolverAnalysisBackend() override;
    void setGeometryPending(bool pending) override { m_geometryPending = pending; }
    void configureNativeMethod(NativeMethod method,
                               std::shared_ptr<const mesh::ElementPartition> plan) override;
    /** Aggregate the successful attempt only. A negative residual is unmeasured. */
    struct NativeStatistics {
        bool coldRetry = false;
        std::size_t assemblies = 0, iterations = 0, retainedDofs = 0;
        std::size_t factorBuilds = 0, factorHits = 0, symbolicHits = 0, laggedBuilds = 0;
        std::size_t interfaceFactors = 0, gramPatterns = 0;
        double residual = -1.;
    };
    static bool newtonCholmodAvailable();
    NativeStatistics nativeStatistics() const;
    void invalidateResult() override;
    PreparationWork preparationWork() const override {
        return {m_orderings + m_nativeOrderingBuilds, m_topologyImports,
                m_coordinateRefreshes, m_orderingSeconds};
    }

    void synchronize(const ModelDefinition &, const SolveParameters &,
                     const PreparedAnalysis &, std::shared_ptr<const mesh::SolverMesh>,
                     std::uint64_t meshTopologyIdentity, Dirty rebuilt) override;
    void synchronizeNative(const ModelDefinition &, const SolveParameters &,
                           const PreparedAnalysis &,
                           std::shared_ptr<const mesh::LogicalMeshView>,
                           const std::vector<std::size_t> &,
                           const std::map<std::string, std::pair<double, double>> &,
                           Dirty rebuilt) override;
    TrialSolution solve(const ModelDefinition &, const SolveParameters &,
                        const PreparedAnalysis &) override;

    /** Test/diagnostic-only snapshot of the most recently assembled real
     * static system, BEFORE solve() modifies its RHS to hold the solution.
     * Matrix entries are stored once for the upper triangle, in backend DOF
     * numbering after Dirichlet, periodic and AGE constraints.
     */
    struct StaticAssemblySnapshot {
        struct Entry { int row = 0; int column = 0; double value = 0; };
        int dimension = 0;
        std::size_t capturedIterations = 0;
        std::vector<Entry> upperTriangle;
        std::vector<double> rhs;
    };

    /** Disabled by default. Captures the last nonlinear assembly as well. */
    void setStaticAssemblyCapture(bool enabled) { m_captureStaticAssembly = enabled; }
    const StaticAssemblySnapshot &staticAssemblySnapshot() const { return m_assemblySnapshot; }

    /** Write the most recently solved field in the legacy .ans format. */
    void writeSolution(const std::string &ansPath);

    /**
     * Solve the current prepared problem through the native compressed path,
     * iterating a logical view instead of the imported materialised mesh.
     * Supports planar magnetostatics including nonlinear materials, functional
     * magnetisation and AGE boundaries. Non-planar, harmonic and previous-
     * solution problems are not supported. On success nativeSystem() holds the
     * result in the supplied node permutation (or logical order if omitted).
     */
    bool solveNative(const mesh::LogicalMeshView &view,
                     const std::vector<std::size_t> &instanceLabelBase,
                     const std::map<std::string, std::pair<double, double>>
                         &airGapPositions = {},
                     const std::vector<std::size_t> &nodePermutation = {},
                     int bandwidth = -1);
    const femm::LinearSystemBackend<double> &nativeSystem() const;
    bool hasNativeSessionResult() const { return !m_geometryPending && m_hasNativeSessionResult; }
    /** Count explicit FPProc expansions separately from session materializations. */
    std::size_t nativeOutputExpansions() const {
        return m_outputExpansions.load(std::memory_order_relaxed);
    }
    std::size_t nativeSolveCount() const { return m_nativeSolves; }
    /** Opt into PETSc GAMG for native solves. Explicit PETSc options win. */
    void setNativeMultigrid(bool enabled) { m_nativeMultigrid = enabled; }
    /** Choose the native session ordering before the first synchronization. */
    void setTemplateOrdering(bool enabled);
    /** Logical node to solver row for the current native session. */
    const std::vector<std::size_t> &nativeOrdering() const { return m_nativeOrdering; }
    /** System bandwidth of the last native setup. */
    int nativeBandwidth() const { return m_nativeBandwidth; }
    /** Times the native adjacency/ordering were rebuilt (topology changes only). */
    std::size_t nativeOrderingBuildCount() const { return m_nativeOrderingBuilds; }

    /** Test-only linear qualification. Check the original equations and
     * allow compatible full seeds when native warm starts are requested. */
    void setNativeLinearQualification(bool enabled) {
        if (enabled != m_linearQualification)
            m_nativeSeed.clear();
        m_linearQualification = enabled;
    }

    /** Opt into solve-local reuse of rotation-invariant planar element stiffness. */
    void setNativeStiffnessCache(bool enabled) { m_cacheStiffness = enabled; }

    /** Group volume elements by template and resolved source physics. */
    void setNativeVolumeBatching(bool enabled) { m_batchVolume = enabled; }

    /** Diagnostic only. Assemble linear volume blocks and scatter them
     * into the ordinary full system. Optionally solve the retained equations
     * alongside it, or recover the field instead of solving the full system.
     * With kept factors, opt into exact per-backend operator sharing.
     * Installing a plan starts a fresh cache. A null plan restores direct insertion. */
    void setNativeAssemblyPartition(std::shared_ptr<const mesh::ElementPartition> plan,
                                    NativeBlockObserver observe = {}, bool solveRetained = false,
                                    NativeRecovery recovery = NativeRecovery::None,
                                    bool reuseOperators = false) {
        if (reuseOperators && recovery != NativeRecovery::KeepFactors && recovery != NativeRecovery::Implicit)
            throw std::invalid_argument("operator reuse requires kept factors");
        if (recovery != NativeRecovery::None && !solveRetained)
            throw std::invalid_argument("recovery requires a retained solve");
        if ((observe || solveRetained) && !plan)
            throw std::invalid_argument("local diagnostics require a partition");
        if (reuseOperators)
            m_blockCache.emplace();
        else
            m_blockCache.reset();
        if (m_linearQualification || m_condenseNewton)
            m_nativeSeed.clear();
        m_newtonWarmLimit = NativeNewtonCondensation::DefaultWarmLimit;
        m_recovery = recovery;
        m_solveRetained = solveRetained;
        m_symbolicCache.reset();
        m_condenseNewton = false;
        m_twoWorkers = false;
        m_newtonCholesky = false;
        m_newtonGram = false;
        m_gramStudy = GramStudy::Off;
        m_hybridNewton = false;
        m_laggedNewton = false;
        m_laggedTrialLimit = NativeLaggedNewton::TrialLimit;
        m_observeTangent = {};
        m_observeTrace = {};
        m_observeSchur = {};
        setNativePartitionTracing(false);
        m_partition = std::move(plan);
        m_observeBlock = std::move(observe);
    }

    /** After installing a linear plan, optionally retain one successful
     * sparse assembly for exact comparison. Installing a plan or toggling
     * tracing discards the previous comparison baseline. */
    void setNativePartitionTracing(bool enabled) {
        if (enabled && (!m_partition || m_condenseNewton))
            throw std::invalid_argument("partition tracing requires a linear plan");
        m_traceChanges = enabled;
        m_previousPartition.reset();
        m_changes = {};
    }

    /** Read only after a successful traced native session solve. */
    const NativePartitionChanges &nativePartitionChanges() const {
        if (!hasNativeSessionResult() || !m_previousPartition)
            throw std::logic_error("no current native partition trace");
        return m_changes;
    }

    /** Checked nonlinear diagnostic. Optionally compare each
     * recovered field or increment with a full solve at the same iterate.
     * Observe B-H triangles at every constitutive evaluation, including
     * the final residual assembly. Optional symbolic reuse lasts until
     * the next plan installation or a topology/ordering change. Numerical
     * factors are always rebuilt. A null plan restores ordinary assembly. */
    void setNativeNewtonPartition(std::shared_ptr<const mesh::ElementPartition> plan,
                                  bool verifySteps = false,
                                  NativeTangentObserver observeTangent = {},
                                  bool reuseSymbolic = false) {
        if (!plan && (observeTangent || reuseSymbolic))
            throw std::invalid_argument("tangent diagnostics require a Newton partition");
        setNativeAssemblyPartition(std::move(plan));
        if (reuseSymbolic)
            m_symbolicCache.emplace();
        m_observeTangent = std::move(observeTangent);
        m_condenseNewton = bool(m_partition);
        m_verifyNewtonSteps = verifySteps;
        m_nativeSeed.clear();
    }

    /** Condense only selected linear elements. Retain all nodes touching
     * B-H or Global elements, in addition to the usual trace constraints.
     * Exact operator reuse is confined to a single attempt. */
    void setNativeHybridPartition(std::shared_ptr<const mesh::ElementPartition> plan,
                                  bool verifySteps = false, NativeTangentObserver observeTangent = {}) {
        if (!plan)
            throw std::invalid_argument("hybrid condensation requires a partition");
        setNativeNewtonPartition(std::move(plan), verifySteps, std::move(observeTangent));
        m_hybridNewton = true;
    }

    /** M6 diagnostic. Solve on all current rows with native PCG. Keep
     * the block preconditioner within this attempt, refreshing on restart.
     * The selected backend provides assembly and optional verification. */
    void setNativeLaggedPartition(std::shared_ptr<const mesh::ElementPartition> plan,
                                  bool verifySteps = false, NativeTangentObserver observeTangent = {}) {
        if (!plan)
            throw std::invalid_argument("lagged Newton requires a partition");
        setNativeNewtonPartition(std::move(plan), verifySteps, std::move(observeTangent));
        m_laggedNewton = true;
    }

    /** Bound work on a stale PCG preconditioner. Installing a new
     * partition restores the default M6 trial budget. */
    void setNativeLaggedTrialLimit(int limit) {
        if (!m_laggedNewton || limit < 1 || limit >= 4000)
            throw std::invalid_argument("invalid lagged PCG trial budget");
        m_laggedTrialLimit = limit;
    }

    /** Opt in after installing an exact Newton plan. Replacing the
     * plan restores the default iterative interface solve. */
    void setNativeNewtonCholesky(bool enabled);

    /** Serial experiment for exact Newton with symbolic reuse. Request
     * METIS-ordered simplicial LDL and sparse forward Schur updates. */
    void setNativeNewtonLocalGram(bool enabled);
    // Diagnostic benchmark only. Installing another plan clears the study.
    void setNativeGramStudy(GramStudy study) {
        if (!m_newtonGram || !m_symbolicCache || !m_newtonCholesky)
            throw std::invalid_argument("Gram study requires exact direct Newton with sparse Gram");
        m_gramStudy = study;
        m_symbolicCache->rowPlan.reset();
    }
    std::size_t nativeGramPatterns() const {
        return m_symbolicCache ? m_symbolicCache->analyses.size() : 0;
    }

    /** Diagnostic only. Install after the exact Newton plan. */
    void setNativeNewtonTraceObserver(NativeTraceObserver observer, NativeSchurObserver local = {}) {
        if (local && !observer)
            throw std::invalid_argument("local capture needs a recovered trace observer");
        if (observer && (!m_condenseNewton || m_hybridNewton || m_laggedNewton))
            throw std::invalid_argument("trace capture requires exact Newton");
        m_observeTrace = std::move(observer);
        m_observeSchur = std::move(local);
    }

    /** O2 experiment. Install after the exact Newton plan. A new plan
     * restores serial execution, including switching to hybrid or lagged. */
    void setNativeNewtonTwoWorkers(bool enabled) {
        if (enabled && (!m_condenseNewton || m_hybridNewton || m_laggedNewton || m_newtonGram))
            throw std::invalid_argument("paired local work requires native exact Newton elimination");
        m_twoWorkers = enabled;
    }

    /** Diagnostic budget for a seeded Newton attempt. Lowering it can
     * exercise the cold retry without changing either residual tolerance.
     * Installing a new plan restores the usual warm limit. */
    void setNativeNewtonWarmAssemblyLimit(int limit) {
        if (!m_condenseNewton || limit < 1 || limit > NativeNewtonCondensation::DefaultWarmLimit)
            throw std::invalid_argument("invalid condensed Newton warm assembly budget");
        m_newtonWarmLimit = limit;
    }

    struct NativeSolveReport {
        NativeStaticSolveReport first;
        NativeStaticSolveReport coldRetry;
    };
    /** Diagnostics for the most recent native solve, including failed attempts. */
    const NativeSolveReport &nativeSolveReport() const { return m_nativeSolveReport; }

    /** Explicit compatibility adapter for the latest native session solve.
     * Returns a temporary expanded geometry in solvedSystem() DOF order.
     * Only a post-processing request creates this copy. It is not retained
     * by the solver or AnalysisSession, and does not modify either topology.
     */
    std::unique_ptr<FSolver> expandNativePostprocessingGeometry() const;

    /** Native solved state used to construct an in-memory post-processor view. */
    const FSolver &solvedSolver() const;
    const femm::LinearSystemBackend<double> &solvedSystem() const;

    std::size_t coordinateRefreshCount() const { return m_coordinateRefreshes; }
    std::size_t topologyImportCount() const { return m_topologyImports; }
    double orderingSeconds() const { return m_orderingSeconds; }
    std::size_t orderingCount() const { return m_orderings; }
    std::size_t couplingRegenerationCount() const { return m_couplingRegenerations; }
    std::size_t operatorAssemblyCount() const { return m_operatorAssemblies; }
    std::size_t rightHandSideAssemblyCount() const { return m_rightHandSideAssemblies; }
    std::size_t solveCount() const { return m_solves; }
    std::size_t meshFileReadCount() const { return m_meshFileReads; }
    std::size_t meshFileWriteCount() const { return m_meshFileWrites; }

private:
    friend struct NativeMachineOutputs;
    std::vector<femmsolver::CAirGapElement> nativeOutputAirGaps() const;
    void configure(const ModelDefinition &, const SolveParameters &,
                   const PreparedAnalysis &);
    void positionAirGaps(const PreparedAnalysis &);
    bool runNativeAttempt(const mesh::LogicalMeshView &, const std::vector<std::size_t> &,
                          const std::map<std::string, std::pair<double, double>> &,
                          const std::vector<std::size_t> &, int, BackendKind,
                          NativeStaticSolveReport &, bool checkNonlinearResidual = false,
                          const std::vector<double> *seed = nullptr,
                          detail::NativePartitionSnapshot *snapshot = nullptr);
    NativeSolveReport m_nativeSolveReport;
    // The seed is in internal solver units and the cached native DOF ordering.
    std::vector<double> m_nativeSeed;
    std::optional<BackendKind> m_nativeSeedBackend;
    bool m_captureStaticAssembly = false;
    bool m_geometryPending = false;
    bool m_hasNativeSessionResult = false;
    StaticAssemblySnapshot m_assemblySnapshot;
    std::unique_ptr<FSolver> m_solver;
    std::unique_ptr<femm::LinearSystemBackend<double>> m_lastSystem;
    std::shared_ptr<const mesh::SolverMesh> m_mesh;
    std::shared_ptr<const mesh::ElementPartition> m_partition;
    bool m_traceChanges = false;
    std::unique_ptr<detail::NativePartitionSnapshot> m_previousPartition;
    NativePartitionChanges m_changes;
    NativeBlockObserver m_observeBlock;
    std::optional<NativeBlockCache> m_blockCache;
    GramStudy m_gramStudy = GramStudy::Off;
    std::optional<NativeSymbolicCache> m_symbolicCache;
    NativeRecovery m_recovery = NativeRecovery::None;
    bool m_solveRetained = false;
    bool m_linearQualification = false;
    int m_newtonWarmLimit = NativeNewtonCondensation::DefaultWarmLimit;
    bool m_twoWorkers = false, m_newtonCholesky = false, m_newtonGram = false;
    bool m_condenseNewton = false, m_verifyNewtonSteps = false, m_hybridNewton = false;
    bool m_laggedNewton = false;
    int m_laggedTrialLimit = NativeLaggedNewton::TrialLimit;
    NativeTangentObserver m_observeTangent;
    NativeTraceObserver m_observeTrace;
    NativeSchurObserver m_observeSchur;
    bool m_batchVolume = false;
    bool m_cacheStiffness = false;
    bool m_nativeMode = false;
    std::shared_ptr<const mesh::LogicalMeshView> m_nativeView;
    std::vector<std::size_t> m_nativeLabelBases;
    std::map<std::string, std::pair<double, double>> m_nativeAirGapPositions;
    /** Cuthill-McKee ordering (old -> new) cached with the native view. */
    std::vector<std::size_t> m_nativeOrdering;
    bool m_nativeMultigrid = false;
    bool m_templateOrdering = false;
    int m_nativeBandwidth = 0;
    std::size_t m_nativeOrderingBuilds = 0;
    /** new -> old global node map of the last native assembly. */
    std::vector<std::size_t> m_nativeNewToOld;
    // Only the expanded adapter needs a second permutation for coordinate updates.
    std::vector<int> m_materializedOrdering;
    mesh::MeshIdentities m_materializedKeys;
    std::size_t m_coordinateRefreshes = 0;
    std::size_t m_topologyImports = 0;
    double m_orderingSeconds = 0.;
    std::size_t m_orderings = 0;
    std::size_t m_couplingRegenerations = 0;
    std::size_t m_operatorAssemblies = 0;
    std::size_t m_rightHandSideAssemblies = 0;
    std::size_t m_solves = 0;
    std::size_t m_nativeSolves = 0;
    mutable std::atomic<std::size_t> m_outputExpansions{0};
    // The session path is in-memory. These counters make accidental legacy
    // mesh-file I/O observable to callers and regression tests.
    std::size_t m_meshFileReads = 0;
    std::size_t m_meshFileWrites = 0;
};

} // namespace femm

#endif
