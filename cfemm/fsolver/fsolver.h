/*
   This code is a modified version of an algorithm
   forming part of the software program Finite
   Element Method Magnetics (FEMM), authored by
   David Meeker. The original software code is
   subject to the Aladdin Free Public Licence
   version 8, November 18, 1999. For more information
   on FEMM see www.femm.info. This modified version
   is not endorsed in any way by the original
   authors of FEMM.

   This software has been modified to use the C++
   standard template libraries and remove all Microsoft (TM)
   MFC dependent code to allow easier reuse across
   multiple operating system platforms.

   Date Modified: 2017
   By: Richard Crozier
       Johannes Zarl-Zierl
   Contact:
        richard.crozier@yahoo.co.uk
        johannes.zarl-zierl@jku.at

   Contributions by Johannes Zarl-Zierl were funded by
   Linz Center of Mechatronics GmbH (LCM)
*/

// fsolver.h : interface of the FSolver class
//
/////////////////////////////////////////////////////////////////////////////

#ifndef FSOLVER_H
#define FSOLVER_H

#include <functional>
#include <memory>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include "feasolver.h"
#include "linsolve/LinearSystemBackend.h"
#include "CBlockLabel.h"
#include "CCircuit.h"
#include "CElement.h"
#include "CMaterialProp.h"
#include "CNode.h"
#include "CPointProp.h"
#include "mesh/LogicalMeshView.h"
#include "mesh/SolverMesh.h"
#include "NativeRetainedSystem.h"

namespace femm {
class FSolverAnalysisBackend;
namespace mesh { class ElementPartition; }
namespace detail { struct NativePartitionSnapshot; }
struct NativeLocalBlock;
using NativeBlockObserver = std::function<void(std::size_t, const NativeLocalBlock &)>;
class LuaInstance;

// Read-only during the callback. Field values use internal solver units
// and permutation maps logical nodes to solver rows. The local equation
// precedes scatter and constraints, in oriented triangle order.
struct NativeTangentSample {
    int iteration;
    std::size_t element;
    const double *field;
    const std::vector<std::size_t> &permutation;
    double relativeMu;
    const double (&upper)[6]; // 00, 01, 02, 11, 12, 22
    const double (&rhs)[3];
    bool seeded = false; // iteration zero evaluates the previous full field
};
using NativeTangentObserver = std::function<void(const NativeTangentSample &)>;

// Optional, read-only view of one solved, constrained Newton interface.
// The arrays and row map are valid only during the synchronous callback.
struct NativeTraceSample {
    int iteration;
    bool correction;
    double precision;
    const NativeRetainedResult &result;
    const ScalarView<double> &rhs;
    const ScalarView<double> &field; // recovered solution or correction in full solver order
    struct Entry { int row, column; double value; };
    std::vector<Entry> upper;
};
using NativeTraceObserver = std::function<void(const NativeTraceSample &)>;

// Diagnostic only. Exact condensation uses a fresh retained solver per
// tangent. M6 uses native PCG on the full tangent with a fixed block inverse.
struct NativeNewtonCondensation {
    std::function<std::unique_ptr<LinearSystemBackend<double>>()> createTrace;
    bool verifySteps = false;
    NativeTangentObserver observeTangent;
    NativeTraceObserver observeTrace;
    NativeSchurObserver observeSchur;
    trace::Direct *cholesky = nullptr;
    NativeSymbolicCache *symbolic = nullptr;
    bool hybrid = false, lagged = false, twoWorkers = false;
    int trialLimit = NativeLaggedNewton::TrialLimit;
    static constexpr int DefaultWarmLimit = 25;
    int warmAssemblyLimit = DefaultWarmLimit;
};

struct NativeNewtonStep {
    NativeTraceStatistics direct;
    bool correction = false, traceSeedUsed = false;
    // M6 counts preconditioner work separately from exact elimination.
    bool fieldSeedUsed = false;
    std::size_t laggedBuilds = 0, laggedBytes = 0, applications = 0, products = 0;
    int restartedIterations = 0; // included in iterations
    double pcgResidual = -1.;
    // Local wall time includes insertion. With two workers factorSeconds
    // is the sum of both lanes and can exceed this wall time.
    NativePairStatistics workers;
    NativeLocalTimings phases;
    double localSeconds = 0., traceAssemblySeconds = 0., traceSeconds = 0., recoverySeconds = 0.;
    double preconditionerSetupSeconds = 0., discardedSeconds = 0., snapshotSeconds = 0.;
    // Full Newton refactors on symbolic hits. Hybrid may reuse exact
    // linear operators. Both recompute loads at every step.
    std::size_t factorBuilds = 0, factorHits = 0, schurBuilds = 0, schurHits = 0;
    std::size_t loadBuilds = 0, traceEntries = 0;
    std::size_t symbolicBuilds = 0, symbolicHits = 0, symbolicBytes = 0;
    double factorSeconds = 0.;
    int iterations = 0;
    double nonlinearResidual = 0., traceResidual = 0., fullResidual = 0., interiorResidual = 0.;
    double relaxation = 1., equationError = -1., updateError = -1.;
};

struct NativeStaticSolveReport {
    enum class Status { NotRun, SetupFailure, LinearFailure, NonFinite, IterationLimit, Converged };
    Status status = Status::NotRun;
    bool seedUsed = false;
    double linearResidual = -1., linearCheckSeconds = 0.;
    std::size_t stiffnessEntries = 0;
    std::size_t stiffnessReuses = 0;
    std::size_t volumeBatches = 0;
    double volumeAssemblySeconds = 0.;
    double airGapAssemblySeconds = 0., prescribedSeconds = 0., periodicSeconds = 0.;
    double segmentEliminationSeconds = 0.; // Included in prescribedSeconds.
    std::size_t segmentValues = 0;
    double residualSeconds = 0.;
    std::size_t prescribedValues = 0, periodicPairs = 0;
    // Maximum |B| passed to the isotropic planar B-H law, including trial iterates.
    double peakIsotropicB = 0.;
    // Partition diagnostics. Structural upper counts are linear only.
    std::size_t domains = 0, retainedDofs = 0;
    std::size_t localElements = 0, globalElements = 0;
    std::size_t iiEntries = 0, ibEntries = 0, bbEntries = 0;
    NativeRetainedResult retained;
    std::vector<NativeNewtonStep> newtonSteps;
    std::size_t assemblies = 0;
    std::size_t linearIterations = 0;
    // Norm of the constrained nonlinear residual relative to that assembly's
    // Newton RHS. A negative value means no measurement was recorded.
    double initialNonlinearResidual = -1.;
    double finalNonlinearResidual = -1.;
};
}

class FSolver : public FEASolver<
        femm::CMPointProp
        , femm::CMBoundaryProp
        , femm::CMSolverMaterialProp
        , femm::CMCircuit
        , femm::CMBlockLabel
        , femmsolver::CMElement
        >
{

// Attributes
public:

    FSolver();
    ~FSolver();

    // General problem attributes
    double Frequency;  ///< \brief Frequency for harmonic problems [Hz]
    double  Relax;

    // mesh information
    std::vector <femm::CNode> meshnode;
    int NumCircPropsOrig;


// Operations
public:

    LoadMeshErr LoadMesh(bool deleteFiles=true) override;
    /** Import a session-owned, value-based mesh without serializing it to disk. */
    LoadMeshErr LoadMesh(const femm::mesh::SolverMesh &mesh);
    /**
     * @brief loadPreviousSolution
     * @return \c true on success, \c false otherwise.
     * \internal
     * ### FEMM reference source
     *  - \femm42{fkn/femmedoccore.cpp,CFemmeDocCore::LoadPrev()}
     * \endinternal
     */
    bool loadPreviousSolution(bool loadAprev);
    const std::vector<double> &previousPotentials() const { return Aprev; }
    //bool LoadMeshFromPrevSolution(bool loadAprev);
    bool LoadMeshNodesFromSolution(bool loadA, FILE* fp);
    bool LoadMeshElementsFromSolution(FILE* fp);
    bool LoadPBCFromSolution(FILE* fp);
    bool LoadAGEsFromSolution(FILE* fp);
    bool LoadProblemFile();
    /** Optional diagnostic probe at the completed static linear-system assembly,
     * immediately before each solve iteration. Disabled in normal execution.
     * The observer must not modify the assembled system.
     */
    std::function<void(femm::LinearSystemBackend<double> &)> staticAssemblyObserver;
    // Accumulate over all attempts of a planar session solve, including retries.
    struct PlanarStatistics {
        double nonlinearSeconds = 0.;
        double assemblySeconds = 0.;
        double linearSeconds = 0.;
        std::size_t assemblies = 0;
        std::size_t linearSolves = 0;
        std::size_t iterations = 0;
        // Largest trial field passed to an isotropic planar B-H lookup (tesla).
        double peakIsotropicB = 0.;
    } planarStatistics;
    int Static2D(femm::LinearSystemBackend<double> &L);
    /**
     * Solve planar magnetostatics with supported linear or nonlinear isotropic
     * materials and constant or functional magnetisation. Iterate a compact
     * logical instanced view instead of a fully expanded mesh. The entry i of
     * instanceLabelBase is the first solver label index of instance i.
     * Returns nonzero on success. Axisymmetric, harmonic and previous-solution
     * analyses (incremental/frozen permeability) are outside this path.
     * An optional seed is an internal-unit vector in the supplied DOF order.
     * It is used only with residual checking and supported nonlinear materials.
     */
    int Static2DNative(const femm::mesh::LogicalMeshView &view,
                       const std::vector<std::size_t> &instanceLabelBase,
                       femm::LinearSystemBackend<double> &L,
                       const std::map<std::string, std::pair<double, double>>
                           &airGapPositions = {},
                       const std::vector<std::size_t> &nodePermutation = {},
                       femm::NativeStaticSolveReport *report = nullptr,
                       bool checkNonlinearResidual = false,
                       const std::vector<double> *seed = nullptr,
                       bool cacheIsotropicStiffness = false, bool batchVolume = false,
                       const femm::mesh::ElementPartition *partition = nullptr,
                       const femm::NativeBlockObserver &observe = {},
                       femm::LinearSystemBackend<double> *retainedBackend = nullptr,
                       femm::NativeRecovery recovery = femm::NativeRecovery::None,
                       femm::NativeBlockCache *blockCache = nullptr,
                       bool qualifyLinear = false,
                       const femm::NativeNewtonCondensation *newton = nullptr,
                       femm::detail::NativePartitionSnapshot *snapshot = nullptr);
    /**
     * @brief WriteStatic2D
     * @param L
     * @return \c true on success, \c false otherwise.
     * \internal
     * ### FEMM reference source
     *  - \femm42{fkn/prob1big.cpp,CFemmeDocCore::WriteStatic2D()}
     * \endinternal
     */
    int WriteStatic2D(femm::LinearSystemBackend<double> &L);
    int Harmonic2D(femm::LinearSystemBackend<CComplex> &L,bool verbose=false);
    int WriteHarmonic2D(femm::LinearSystemBackend<CComplex> &L);
    int StaticAxisymmetric(femm::LinearSystemBackend<double> &L);
    int HarmonicAxisymmetric(femm::LinearSystemBackend<CComplex> &L,bool verbose=false);
    void GetFillFactor(int lbl);
    double ElmArea(int i);

    virtual bool runSolver(bool verbose=false) override;

private:

    friend class femm::FSolverAnalysisBackend; // replay the protected import permutation
    virtual void CleanUp() override;

    /**
     * @brief getPrevAxiB
     * @param k
     * @param B1p
     * @param B2p
     * \internal
     * ### FEMM reference source
     *  - \femm42{fkn/prob4big.cpp,CFemmeDocCore::GetPrevAxiB()}
     * \endinternal
     */
    void getPrevAxiB(int k, double &B1p, double &B2p) const;
    /**
     * @brief getPrev2DB
     * @param k
     * @param B1p
     * @param B2p
     * \internal
     * ### FEMM reference source
     *  - \femm42{fkn/prob2big.cpp,CFemmeDocCore::GetPrev2DB()}
     * \endinternal
     */
    void getPrev2DB(int k, double &B1p, double &B2p) const;

    // override parent class virtual method
    void SortNodes (std::vector<int> newnum) override;

    bool handleToken(const std::string &token, std::istream &input, std::ostream &err) override;

    femm::LuaInstance *theLua;

    /// Vector containing previous solution for incremental permeability analysis
    std::vector <double> Aprev;
};

/////////////////////////////////////////////////////////////////////////////

double GetNewMu(double mu,int BHpoints, CComplex *BHdata,double muc,double B);

#endif
