#include "FSolverAnalysisBackend.h"

#include "CBoundaryProp.h"
#include "CBlockLabel.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "CPointProp.h"
#include "FemmReader.h"
#include "linsolve/backend_factory.h"
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
#include "NativeTraceCholesky.h"
#endif
#include "linsolve/PetscLinearSystemBackend.h"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace femm {
namespace {
using Clock = std::chrono::steady_clock;

// A sliding five-point window on each ring normally reaches nine distinct
// columns per side over all windows containing a node. Reserve these on top
// of the usual volume allowance, without inserting structural zeros. PETSc
// can still grow exceptional rows (e.g. after periodic row unions).
std::vector<int> airGapRowSizes(const mesh::LogicalMeshView &view,
                                const std::vector<std::size_t> &ordering)
{
    constexpr int volume = PetscLinearSystemBackend<double>::DefaultRowCapacity;
    constexpr int gap = 2 * (2 * 5 - 1);
    const int n = static_cast<int>(view.nodeCount());
    std::vector<int> sizes(view.nodeCount(), std::min(n, volume));
    const auto reserve = [&](std::size_t node) {
        const auto row = ordering.empty() ? node : ordering.at(node);
        sizes.at(row) = std::min(n, volume + gap);
    };
    for (const auto &age : view.airGaps()) {
        // Motion can regenerate quadrature from the rings. Fixed stencils
        // can also be supplied without ring topology.
        for (const auto &point : age.innerRing) reserve(point.node);
        for (const auto &point : age.outerRing) reserve(point.node);
        for (const auto &point : age.quadraturePoints)
            for (auto node : point.nodes) reserve(node);
    }
    return sizes;
}

// Only the previous field is needed. Keep the current mesh, boundary
// conditions and labels, which can differ from the DC bias problem.
class BiasReader final : public SolutionReader {
public:
    struct Sample { double x, y, a; };
    std::vector<Sample> samples;

    explicit BiasReader(std::size_t count) : samples(count) {}

    ParserResult parseSolution(std::istream &input, std::ostream &err) override
    {
        std::size_t count;
        if (!(input >> count) || count != samples.size()) {
            err << "previous solution node count differs from session mesh";
            return F_FILE_MALFORMED;
        }
        std::string line;
        std::getline(input, line);
        for (auto &p : samples) {
            if (!std::getline(input, line) || !(std::istringstream(line) >> p.x >> p.y >> p.a)
                || !std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.a)) {
                err << "invalid or missing previous solution node";
                return F_FILE_MALFORMED;
            }
        }
        return F_FILE_OK;
    }
};

std::vector<double> previousPotentials(const FSolver &solver)
{
    const auto &nodes = solver.meshnode;
    const auto count = nodes.size();
    auto problem = std::make_shared<FemmProblem>(FileType::MagneticsFile);
    std::ostringstream errors;
    BiasReader bias(count);
    MagneticsReader reader(problem, &bias, errors);
    if (reader.parse(solver.previousSolutionFile) != F_FILE_OK)
        throw std::invalid_argument("cannot load previous solution " + solver.previousSolutionFile + ": " + errors.str());
    if (problem->Frequency != 0. || problem->problemType != solver.ProblemType)
        throw std::invalid_argument("expected a DC solution with the same problem type");

    // Node indices may differ after Cuthill-McKee ordering. Pair sorted
    // coordinates in solver units (cm) and allow for file roundoff.
    auto &samples = bias.samples;
    const double scale = 100. * LengthConvMeters[problem->LengthUnits];
    for (auto &sample : samples) {
        sample.x *= scale;
        sample.y *= scale;
    }
    std::vector<std::size_t> order(count);
    std::iota(order.begin(), order.end(), 0);
    const auto xy = [](const auto &p) { return std::tie(p.x, p.y); };
    std::sort(samples.begin(), samples.end(), [&](const auto &a, const auto &b) { return xy(a) < xy(b); });
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return xy(nodes[a]) < xy(nodes[b]); });
    const auto matches = [](double a, double b) {
        return std::abs(a - b) <= 1e-12 * std::max(1., std::abs(b));
    };
    std::vector<double> result(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto &node = nodes[order[i]];
        if (!matches(samples[i].x, node.x) || !matches(samples[i].y, node.y) ||
            (i && xy(samples[i]) == xy(samples[i - 1])))
            throw std::invalid_argument("previous solution nodes do not uniquely match session mesh");
        result[order[i]] = samples[i].a;
    }
    return result;
}

template<class Target, class Source>
Target magneticCopy(const std::unique_ptr<Source> &source, const char *description)
{
    const auto *typed = dynamic_cast<const Target *>(source.get());
    if (!typed)
        throw std::invalid_argument(std::string("magnetic model contains a non-magnetic ") + description);
    return *typed;
}

} // namespace

FSolverAnalysisBackend::FSolverAnalysisBackend() : m_solver(new FSolver) {}
FSolverAnalysisBackend::~FSolverAnalysisBackend() = default;

void FSolverAnalysisBackend::invalidateResult()
{
    m_lastSystem.reset();
    m_hasNativeSessionResult = false;
    m_assemblySnapshot = {};
}

void FSolverAnalysisBackend::configure(const ModelDefinition &model,
                                       const SolveParameters &parameters,
                                       const PreparedAnalysis &prepared)
{
    const auto &problem = model.problem();
    m_solver->FileFormat = problem.FileFormat;
    m_solver->Frequency = parameters.frequency;
    m_solver->Precision = problem.Precision;
    m_solver->MinAngle = problem.MinAngle;
    m_solver->Depth = problem.Depth;
    m_solver->LengthUnits = problem.LengthUnits;
    m_solver->Coords = problem.Coords;
    m_solver->ProblemType = problem.problemType;
    m_solver->extZo = problem.extZo; m_solver->extRo = problem.extRo; m_solver->extRi = problem.extRi;
    m_solver->ACSolver = problem.ACSolver;
    m_solver->PrevType = problem.PrevType;
    m_solver->previousSolutionFile = problem.previousSolutionFile;
    m_solver->Relax = 1.0;

    m_solver->nodeproplist.clear();
    for (const auto &item : problem.nodeproplist)
        m_solver->nodeproplist.push_back(magneticCopy<CMPointProp>(item, "point property"));
    m_solver->lineproplist.clear();
    for (const auto &item : problem.lineproplist)
        m_solver->lineproplist.push_back(magneticCopy<CMBoundaryProp>(item, "boundary property"));
    m_solver->blockproplist.clear();
    for (const auto &item : prepared.materials) {
        CMSolverMaterialProp solverMaterial;
        static_cast<CMMaterialProp &>(solverMaterial) = item;
        m_solver->blockproplist.push_back(std::move(solverMaterial));
    }
    m_solver->labellist.clear();
    // Mesher region attributes are sequential over material-bearing labels;
    // FEMM hole labels do not consume a region number. Mirror that convention
    // in the solver-side label list so regionAttribute - 1 remains valid.
    // rawToSolverLabel is a byproduct of this same pass (not a separate,
    // independently-maintained index): PreparedCircuit::labelIndex (below)
    // indexes the unfiltered problem.labellist, holes included, so it needs
    // this translation to address m_solver->labellist correctly. -1 marks a
    // raw index that was a hole and has no solver-side counterpart.
    std::vector<int> rawToSolverLabel;
    if (!prepared.labels.empty()) {
        // An instanced session already provides a per-instance label list whose
        // indices are exactly PreparedCircuit::labelIndex.
        m_solver->labellist = prepared.labels;
        rawToSolverLabel.resize(prepared.labels.size());
        for (std::size_t i = 0; i < prepared.labels.size(); ++i)
            rawToSolverLabel[i] = static_cast<int>(i);
    } else {
        rawToSolverLabel.assign(problem.labellist.size(), -1);
        for (std::size_t rawIdx = 0; rawIdx < problem.labellist.size(); ++rawIdx) {
            auto label = magneticCopy<CMBlockLabel>(problem.labellist[rawIdx], "block label");
            if (!label.isHole()) {
                rawToSolverLabel[rawIdx] = static_cast<int>(m_solver->labellist.size());
                m_solver->labellist.push_back(std::move(label));
            }
        }
    }
    m_solver->circproplist.clear();
    for (std::size_t i = 0; i < problem.circproplist.size(); ++i) {
        auto circuit = magneticCopy<CMCircuit>(problem.circproplist[i], "circuit");
        const auto constraint = parameters.circuitConstraints.at(CircuitId{i});
        if (constraint.kind != CircuitConstraintKind::PrescribedCurrent)
            throw std::invalid_argument(
                "FSolverAnalysisBackend currently supports prescribed-current "
                "circuit constraints only");
        circuit.Amps = constraint.value;
        circuit.Case = 0;
        circuit.dVolts = CComplex();
        m_solver->circproplist.push_back(circuit);
    }
    m_solver->NumPointProps = static_cast<int>(m_solver->nodeproplist.size());
    m_solver->NumLineProps = static_cast<int>(m_solver->lineproplist.size());
    m_solver->NumBlockProps = static_cast<int>(m_solver->blockproplist.size());
    m_solver->NumBlockLabels = static_cast<int>(m_solver->labellist.size());
    m_solver->NumCircProps = m_solver->NumCircPropsOrig = static_cast<int>(m_solver->circproplist.size());

    // Expand "series" circuits (CircType==1) into one sub-circuit per member
    // block label, each carrying Amps*signedTurns, then relabel every
    // circuit as CircType==0 ("parallel"). Static2D only derives a
    // prescribed-current drive (J from Amps) on the CircType==0 path;
    // without this expansion a series circuit falls through to the
    // dVolts-driven branch with dVolts left at zero, silently solving a
    // zero-excitation problem. Mirrors the classic solver's preprocessing in
    // fsolver.cpp (circuit serial handling), but driven by prepared.circuits
    // (AnalysisSession::rebuildCircuits()) rather than re-scanning labellist:
    // that structure already enumerates exactly the circuit-bearing labels
    // with their signed turns -- only the index translation above
    // (rawToSolverLabel) was missing to consume it correctly here.
    {
        const int numOrigCirc = m_solver->NumCircProps;
        m_solver->circproplist.resize(numOrigCirc + m_solver->NumBlockLabels);
        for (int k = 0; k < numOrigCirc; ++k)
            m_solver->circproplist[k].OrigCirc = -1;

        for (const auto &entry : prepared.circuits) {
            const int ic = static_cast<int>(entry.source.value);
            if (m_solver->circproplist[ic].CircType != 1)
                continue;
            const int solverLabelIdx = rawToSolverLabel[entry.labelIndex];
            if (solverLabelIdx < 0)
                continue; // A hole label cannot carry a mesh region or current; nothing to drive.
            auto ncirc = m_solver->circproplist[ic];
            ncirc.OrigCirc = ic;
            ncirc.Amps.im *= entry.signedTurns;
            ncirc.Amps.re *= entry.signedTurns;
            m_solver->circproplist[m_solver->NumCircProps] = ncirc;
            m_solver->labellist[solverLabelIdx].InCircuit = m_solver->NumCircProps;
            ++m_solver->NumCircProps;
        }
        for (int k = 0; k < m_solver->NumCircProps; ++k)
            if (m_solver->circproplist[k].CircType == 1)
                m_solver->circproplist[k].CircType = 0;
    }
}

void FSolverAnalysisBackend::positionAirGaps(const PreparedAnalysis &prepared)
{
    for (const auto &entry : prepared.airGapPositions)
        for (auto &gap : m_solver->agelist) {
            if (gap.BdryName != m_solver->lineproplist[entry.first.value].BdryName) continue;
            if (gap.positionRings(entry.second.innerAngle, entry.second.outerAngle))
                ++m_couplingRegenerations;
        }
}

void FSolverAnalysisBackend::setNativeNewtonCholesky(bool enabled)
{
    if (enabled && (!m_condenseNewton || m_hybridNewton || m_laggedNewton))
        throw std::invalid_argument("Cholesky requires an exact Newton partition");
#ifndef XFEMM_ENABLE_NEWTON_CHOLMOD
    if (enabled)
        throw std::runtime_error("Newton Cholesky requires XFEMM_ENABLE_NEWTON_CHOLMOD");
#endif
    m_newtonCholesky = enabled;
}

void FSolverAnalysisBackend::setNativeNewtonLocalGram(bool enabled)
{
    if (enabled && (!m_condenseNewton || m_hybridNewton || m_laggedNewton || m_twoWorkers || !m_symbolicCache))
        throw std::invalid_argument("sparse Gram requires serial exact Newton with symbolic reuse");
#ifndef XFEMM_ENABLE_NEWTON_CHOLMOD
    if (enabled)
        throw std::runtime_error("sparse Gram requires XFEMM_ENABLE_NEWTON_CHOLMOD");
#endif
    if (enabled != m_newtonGram && m_symbolicCache)
        m_symbolicCache.emplace();
    if (!enabled) m_gramStudy = GramStudy::Off;
    m_newtonGram = enabled;
}

bool FSolverAnalysisBackend::newtonCholmodAvailable()
{
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
    return true;
#else
    return false;
#endif
}

void FSolverAnalysisBackend::configureNativeMethod(
    NativeMethod method, std::shared_ptr<const mesh::ElementPartition> plan)
{
    const bool direct = method == NativeMethod::NewtonAMD || method == NativeMethod::NewtonGram;
    // Reject before replacing the current plan or clearing its warm seed.
    if (direct && !newtonCholmodAvailable())
        throw std::runtime_error("Newton Cholesky requires XFEMM_ENABLE_NEWTON_CHOLMOD");
#ifdef XFEMM_MEX_ISOLATE_CHOLMOD
    if (direct) (void)trace::cholmod(); // Validate the runtime library before committing the change.
#endif
    const bool linear = method == NativeMethod::Explicit || method == NativeMethod::Implicit;
    setNativeLinearQualification(linear || method == NativeMethod::Linear);
    m_nativeSeed.clear();
    if (linear)
        setNativeAssemblyPartition(std::move(plan), {}, true,
            method == NativeMethod::Explicit ? NativeRecovery::KeepFactors : NativeRecovery::Implicit, true);
    else if (method == NativeMethod::Newton || direct) {
        setNativeNewtonPartition(std::move(plan), false, {}, true);
        if (direct) setNativeNewtonCholesky(true);
        if (method == NativeMethod::NewtonGram) setNativeNewtonLocalGram(true);
    } else if (method == NativeMethod::Hybrid)
        setNativeHybridPartition(std::move(plan));
    else if (method == NativeMethod::Lagged)
        setNativeLaggedPartition(std::move(plan));
    else
        setNativeAssemblyPartition(nullptr);
}

FSolverAnalysisBackend::NativeStatistics FSolverAnalysisBackend::nativeStatistics() const
{
    NativeStatistics out;
    if (!hasNativeSessionResult()) return out;
    const auto &report = nativeSolveReport();
    if (m_newtonGram) out.gramPatterns = nativeGramPatterns();
    out.coldRetry = report.coldRetry.status == NativeStaticSolveReport::Status::Converged;
    const auto &r = out.coldRetry ? report.coldRetry : report.first;
    out.assemblies = r.assemblies;
    out.iterations = r.linearIterations;
    out.retainedDofs = r.retainedDofs;
    out.residual = r.linearResidual >= 0. ? r.linearResidual : r.finalNonlinearResidual;
    out.factorBuilds = r.retained.reuse.factorBuilds;
    out.factorHits = r.retained.reuse.factorHits;
    for (const auto &step : r.newtonSteps) {
        out.factorBuilds += step.factorBuilds;
        out.factorHits += step.factorHits;
        out.symbolicHits += step.symbolicHits;
        out.interfaceFactors += step.direct.factors;
        out.laggedBuilds += step.laggedBuilds;
    }
    return out;
}

void FSolverAnalysisBackend::setTemplateOrdering(bool enabled)
{
    if (m_nativeView && enabled != m_templateOrdering)
        throw std::logic_error("choose template ordering before native synchronization");
    m_templateOrdering = enabled;
}

void FSolverAnalysisBackend::synchronizeNative(
    const ModelDefinition &model, const SolveParameters &parameters,
    const PreparedAnalysis &prepared, std::shared_ptr<const mesh::LogicalMeshView> view,
    const std::vector<std::size_t> &labelBases,
    const std::map<std::string, std::pair<double, double>> &airGapPositions, Dirty rebuilt)
{
    m_hasNativeSessionResult = false;
    m_lastSystem.reset();
    if (!view)
        throw std::invalid_argument("native synchronize requires a logical view");
    // Both orderings traverse volume connectivity only. Interface support
    // is a separate dependency for any future symbolic coupled solver.
    const bool topologyChanged = !m_nativeView || m_nativeOrdering.empty() ||
        !m_nativeView->identities().sameOrdering(view->identities());
    const bool seedGeometryChanged = !m_nativeView ||
        m_nativeView->identities().geometry != view->identities().geometry ||
        m_nativeView->identities().interfaceData != view->identities().interfaceData;
    const Dirty invalidatesSeed = Dirty::Mesh | Dirty::PreparedMaterials | Dirty::PreparedCircuits |
                                  Dirty::InitialState | Dirty::NativeWarmStart;
    if (m_mesh) {
        // A session that switches modes must release its imported expanded mesh.
        m_solver = std::make_unique<FSolver>();
        m_mesh.reset();
        std::vector<int>().swap(m_materializedOrdering);
    }
    if (m_symbolicCache && (topologyChanged || !m_nativeMode))
        m_symbolicCache.emplace();
    if (topologyChanged || !m_nativeMode)
        m_previousPartition.reset();
    if (m_blockCache && (topologyChanged || !m_nativeMode))
        m_blockCache.emplace();
    // Only carry the initial iterate through an explicitly requested,
    // committed conforming displacement. No matrix or constitutive state
    // is imported. The checked solve still owns residuals and cold retry.
    const auto unsafe = Dirty::Mesh | Dirty::PreparedMaterials | Dirty::InitialState |
                        Dirty::NativeWarmStart | Dirty::RegionAssignment | Dirty::MaterialFrames;
    const bool mappedSeed = (rebuilt & Dirty::AnnularSeed) != Dirty::None &&
        (rebuilt & unsafe) == Dirty::None && view->airGaps().empty() &&
        m_nativeView && m_nativeView->airGaps().empty();
    if (topologyChanged || !m_nativeMode ||
        (!mappedSeed && (seedGeometryChanged || (rebuilt & invalidatesSeed) != Dirty::None)))
        m_nativeSeed.clear();
    configure(model, parameters, prepared);
    m_nativeLabelBases = labelBases;
    m_nativeAirGapPositions = airGapPositions;
    if (topologyChanged) {
        const auto start = Clock::now();
        std::size_t band;
        std::vector<std::size_t> ordering;
        if (m_templateOrdering) {
            ordering = view->templateOrdering(band);
        } else {
            const auto adjacency = view->buildAdjacency();
            ordering = view->cuthillMcKeeOrdering(adjacency);
            band = mesh::LogicalMeshView::bandwidth(adjacency, ordering);
        }
        std::vector<std::size_t> newToOld(ordering.size());
        for (std::size_t old = 0; old < ordering.size(); ++old)
            newToOld[ordering[old]] = old;
        m_nativeBandwidth = static_cast<int>(band);
        m_nativeOrdering = std::move(ordering);
        m_nativeNewToOld = std::move(newToOld);
        m_orderingSeconds += std::chrono::duration<double>(Clock::now() - start).count();
        ++m_nativeOrderingBuilds;
    }
    m_nativeView = std::move(view);
    m_nativeMode = true;
}

void FSolverAnalysisBackend::synchronize(const ModelDefinition &model,
                                         const SolveParameters &parameters,
                                         const PreparedAnalysis &prepared,
                                         std::shared_ptr<const mesh::SolverMesh> mesh,
                                         std::uint64_t topologyIdentity, Dirty)
{
    invalidateResult();
    if (!mesh)
        throw std::invalid_argument("FSolver backend requires a mesh");
    m_previousPartition.reset();
    m_nativeMode = false;
    if (m_symbolicCache)
        m_symbolicCache.emplace();
    if (m_blockCache)
        m_blockCache.emplace();
    m_nativeSeed.clear();
    mesh::MeshIdentities keys = prepared.identities;
    // Direct adapters that supply only the original topology token are
    // still conservative, including conventional mesher-driven sessions.
    const bool instanced = keys.layout != 0;
    if (!instanced)
        keys.reference = keys.geometry = topologyIdentity;
    const bool reordered = !m_mesh || !keys.sameOrdering(m_materializedKeys) ||
                           (instanced && m_materializedOrdering.size() != mesh->nodes.size());
    bool reimport = reordered || keys.interfaceData != m_materializedKeys.interfaceData;
    if (!reimport && instanced && m_mesh != mesh) {
        // Label bases and material assignment also affect LoadMesh, even
        // when the template's local region numbers have not changed.
        reimport = prepared.labels.size() != m_solver->labellist.size();
        for (std::size_t i = 0; !reimport && i < prepared.labels.size(); ++i)
            reimport = prepared.labels[i].BlockType != m_solver->labellist[i].BlockType ||
                       prepared.labels[i].IsDefault != m_solver->labellist[i].IsDefault;
        for (std::size_t i = 0; !reimport && i < mesh->elements.size(); ++i)
            reimport = mesh->elements[i].regionAttribute != m_mesh->elements.at(i).regionAttribute;
    }
    configure(model, parameters, prepared);
    if (reimport) {
        m_mesh.reset(); // never reuse an incomplete import on retry
        const auto meshError = m_solver->LoadMesh(*mesh);
        if (meshError != NOERROR)
            throw std::runtime_error("FSolver could not import the session mesh (error " +
                                     std::to_string(meshError) + ")");
        ++m_topologyImports;
        if (reordered) {
            const auto start = Clock::now();
            std::vector<std::pair<std::size_t, std::size_t>> connectivity;
            connectivity.reserve(mesh->edges.size());
            for (const auto &edge : mesh->edges)
                connectivity.emplace_back(edge.first, edge.second);
            if (!instanced)
                std::vector<int>().swap(m_materializedOrdering);
            if (!m_solver->Cuthill(connectivity, instanced ? &m_materializedOrdering : nullptr))
                throw std::runtime_error("FSolver Cuthill-McKee ordering failed");
            m_orderingSeconds += std::chrono::duration<double>(Clock::now() - start).count();
            ++m_orderings;
        } else {
            m_solver->applyNodeOrdering(m_materializedOrdering);
        }
    } else if (keys.geometry != m_materializedKeys.geometry) {
        for (std::size_t i = 0; i < mesh->nodes.size(); ++i) {
            auto &node = m_solver->meshnode.at(m_materializedOrdering[i]);
            node.x = mesh->nodes[i].x * 100.;
            node.y = mesh->nodes[i].y * 100.;
        }
        ++m_coordinateRefreshes;
    }
    m_materializedKeys = keys;
    m_mesh = std::move(mesh);
    positionAirGaps(prepared);
}

TrialSolution FSolverAnalysisBackend::solve(const ModelDefinition &model,
                                            const SolveParameters &parameters,
                                            const PreparedAnalysis &prepared)
{
    invalidateResult();
    m_nativeSolveReport = {};
    m_solver->planarStatistics = {};
    // Static2D/StaticAxisymmetric currently assemble both parts of a fresh
    // linear system on every evaluation.  Keep the two counters separate so
    // future dirty-flag based reuse can be introduced without changing the API.
    ++m_operatorAssemblies;
    ++m_rightHandSideAssemblies;
    m_assemblySnapshot = StaticAssemblySnapshot{};
    if (m_captureStaticAssembly) {
        m_solver->staticAssemblyObserver = [this](femm::LinearSystemBackend<double> &system) {
            ++m_assemblySnapshot.capturedIterations;
            m_assemblySnapshot.dimension = system.dimension();
            m_assemblySnapshot.upperTriangle.clear();
            m_assemblySnapshot.rhs.assign(system.rhs().begin(), system.rhs().end());
            system.for_each_matrix_entry([this](int row, int col, double value) {
                if (col < row)
                    throw std::logic_error("assembly enumeration must use upper triangle");
                m_assemblySnapshot.upperTriangle.push_back({row, col, value});
            });
        };
    } else {
        m_solver->staticAssemblyObserver = {};
    }
    configure(model, parameters, prepared);
    if (parameters.frequency != 0)
        throw std::invalid_argument("FSolverAnalysisBackend currently returns real (zero-frequency) solutions only");

    if (m_partition && (!m_nativeMode || !m_nativeView))
        throw std::invalid_argument("partition verification requires native instanced assembly");
    if (m_nativeMode && m_nativeView) {
        const auto kind = default_backend_kind();
        if (m_condenseNewton && parameters.initialState)
            throw std::invalid_argument("Newton condensation does not import prescribed initial states");
        const bool enabled = parameters.nativeWarmStart && !parameters.initialState;
        if (!enabled || m_nativeSeedBackend != kind)
            m_nativeSeed.clear();
        std::unique_ptr<detail::NativePartitionSnapshot> snapshot;
        const auto attempt = [&](NativeStaticSolveReport &report, const std::vector<double> *seed) {
            if (m_traceChanges)
                snapshot = std::make_unique<detail::NativePartitionSnapshot>();
            return runNativeAttempt(*m_nativeView, m_nativeLabelBases, m_nativeAirGapPositions,
                                    m_nativeOrdering, m_nativeBandwidth, kind, report, enabled, seed, snapshot.get());
        };
        const auto *seed = m_nativeSeed.empty() ? nullptr : &m_nativeSeed;
        auto &first = m_nativeSolveReport.first;
        auto &retry = m_nativeSolveReport.coldRetry;
        bool solved = attempt(first, seed);
        if (!solved && first.seedUsed) {
            // Reset per-attempt circuit/label state as well as the linear system.
            configure(model, parameters, prepared);
            solved = attempt(retry, nullptr);
        }
        if (!solved)
            throw std::runtime_error("native compressed solve failed");
        const auto &successful = retry.status == NativeStaticSolveReport::Status::Converged ? retry : first;
        if (enabled && (successful.finalNonlinearResidual >= 0. || successful.linearResidual >= 0.)) {
            const auto &field = m_lastSystem->solution();
            m_nativeSeed.assign(field.begin(), field.end());
            m_nativeSeedBackend = kind;
        }
        ++m_solves;
        ++m_nativeSolves;
        const std::size_t nodeCount = m_nativeView->nodeCount();
        std::vector<double> allX;
        std::vector<double> allY;
        m_nativeView->allNodeCoordinates(allX, allY);
        TrialSolution result;
        result.real.emplace();
        result.real->nodal.magneticVectorPotential.reserve(nodeCount);
        result.real->nodal.x.reserve(nodeCount);
        result.real->nodal.y.reserve(nodeCount);
        for (std::size_t i = 0; i < nodeCount; ++i) {
            const std::size_t global = m_nativeNewToOld[i];
            result.real->nodal.magneticVectorPotential.push_back(m_lastSystem->rhs()[i]);
            result.real->nodal.x.push_back(allX[global]);
            result.real->nodal.y.push_back(allY[global]);
        }
        for (std::size_t i = 0; i < static_cast<std::size_t>(m_solver->NumCircPropsOrig); ++i) {
            const auto &constraint = parameters.circuitConstraints.at(CircuitId{i});
            CComplex current = constraint.kind == CircuitConstraintKind::PrescribedCurrent
                             ? constraint.value : m_solver->circproplist[i].Amps;
            std::optional<CComplex> voltage;
            if (constraint.kind == CircuitConstraintKind::PrescribedVoltage)
                voltage = constraint.value;
            result.circuits.push_back({CircuitId{i}, current, CComplex(), voltage});
            std::optional<double> realVoltage;
            if (voltage)
                realVoltage = voltage->re;
            result.real->circuits.push_back({CircuitId{i}, current.re, 0.0, realVoltage});
        }
        // Rejected attempts never become the next comparison baseline.
        if (snapshot) {
            snapshot->view = m_nativeView;
            snapshot->angles = m_nativeAirGapPositions;
            m_changes = snapshot->compare(*m_partition, m_previousPartition.get());
            m_previousPartition = std::move(snapshot);
        }
        m_hasNativeSessionResult = true;
        return result;
    }
    m_solver->Aprev.clear();
    if (m_solver->PrevType) {
        if (m_solver->PrevType != 1 && m_solver->PrevType != 2)
            throw std::invalid_argument("unsupported previous solution type");
        for (const auto &material : m_solver->blockproplist)
            if (material.BHpoints && material.LamType > 0)
                throw std::invalid_argument("incremental and frozen solutions require in-plane laminations");
        m_solver->Aprev = previousPotentials(*m_solver);
    }
    auto next = femm::create_backend<double>(femm::default_backend_kind());
    if (!next)
        throw std::runtime_error("FSolver could not create the linear system backend");
    femm::LinearSystemBackend<double> &system = *next;
    system.set_precision(m_solver->Precision);
    if (!system.create(m_solver->NumNodes, m_solver->BandWidth))
        throw std::runtime_error("FSolver could not allocate the linear system");
    const bool solved = m_solver->ProblemType == PLANAR
                      ? m_solver->Static2D(system) : m_solver->StaticAxisymmetric(system);
    if (!solved)
        throw std::runtime_error("FSolver failed to solve the analysis");
    m_lastSystem = std::move(next);
    ++m_solves;

    TrialSolution result;
    result.real.emplace();
    result.real->nodal.magneticVectorPotential.reserve(m_solver->NumNodes);
    for (int i = 0; i < m_solver->NumNodes; ++i)
        result.real->nodal.magneticVectorPotential.push_back(system.rhs()[i]);
    result.real->nodal.x.reserve(m_solver->NumNodes);
    result.real->nodal.y.reserve(m_solver->NumNodes);
    for (const auto &node : m_solver->meshnode) {
        // FSolver stores imported coordinates internally in centimetres.
        result.real->nodal.x.push_back(node.x / 100.0);
        result.real->nodal.y.push_back(node.y / 100.0);
    }
    // Report only the original, user-visible circuits: configure() may have
    // appended internal per-label sub-circuits past NumCircPropsOrig to
    // expand series circuits (see configure()), and those have no entry in
    // circuitConstraints.
    for (std::size_t i = 0; i < static_cast<std::size_t>(m_solver->NumCircPropsOrig); ++i) {
        const auto &constraint = parameters.circuitConstraints.at(CircuitId{i});
        CComplex current = constraint.kind == CircuitConstraintKind::PrescribedCurrent
                         ? constraint.value : m_solver->circproplist[i].Amps;
        std::optional<CComplex> voltage;
        if (constraint.kind == CircuitConstraintKind::PrescribedVoltage)
            voltage = constraint.value;
        result.circuits.push_back({CircuitId{i}, current, CComplex(), voltage});
        std::optional<double> realVoltage;
        if (voltage)
            realVoltage = voltage->re;
        result.real->circuits.push_back({CircuitId{i}, current.re, 0.0, realVoltage});
    }
    return result;
}

void FSolverAnalysisBackend::writeSolution(const std::string &ansPath)
{
    if (m_nativeMode)
        throw std::logic_error("native .ans export is unsupported; use the in-memory native postprocessor");
    if (m_geometryPending || !m_lastSystem)
        throw std::logic_error("there is no solved field to export");
    for (const auto &label : m_solver->labellist)
        if (label.tensor.active)
            throw std::logic_error("legacy .ans cannot represent per-instance permeability tensors");
        else if (label.magnetisationOriginMetres)
            throw std::logic_error("legacy .ans cannot represent a moving magnetisation origin");
    if (ansPath.size() < 4 || ansPath.substr(ansPath.size() - 4) != ".ans")
        throw std::invalid_argument("solution export path must end in .ans");
    m_solver->PathName = ansPath.substr(0, ansPath.size() - 4);
    // The legacy writer handles both planar and axisymmetric static fields.
    const bool written = m_solver->WriteStatic2D(*m_lastSystem);
    if (!written)
        throw std::runtime_error("FSolver could not export the session solution");
}

bool FSolverAnalysisBackend::solveNative(
    const mesh::LogicalMeshView &view, const std::vector<std::size_t> &instanceLabelBase,
    const std::map<std::string, std::pair<double, double>> &airGapPositions,
    const std::vector<std::size_t> &nodePermutation, int bandwidth)
{
    m_hasNativeSessionResult = false;
    m_nativeSeed.clear();
    m_nativeSolveReport = {};

    // An empty permutation requests identity ordering.
    std::vector<std::size_t> identity;
    if (nodePermutation.empty() && bandwidth < 0) {
        identity.resize(view.nodeCount());
        for (std::size_t i = 0; i < identity.size(); ++i)
            identity[i] = i;
    }
    const auto &ordering = identity.empty() ? nodePermutation : identity;
    if (!runNativeAttempt(view, instanceLabelBase, airGapPositions, ordering, bandwidth,
                          default_backend_kind(), m_nativeSolveReport.first))
        return false;
    ++m_solves;
    ++m_nativeSolves;
    return true;
}

bool FSolverAnalysisBackend::runNativeAttempt(
    const mesh::LogicalMeshView &view, const std::vector<std::size_t> &instanceLabelBase,
    const std::map<std::string, std::pair<double, double>> &airGapPositions,
    const std::vector<std::size_t> &ordering, int bandwidth, BackendKind kind,
    NativeStaticSolveReport &report, bool checkNonlinearResidual, const std::vector<double> *seed,
    detail::NativePartitionSnapshot *snapshot)
{
    m_lastSystem.reset();
    report.status = NativeStaticSolveReport::Status::SetupFailure;
    if (!ordering.empty() && ordering.size() != view.nodeCount())
        return false;
    if (bandwidth < 0) {
        const auto adjacency = view.buildAdjacency();
        bandwidth = static_cast<int>(mesh::LogicalMeshView::bandwidth(adjacency, ordering));
    }
    m_solver->NumNodes = static_cast<int>(view.nodeCount());
    m_solver->NumEls = static_cast<int>(view.elementCount());
    auto system = create_backend<double>(kind);
    if (!system)
        return false;
    if (m_nativeMultigrid && m_laggedNewton && !m_verifyNewtonSteps)
        throw std::invalid_argument("lagged PCG supports GAMG only for full reference checks");
    if (m_nativeMultigrid && m_recovery == NativeRecovery::Implicit)
        throw std::invalid_argument("implicit trace PCG does not support multigrid");
    if (m_nativeMultigrid && !system->enableReusableMultigrid())
        throw std::invalid_argument("native multigrid requires the PETSc backend");
    system->set_precision(m_solver->Precision);
    const bool created = kind == BackendKind::Petsc && !view.airGaps().empty()
        ? system->createWithRowSizes(airGapRowSizes(view, ordering))
        : system->create(m_solver->NumNodes, bandwidth);
    if (!created)
        return false;
    // CG tests a preconditioned residual. With GAMG, permeability contrast
    // can hide errors in the final nonlinear load at the usual ILU tolerance.
    // Set this after create(), which resets PETSc's stored precision.
    if (m_nativeMultigrid)
        system->set_precision(std::min(m_solver->Precision, 1e-11));
    const auto createTrace = [this, kind]() {
        auto trace = create_backend<double>(kind);
        if (!trace || (m_nativeMultigrid && !trace->enableReusableMultigrid()))
            throw std::runtime_error("requested retained backend unavailable");
        return trace;
    };
    std::unique_ptr<LinearSystemBackend<double>> retained;
    NativeNewtonCondensation newton;
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
    std::unique_ptr<trace::Direct> direct;
    if (m_newtonCholesky) {
        if (m_nativeMultigrid)
            throw std::invalid_argument("interface Cholesky cannot use GAMG");
        direct = std::make_unique<trace::Direct>();
        newton.cholesky = direct.get();
    }
#endif
    // Copy only shared handles to immutable patterns. Do not publish a
    // replacement from a rejected iteration or unsuccessful attempt.
    auto symbolic = m_symbolicCache;
    if (symbolic) {
        symbolic->gram = m_newtonGram;
        symbolic->study = m_gramStudy;
    }
    if (m_condenseNewton) {
        newton.symbolic = symbolic ? &*symbolic : nullptr;
        newton.hybrid = m_hybridNewton;
        newton.twoWorkers = m_twoWorkers;
        newton.lagged = m_laggedNewton;
        newton.trialLimit = m_laggedTrialLimit;
        newton.warmAssemblyLimit = m_newtonWarmLimit;
        newton.createTrace = createTrace;
        newton.verifySteps = m_verifyNewtonSteps;
        newton.observeTangent = m_observeTangent;
        newton.observeTrace = m_observeTrace;
        newton.observeSchur = m_observeSchur;
    } else if (m_solveRetained)
        retained = createTrace();
    if (m_solver->Static2DNative(view, instanceLabelBase, *system, airGapPositions,
                                 ordering, &report, checkNonlinearResidual, seed, m_cacheStiffness,
                                 m_batchVolume, m_partition.get(), m_observeBlock, retained.get(), m_recovery,
                                 m_blockCache ? &*m_blockCache : nullptr, m_linearQualification,
                                 m_condenseNewton ? &newton : nullptr, snapshot) != 1)
        return false;
    if (symbolic)
        m_symbolicCache = std::move(symbolic);
    m_lastSystem = std::move(system);
    return true;
}

const femm::LinearSystemBackend<double> &FSolverAnalysisBackend::nativeSystem() const
{
    if (m_geometryPending || !m_lastSystem)
        throw std::logic_error("there is no solved field; call solveNative first");
    return *m_lastSystem;
}

std::unique_ptr<FSolver> FSolverAnalysisBackend::expandNativePostprocessingGeometry() const
{
    if (!hasNativeSessionResult() || !m_nativeView || !m_lastSystem)
        throw std::logic_error("post-processing requires a completed native session solve");

    const auto &view = *m_nativeView;
    m_outputExpansions.fetch_add(1, std::memory_order_relaxed);
    mesh::SolverMesh geometry;
    geometry.nodes.resize(view.nodeCount());
    std::vector<std::size_t> logicalToDof(view.nodeCount());
    for (std::size_t i = 0; i < m_nativeNewToOld.size(); ++i) {
        const auto logical = m_nativeNewToOld[i];
        logicalToDof.at(logical) = i;
        view.nodeCoordinates(logical, geometry.nodes[i].x, geometry.nodes[i].y);
        geometry.nodes[i].boundaryMarker = view.nodeBoundaryMarker(logical);
    }
    geometry.elements.resize(view.elementCount());
    for (std::size_t i = 0; i < geometry.elements.size(); ++i) {
        auto &element = geometry.elements[i];
        const auto nodes = view.elementNodes(i);
        for (std::size_t j = 0; j < nodes.size(); ++j)
            element.nodes[j] = logicalToDof.at(nodes[j]);
        const auto attribute = view.elementRegionAttribute(i);
        if (attribute > 0)
            element.regionAttribute = static_cast<int>(
                m_nativeLabelBases.at(view.elementInstance(i)) + attribute);
    }
    geometry.airGaps = view.airGaps();
    for (auto &gap : geometry.airGaps) {
        for (auto &point : gap.quadraturePoints)
            for (auto &node : point.nodes) node = logicalToDof.at(node);
        for (auto &point : gap.innerRing) point.node = logicalToDof.at(point.node);
        for (auto &point : gap.outerRing) point.node = logicalToDof.at(point.node);
        for (auto &node : gap.nodeIndices) node = logicalToDof.at(node);
    }

    auto output = std::make_unique<FSolver>();
    output->Frequency = m_solver->Frequency;
    output->LengthUnits = m_solver->LengthUnits;
    output->ProblemType = m_solver->ProblemType;
    output->NumBlockLabels = m_solver->NumBlockLabels;
    output->NumBlockProps = m_solver->NumBlockProps;
    output->NumCircProps = m_solver->NumCircProps;
    output->NumCircPropsOrig = m_solver->NumCircPropsOrig;
    output->labellist = m_solver->labellist;
    output->blockproplist = m_solver->blockproplist;
    output->circproplist = m_solver->circproplist;
    output->nodeproplist = m_solver->nodeproplist;
    output->lineproplist = m_solver->lineproplist;
    if (output->LoadMesh(geometry) != NOERROR)
        throw std::runtime_error("could not open expanded native post-processing geometry");
    for (auto &gap : output->agelist) {
        const auto requested = m_nativeAirGapPositions.find(gap.BdryName);
        if (requested != m_nativeAirGapPositions.end())
            gap.positionRings(requested->second.first, requested->second.second);
    }
    return output;
}

const FSolver &FSolverAnalysisBackend::solvedSolver() const
{
    if (m_geometryPending || !m_lastSystem) throw std::logic_error("there is no solved field; call solve first");
    return *m_solver;
}

const femm::LinearSystemBackend<double> &FSolverAnalysisBackend::solvedSystem() const
{
    if (m_geometryPending || !m_lastSystem) throw std::logic_error("there is no solved field; call solve first");
    return *m_lastSystem;
}

} // namespace femm
