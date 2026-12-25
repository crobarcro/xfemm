/*
   Instanced-vs-conventional magnetostatic solver benchmark.

   Three methods are available:

     conventional  mesh the full .fem geometry with Tangle and solve it;
     materialized  mesh each tile once, expand the InstancedMesh into a
                   SolverMesh, and solve that;
     native        mesh each tile once, build a compact LogicalMeshView, and
                   solve through the compressed native assembly.

   Run one method per process (the shell runner does this) so peak RSS is not
   contaminated by an earlier method. Each row reports topology counts, stored
   and expanded mesh bytes, meshing/view/solve wall time, a field checksum for
   sanity, and the process peak resident set size.
*/

#ifdef XFEMM_GAMG_STUDY
#include "GamgStudy.h"
#endif
#include "LocalProfile.h"
#include "AnalysisSession.h"
#include "femmconstants.h"
#include "fpproc.h"
#include "FSolverAnalysisBackend.h"
#include "LocalArchive.h"
#include "NativeMachineOutputs.h"
#include "NativeMatrixFieldEquivalence.h"
#include "NativeTangentCheck.h"
#include "NativeLocalSchur.h"
#include "FemmReader.h"
#include "TangleMesherBackend.h"
#include "TiledModel.h"
#include "TiledModelJson.h"
#include "TiledModelMesher.h"
#include "mesh/LogicalMeshView.h"
#include "mesh/ElementPartition.h"
#include "linsolve/LinearSystemBackend.h"
#include "linsolve/backend_factory.h"

#include <sys/resource.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;
using femm::AnalysisSession;
using femm::FSolverAnalysisBackend;
using femm::ModelDefinition;
using femm::TrialSolution;

enum class Verification { None, Local, Schur, Retained, Recover, Refactor };

femm::NativeRecovery recoveryPolicy(Verification verify)
{
    if (verify == Verification::Recover)
        return femm::NativeRecovery::KeepFactors;
    if (verify == Verification::Refactor)
        return femm::NativeRecovery::Refactor;
    return femm::NativeRecovery::None;
}

bool retainedSolve(Verification verify)
{
    return verify == Verification::Retained || recoveryPolicy(verify) != femm::NativeRecovery::None;
}

struct Options {
    std::string method = "all";
    std::string tiled;
    std::string partitionInput;
    std::string linearExperiment;
    bool sweep = false;
    std::string reuseSweep, reusePartition, qualification, fieldFile, newton;
    bool cachedFirst = false, implicitSweep = false;
    Verification verify = Verification::None;
    bool tightPrecision = false;
    std::string templateCache;
    std::string redraw;
    int repeats = 1;
    bool details = false;
    bool warmStep = false;
    double nextAngle = 0.;
    bool multigrid = false, explicitMultigrid = false;
    bool templateOrdering = false;
#ifdef XFEMM_GAMG_STUDY
    bool guard = false;
#endif
    int instanceDivisor = 1;
    bool sectorReference = false;
    bool torqueRefinement = false;
    double innerAngle = 0.0;
    double outerAngle = 0.0;
    bool batchVolume = false;
    std::string stiffnessCache;
    bool setAngle = false;
    std::string matched, gramStudy;
    bool newtonAMD = false, captureLocal = false, localGram = false, nativeOutputs = false;
    double tileSize = 0.;
    bool qualifyNewton = false;
    bool tooth() const {
        return (qualifyNewton && reuseSweep == "tooth") || newton == "tooth" || newton == "symbolic" || newton == "hybrid-tooth" ||
               newton == "warm-tooth" || newton == "lagged-tooth";
    }
};

struct Report {
    std::string method;
    std::size_t nodes = 0;
    std::size_t elements = 0;
    std::size_t storedBytes = 0;
    std::size_t expandedBytes = 0;
    double meshSeconds = 0.0;
    double setupSeconds = 0.0;
    double firstSolveSeconds = 0.0;
    double solveSeconds = 0.0;
    double sumA2 = 0.0;
    std::size_t bandwidth = 0;
    long rssKb = 0;
};

double elapsed(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

long peakRssKb()
{
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    return usage.ru_maxrss; // KiB on Linux
}

double fieldChecksum(const TrialSolution &trial)
{
    if (!trial.real)
        return 0.0;
    double sum = 0.0;
    for (double value : trial.real->nodal.magneticVectorPotential)
        sum += value * value;
    return sum;
}

double median(std::vector<double> values)
{
    if (values.empty())
        return 0.0;
    std::sort(values.begin(), values.end());
    const auto middle = values.size() / 2;
    return values.size() % 2 ? values[middle] : (values[middle - 1] + values[middle]) / 2.;
}

std::unique_ptr<femm::FemmProblem> readProblem(const std::string &path)
{
    auto problem = std::make_unique<femm::FemmProblem>(femm::FileType::MagneticsFile);
    auto view = std::shared_ptr<femm::FemmProblem>(problem.get(), [](femm::FemmProblem *) {});
    femm::MagneticsReader reader(view, std::cerr);
    if (reader.parse(path) != femm::F_FILE_OK)
        throw std::runtime_error("could not parse " + path);
    return problem;
}

/** Name of the first periodic/antiperiodic AGE boundary, if any. */
std::string airGapBoundaryName(const femm::tiled::TiledModel &model)
{
    for (const auto &property : model.boundaryProps) {
        const auto *boundary = dynamic_cast<const femm::CMBoundaryProp *>(property.get());
        if (boundary && (boundary->BdryFormat == 6 || boundary->BdryFormat == 7))
            return boundary->BdryName;
    }
    return {};
}

void runRepeats(AnalysisSession &session, const Options &options, Report &report,
                const FSolverAnalysisBackend &solver, const std::string &gap = {})
{
    std::vector<double> times, volumeTimes;
    for (int repeat = 0; repeat < options.repeats; ++repeat) {
        if (repeat && options.warmStep)
            session.setAirGapAngle(session.model().airGap(gap), options.nextAngle, options.outerAngle);
        const auto start = Clock::now();
        const TrialSolution trial = session.solve();
        times.push_back(elapsed(start));
        report.sumA2 = fieldChecksum(trial);
        const auto &attempt = solver.nativeSolveReport();
        volumeTimes.push_back(attempt.first.volumeAssemblySeconds + attempt.coldRetry.volumeAssemblySeconds);
        if (options.details) {
            const auto &stats = solver.solvedSolver().planarStatistics;
            // Session counters and peak RSS are cumulative. Phase timers are per solve.
            std::cout << std::setprecision(17)
                      << "step=" << repeat << " solve_s=" << times.back()
                      << " nonlinear_s=" << stats.nonlinearSeconds
                      << " assembly_s=" << stats.assemblySeconds
                      << " linear_s=" << stats.linearSeconds
                      << " assemblies=" << stats.assemblies << " linear_solves=" << stats.linearSolves
                      << " iterations=" << stats.iterations << " volume_s=" << volumeTimes.back()
                      << " h1_reuses=" << attempt.first.stiffnessReuses
                      << " batches=" << attempt.first.volumeBatches
                      << " seeded=" << attempt.first.seedUsed
                      << " retry=" << (attempt.coldRetry.status != femm::NativeStaticSolveReport::Status::NotRun)
                      << " residual=" << (attempt.coldRetry.assemblies ?
                          attempt.coldRetry.finalNonlinearResidual : attempt.first.finalNonlinearResidual)
                      << " order_s=" << solver.orderingSeconds()
                      << " orders=" << solver.orderingCount() + solver.nativeOrderingBuildCount()
                      << " imports=" << solver.topologyImportCount()
                      << " views=" << session.viewGenerationCount()
                      << " materializations=" << session.materializationCount()
                      << " generations=" << session.meshGenerationCount()
                      << " peak_KiB=" << peakRssKb() << " sumA2=" << report.sumA2 << '\n';
        }
    }
    if (!options.stiffnessCache.empty()) {
        const auto &stats = solver.nativeSolveReport().first;
        std::cerr << "cache=" << options.stiffnessCache << " median_volume_s=" << median(volumeTimes)
                  << " assemblies=" << stats.assemblies << " entries=" << stats.stiffnessEntries
                  << " reuses=" << stats.stiffnessReuses << " batches=" << stats.volumeBatches << '\n';
    }
    report.firstSolveSeconds = times.front();
    report.solveSeconds = median(times);
}

// Export the welded machine incidence and constraint support for the offline
// L1 survey. This is a benchmark intermediate, not a mesh interchange format.
void writePartitionInput(const std::string &path, const AnalysisSession &session,
                         const femm::tiled::TiledModel &model)
{
    const auto &view = *session.logicalView();
    if (model.tiles.size() != 2 || model.tiles[0].name != "rotor" ||
        model.tiles[1].name != "stator" || view.airGaps().size() != 1)
        throw std::runtime_error("partition survey expects rotor, stator and one AGE");
    const auto &gap = view.airGaps().front();
    if (gap.innerRing.empty() || gap.outerRing.empty() || !gap.totalArcElements ||
        gap.quadraturePoints.size() != gap.totalArcElements + 1)
        throw std::runtime_error("partition survey requires complete moving AGE support");

    std::vector<int> flags(view.nodeCount(), 0);
    for (const auto &point : gap.innerRing)
        flags.at(point.node) |= 1;
    for (const auto &point : gap.outerRing)
        flags.at(point.node) |= 2;
    for (const auto node : gap.nodeIndices)
        flags.at(node) |= 4;
    for (const auto &point : gap.quadraturePoints)
        for (auto node : point.nodes)
            flags.at(node) |= 4;

    // Mirror native_static2d point and fixed-line marker decoding. Keep
    // both prescribed and source points in the retained system.
    for (std::size_t i = 0; i < view.nodeCount(); ++i) {
        const auto marker = view.nodeBoundaryMarker(i);
        if (marker > 1) {
            const auto &point = *model.pointProps.at(marker - 2);
            flags[i] |= (point.J.re == 0 && point.J.im == 0) ? 8 : 16;
        }
    }
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(path);
    out << std::setprecision(17) << view.nodeCount() << ' ' << view.elementCount() << ' '
        << view.periodicConstraints().size() << ' ' << gap.quadraturePoints.size() << '\n';
    const auto bases = session.instanceLabelBases();
    const auto &prepared = session.prepared();
    for (std::size_t e = 0; e < view.elementCount(); ++e) {
        const auto nodes = view.elementNodes(e);
        const auto markers = view.elementEdgeMarkers(e);
        for (int j = 0; j < 3; ++j) {
            const int side = markers[j] < 0 ? -(markers[j] + 2) : -1;
            if (side >= 0 && model.boundaryProps.at(side)->BdryFormat == 0) {
                flags.at(nodes[j]) |= 8;
                flags.at(nodes[(j + 1) % 3]) |= 8;
            }
            out << nodes[j] << ' ';
        }
        const auto p = view.elementProvenance(e);
        const auto attr = view.elementRegionAttribute(e);
        if (attr <= 0)
            throw std::runtime_error("partition survey expects explicit regions");
        const int block = prepared.labels.at(bases.at(p.instanceIndex) + attr - 1).BlockType;
        const auto &material = prepared.materials.at(block);
        const int kind = material.BHpoints > 0 ? 2 : (material.BlockName == "Air" ? 1 : 0);
        out << p.instanceIndex << ' ' << p.templateIndex << ' ' << p.localElement << ' '
            << kind << ' ' << block << '\n';
    }
    std::vector<double> x, y;
    view.allNodeCoordinates(x, y);
    for (std::size_t i = 0; i < view.nodeCount(); ++i)
        out << x[i] << ' ' << y[i] << ' ' << flags[i] << '\n';
    for (const auto &pair : view.periodicConstraints()) {
        const bool anti = pair.periodicity == femm::mesh::SolverMesh::Periodicity::Antiperiodic;
        out << pair.first << ' ' << pair.second << ' ' << (anti ? -1 : 1) << '\n';
    }
    for (const auto &point : gap.quadraturePoints)
        out << point.nodes[0] << ' ' << point.nodes[1] << ' '
            << point.nodes[2] << ' ' << point.nodes[3] << '\n';
    out.close();
}

// Compare [0, S*z-g] with the unmodified local equations. The retained
// rows generally have nonzero reactions (neighbours and AGE are absent).
double actionError(const femm::NativeLocalBlock &block, const femm::NativeLocalSchur &s,
                   const std::vector<double> &x)
{
    const auto n = block.interior;
    std::vector<double> error(x.size()), scale(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        error[i] = -block.rows[i].rhs;
        scale[i] = std::abs(error[i]);
    }
    const auto add = [&](std::size_t i, double term) {
        error[i] += term;
        scale[i] += std::abs(term);
    };
    for (std::size_t i = 0; i < x.size(); ++i)
        for (const auto &entry : block.rows[i].upper) {
            add(i, entry.second * x[entry.first]);
            if (entry.first != i)
                add(entry.first, entry.second * x[i]);
        }
    for (std::size_t i = n; i < x.size(); ++i) {
        error[i] += s.load()[i - n];
        for (std::size_t j = n; j < x.size(); ++j)
            error[i] -= s.coefficient(i - n, j - n) * x[j];
    }
    double worst = 0., norm = 0.;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!std::isfinite(error[i]) || !std::isfinite(scale[i]))
            throw std::runtime_error("non-finite Schur action");
        worst = std::max(worst, std::abs(error[i]));
        norm = std::max(norm, scale[i]);
    }
    return worst / std::max(norm, 1.e-30);
}

struct SchurChecks {
    std::size_t domains = 0, entries = 0, packed = 0, peakPanel = 0;
    double factor = 0., form = 0., control = 0., probe = 0.;

    void verify(std::size_t domain, const femm::NativeLocalBlock &block,
                const std::vector<std::size_t> &ordering, const std::vector<double> &field)
    {
        const auto start = Clock::now();
        const femm::NativeLocalSchur s(domain, block);
        form += std::chrono::duration<double>(Clock::now() - start).count() - s.factorSeconds();
        factor += s.factorSeconds();
        ++domains;
        entries += s.factorEntries();
        packed += s.packedBytes();
        peakPanel = std::max(peakPanel, s.panelBytes());

        std::vector<double> x;
        for (auto node : block.nodes)
            x.push_back(field.at(ordering.at(node)));
        control = std::max(control, actionError(block, s, x));

        // Zero trace isolates g. A second trace excites modes absent in
        // the machine solution. Substitute independently using sparse Kib.
        const auto n = block.interior;
        for (bool zero : {true, false}) {
            for (std::size_t i = n; i < x.size(); ++i)
                x[i] = zero ? 0. : std::sin(1.7 * (block.nodes[i] + 1));
            std::vector<double> rhs(n);
            for (std::size_t i = 0; i < n; ++i) {
                rhs[i] = block.rows[i].rhs;
                for (const auto &entry : block.rows[i].upper)
                    if (entry.first >= n)
                        rhs[i] -= entry.second * x[entry.first];
            }
            const auto interior = s.solveInterior(std::move(rhs));
            std::copy(interior.begin(), interior.end(), x.begin());
            probe = std::max(probe, actionError(block, s, x));
        }
        if (probe > 1.e-10 || control > 1.e-6) {
            std::ostringstream message;
            message << "Schur action failed in domain " << domain
                    << " probe=" << probe << " control=" << control;
            throw std::runtime_error(message.str());
        }
    }
};

struct CircuitOutput {
    std::string name;
    CComplex current, flux, voltage;
};

struct MachineLoads {
    double torque = 0.;
    CComplex fx = 0., fy = 0.;
};

// Exercise the public postprocessor on each native solution before the
// next solve replaces it. TrialSolution does not calculate linkage.
std::vector<CircuitOutput> nativeCircuits(const AnalysisSession &session,
                                          const FSolverAnalysisBackend &backend,
                                          MachineLoads *loads = nullptr,
                                          const std::string &gap = {}, bool ring = false, bool windingForce = false)
{
    FPProc post;
    if (!post.OpenNativeDocument(session.model().problem(), backend) || post.circproplist.empty())
        throw std::runtime_error("cannot open native machine circuits");
    if (loads && (post.gapDCTorqueIntegral(gap, loads->torque) != FPProcError::NoError ||
        (ring && post.gapDCForceIntegral(gap, loads->fx, loads->fy) != FPProcError::NoError)))
        throw std::runtime_error("cannot evaluate machine AGE loads");
    // AGE force is defined only on a full ring. Select the actual
    // winding labels for a nontrivial Lorentz force on the sector.
    if (loads && windingForce) {
        for (auto &label : post.blocklist)
            label.IsSelected = label.InCircuit >= 0;
        loads->fx = post.BlockIntegral(11);
        loads->fy = post.BlockIntegral(12);
    }
    std::vector<CircuitOutput> result;
    for (std::size_t i = 0; i < post.circproplist.size(); ++i) {
        const auto &c = post.circproplist[i];
        result.push_back({c.CircName, c.Amps, post.GetFluxLinkage(i), post.GetVoltageDrop(i)});
    }
    return result;
}

std::pair<double, double> compareCircuits(const std::vector<CircuitOutput> &referenceCircuits,
                                          const std::vector<CircuitOutput> &circuits)
{
    if (circuits.size() != referenceCircuits.size())
        throw std::runtime_error("recovered circuit count differs");
    double fluxError = 0., voltageError = 0.;
    for (std::size_t k = 0; k < circuits.size(); ++k) {
        const auto &ref = referenceCircuits[k];
        const auto &c = circuits[k];
        const auto df = abs(c.flux - ref.flux), dv = abs(c.voltage - ref.voltage);
        if (c.name != ref.name || !(abs(c.current - ref.current) < 1.e-12 &&
            df < 1.e-8 + 1.e-4 * abs(ref.flux) && dv < 1.e-10 + 1.e-6 * abs(ref.voltage)))
            throw std::runtime_error("recovered native circuit differs from direct solve");
        fluxError = std::max(fluxError, df);
        voltageError = std::max(voltageError, dv);
    }
    return {fluxError, voltageError};
}

// Compare the same ordering before and after local assembly. Keep the
// ordinary full-system capture as the independent control for both plans.
void verifyLocalAssembly(AnalysisSession &session, FSolverAnalysisBackend &backend,
                         const TrialSolution &control, const std::vector<std::size_t> &tiles,
                         const std::vector<std::size_t> &triples, double angle, double current,
                         const std::vector<std::size_t> &ordering, Verification verify,
                         const std::string &drive)
{
    using Partition = femm::mesh::ElementPartition;
    const auto view = session.logicalView();
    const auto reference = backend.staticAssemblySnapshot();
    const auto values = backend.solvedSystem().solution();
    const std::vector<double> field(values.begin(), values.end());
    std::vector<std::size_t> identity(view->nodeCount());
    std::iota(identity.begin(), identity.end(), 0);
    const bool ring = view->instanceCount() == 42;
    std::vector<CircuitOutput> referenceCircuits;
    if (recoveryPolicy(verify) != femm::NativeRecovery::None)
        referenceCircuits = nativeCircuits(session, backend);
    for (bool grouped : {true, false}) {
        SchurChecks checks;
        femm::NativeBlockObserver observe;
        if (verify == Verification::Schur)
            observe = [&](std::size_t domain, const femm::NativeLocalBlock &block) {
                checks.verify(domain, block, ordering, field);
            };
        backend.setNativeAssemblyPartition(std::make_shared<Partition>(
            Partition::byInstance(*view, grouped ? triples : tiles)), std::move(observe),
            retainedSolve(verify), recoveryPolicy(verify));
        struct ResetPartition {
            FSolverAnalysisBackend &backend;
            ~ResetPartition() { backend.setNativeAssemblyPartition(nullptr); }
        } reset{backend};
        const auto start = Clock::now();
        const auto trial = session.solve();
        const auto solveSeconds = elapsed(start);
        const auto &report = backend.nativeSolveReport().first;
        const auto &actual = backend.staticAssemblySnapshot();
        const auto x = backend.solvedSystem().solution();
        const auto retained = grouped ? (ring ? 3480u : 756u) : (ring ? 6048u : 1184u);
        if (report.domains != (grouped ? view->instanceCount() * 3 / 7 : view->instanceCount()) ||
            report.retainedDofs != retained || report.localElements != view->elementCount() ||
            report.globalElements || !report.iiEntries || !report.ibEntries || !report.bbEntries ||
            session.logicalView() != view || session.materializationCount() || backend.topologyImportCount() ||
            backend.nativeOrderingBuildCount() != 1 || actual.capturedIterations != 1)
            throw std::runtime_error("unexpected machine partition or assembly path");
        const auto matrix = xfemm_test::compareAssemblySnapshots(
            reference, actual, identity, field, std::vector<double>(x.begin(), x.end()));
        if (!matrix.passed)
            throw std::runtime_error(matrix.message);
        const auto potential = xfemm_test::compareNodalSolutions(control, trial);
        if (!potential.passed)
            throw std::runtime_error(potential.message);
        std::cout << std::setprecision(17) << "local_check nodes=" << view->nodeCount()
                  << " current_A=" << current << " inner_deg=" << angle
                  << " partition=" << (grouped ? "triples" : "tiles")
                  << " domains=" << report.domains << " retained=" << report.retainedDofs
                  << " ii=" << report.iiEntries << " ib=" << report.ibEntries
                  << " bb=" << report.bbEntries << " max_K=" << matrix.maximumMatrixDifference
                  << " max_rhs=" << matrix.maximumRhsDifference << " max_A=" << potential.maxAbsoluteError
                  << " residual=" << matrix.nativeRelativeResidual << std::endl;
        if (retainedSolve(verify)) {
            const auto &z = report.retained;
            if (z.fullRows.size() != retained || z.values.size() != retained || !z.upperEntries)
                throw std::runtime_error("incomplete retained solve");
            const auto &referenceA = control.real.value().nodal.magneticVectorPotential;
            double error = 0., scale = 0.;
            for (std::size_t i = 0; i < retained; ++i) {
                const double value = referenceA.at(z.fullRows[i]);
                scale = std::max(scale, std::abs(value));
                error = std::max(error, std::abs(value - z.values[i] * (PI * 4.e-05)));
            }
            const xfemm_test::EquivalenceOptions limits;
            const double allowed = limits.absoluteTolerance + limits.relativeTolerance * scale;
            if (error > allowed) {
                std::ostringstream diagnostic;
                diagnostic << "retained field differs from direct native solve: max_A=" << error
                           << " allowed=" << allowed << " residual=" << z.residual
                           << " iterations=" << z.iterations;
                throw std::runtime_error(diagnostic.str());
            }
            std::cout << "retained_check nodes=" << view->nodeCount()
                      << " drive=" << drive << " current_A=" << current << " inner_deg=" << angle
                      << " partition=" << (grouped ? "triples" : "tiles")
                      << " domains=" << report.domains << " retained=" << retained
                      << " upper_nnz=" << z.upperEntries << " iterations=" << z.iterations
                      << " schur_s=" << z.schurSeconds << " assembly_s=" << z.assemblySeconds
                      << " solve_s=" << z.solveSeconds
                      << " residual=" << z.residual << " max_A=" << error << std::endl;
        }
        if (recoveryPolicy(verify) != femm::NativeRecovery::None) {
            const auto &z = report.retained;
            if (!z.recovered || !z.recoveryPayloadBytes || report.linearIterations !=
                static_cast<std::size_t>(z.iterations))
                throw std::runtime_error("expected only a retained solve and back substitution");
            const auto &a = trial.real.value().nodal.magneticVectorPotential;
            for (std::size_t i = 0; i < x.size(); ++i)
                if (a.at(i) != x[i] * (PI * 4.e-05))
                    throw std::runtime_error("recovered physical units or row order differ");
            const auto circuits = nativeCircuits(session, backend);
            const auto errors = compareCircuits(referenceCircuits, circuits);
            std::cout << "recovery_check nodes=" << view->nodeCount()
                      << " policy=" << (verify == Verification::Recover ? "keep" : "refactor")
                      << " drive=" << drive << " partition=" << (grouped ? "triples" : "tiles")
                      << " retained=" << retained << " payload_bytes=" << z.recoveryPayloadBytes
                      << " recovery_s=" << z.recoverySeconds << " check_s=" << z.checkSeconds
                      << " session_s=" << solveSeconds << " interior_residual=" << z.interiorResidual
                      << " full_residual=" << z.fullResidual << " max_A=" << potential.maxAbsoluteError
                      << " max_flux_Wb=" << errors.first << " max_voltage_V=" << errors.second
                      << std::endl;
        }
        if (verify == Verification::Schur) {
            if (checks.domains != report.domains)
                throw std::runtime_error("incomplete local Schur verification");
            std::cout << "schur_check nodes=" << view->nodeCount()
                      << " current_A=" << current << " inner_deg=" << angle
                      << " partition=" << (grouped ? "triples" : "tiles")
                      << " domains=" << checks.domains << " retained=" << report.retainedDofs
                      << " factor_nnz=" << checks.entries << " packed_bytes=" << checks.packed
                      << " peak_panel_bytes=" << checks.peakPanel << " factor_s=" << checks.factor
                      << " form_s=" << checks.form << " probe_error=" << checks.probe
                      << " control_error=" << checks.control << std::endl;
        }
    }
}

constexpr double sweepAngles[] = {0., 4., 5.25, 8., 12., 16., 20., 24., 28., 32.,
                             36., 40., 44., 48., 52., 56., 60.};

// Test-only capture of the full constrained equations, before any elimination.
// Keep the independent native field and solver numbering for recovery checks.
void exportLinearExperiment(const std::string &prefix, AnalysisSession &session,
                            FSolverAnalysisBackend &backend, const femm::tiled::TiledModel &model,
                            bool sweep, Verification verify)
{
    using Partition = femm::mesh::ElementPartition;
    const auto snapshot = session.logicalView();
    const auto &view = *snapshot;
    const auto rotors = model.tiles.at(0).repeat.count;
    const bool independent = retainedSolve(verify) && rotors == 6;
    if (independent && !view.periodicConstraints().empty())
        throw std::runtime_error("independent ring drive requires a closed ring");
    if ((rotors != 1 && rotors != 6) || view.instanceCount() != 7 * rotors ||
        model.circuitProps.size() != (independent ? 4u : 3u))
        throw std::runtime_error("linear experiment requires the radial machine sector or ring");
    writePartitionInput(prefix + ".mesh", session, model);

    std::vector<std::size_t> tiles, triples;
    for (std::size_t i = 0; i < view.instanceCount(); ++i) {
        tiles.push_back(i);
        triples.push_back(i < rotors ? i : rotors + (i - rotors) / 3);
    }
    std::ofstream ownership;
    ownership.exceptions(std::ios::failbit | std::ios::badbit);
    ownership.open(prefix + ".owners");
    for (const auto &owners : {tiles, triples}) {
        const auto partition = Partition::byInstance(view, owners);
        ownership << partition.ranges().size() << '\n';
        for (const auto &range : partition.ranges())
            ownership << range.first << ' ' << range.end << ' ' << range.owner << '\n';
    }
    ownership.close();

    // Retain the fixture's constant permeabilities, magnetisation, winding,
    // point conditions, AGE and closures. Only remove the B-H curve.
    session.setMaterialProperty(session.model().material("1117 Steel"),
                                femm::MaterialProperty::BHCurve, femm::BHCurve{});
    backend.setStaticAssemblyCapture(true);
    std::size_t bandwidth;
    const auto ordering = view.templateOrdering(bandwidth);
    std::vector<double> x, y;
    view.allNodeCoordinates(x, y);
    struct Step {
        std::string suffix;
        double current;
        double innerDegrees;
    };
    std::vector<Step> steps;
    std::ofstream manifest;
    if (sweep) {
        manifest.exceptions(std::ios::failbit | std::ios::badbit);
        manifest.open(prefix + ".sweep");
        manifest << "point,inner_deg,native_s\n" << std::setprecision(17);
        // One rotor repeat at fixed balanced current, including a fractional offset.
        for (double angle : sweepAngles)
            steps.push_back({".step" + std::to_string(steps.size()), 1.25, angle});
    } else {
        steps = {{".zero", 0., 0.}, {".loaded", 1.25, 0.}, {".moved", 1.25, 5.25}};
    }
    if (independent)
        steps.push_back({".reversed", 1.25, 5.25});
    std::vector<double> movedA;
    std::size_t point = 0;
    for (const Step &step : steps) {
        const double current = step.current;
        if (step.innerDegrees != 0.)
            session.setAirGapAngle(session.model().airGap(airGapBoundaryName(model)),
                                   step.innerDegrees, 0.);
        else
            for (std::size_t i = 0; i < 3; ++i)
                session.setCircuitCurrent(femm::CircuitId{i}, CComplex(i == 0 ? current : -.5 * current));
        if (independent)
            session.setCircuitCurrent(session.model().circuit("local_slot0"),
                                      step.suffix == ".reversed" ? -current : current);
        const auto start = Clock::now();
        const auto trial = session.solve();
        const double seconds = elapsed(start);
        const auto &system = backend.staticAssemblySnapshot();
        const auto &solution = backend.solvedSystem().solution();
        const auto &field = trial.real.value().nodal;
        if (session.logicalView() != snapshot || system.capturedIterations != 1 || system.rhs.size() != view.nodeCount() ||
            session.materializationCount() || backend.topologyImportCount() ||
            backend.nativeOrderingBuildCount() != 1)
            throw std::runtime_error("expected one native linear assembly per drive");
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.open(prefix + step.suffix);
        out << std::setprecision(17) << system.dimension << ' ' << system.upperTriangle.size() << '\n';
        for (std::size_t i = 0; i < view.nodeCount(); ++i) {
            const auto j = ordering.at(i);
            if (field.x.at(j) != x[i] || field.y.at(j) != y[i])
                throw std::runtime_error("solver permutation mismatch");
            out << j << ' ' << system.rhs[j] << ' ' << solution[j] << ' '
                << field.magneticVectorPotential[j] << '\n';
        }
        for (const auto &entry : system.upperTriangle)
            out << entry.row << ' ' << entry.column << ' ' << entry.value << '\n';
        out.close();
        if (sweep)
            manifest << point++ << ',' << step.innerDegrees << ',' << seconds << std::endl;
        std::cout << "linear_experiment current_A=" << current << " inner_deg=" << step.innerDegrees
                  << " nodes=" << view.nodeCount()
                  << " native_s=" << seconds << " stored_bytes=" << view.storedByteCount() << '\n';
        if (independent && step.suffix == ".moved")
            movedA = field.magneticVectorPotential;
        if (independent && step.suffix == ".reversed") {
            double change = 0.;
            for (std::size_t i = 0; i < view.nodeCount(); ++i)
                change = std::max(change, std::abs(movedA.at(i) - field.magneticVectorPotential[i]));
            if (change < 1.e-7)
                throw std::runtime_error("independent winding has no measurable effect");
            std::cout << "slot_reversal max_delta_A=" << change << std::endl;
        }
        if (verify != Verification::None)
            verifyLocalAssembly(session, backend, trial, tiles, triples, step.innerDegrees, current,
                                ordering, verify, step.suffix.substr(1));
    }
}

ModelDefinition machineProblem(const femm::tiled::TiledModel &model)
{
    std::unique_ptr<femm::FemmProblem> owned = femm::tiled::buildTileProblem(model, 0);
    owned->nodelist.clear();
    owned->linelist.clear();
    owned->arclist.clear();
    owned->labellist.clear();
    owned->pathName.clear();

    return ModelDefinition(std::move(owned));
}

std::shared_ptr<femm::mesh::ElementPartition> machinePartition(
    AnalysisSession &session, const femm::tiled::TiledModel &model, const Options &options)
{
    using Partition = femm::mesh::ElementPartition;
    const auto view = session.logicalView();
    const auto rotors = model.tiles.at(0).repeat.count;
    const bool ring = rotors == 6;
    if ((!ring && rotors != 1) || view->instanceCount() != 7 * rotors ||
        model.circuitProps.size() != ((ring && options.matched.empty()) || options.tooth() ? 4u : 3u) ||
        (ring && !view->periodicConstraints().empty()))
        throw std::runtime_error("reuse sweep requires the radial machine sector or ring");
    std::vector<std::size_t> owners;
    for (std::size_t i = 0; i < view->instanceCount(); ++i)
        owners.push_back(i < rotors || options.reusePartition.find("triples") == std::string::npos ? i : rotors + (i - rotors) / 3);
    return std::make_shared<Partition>(Partition::byInstance(*view, owners));
}

struct Step { double angle, a, b, c, slot; };

std::vector<Step> machineSteps(const Options &options, bool ring)
{
    std::vector<Step> steps;
    if (options.reuseSweep == "positions") {
        for (double angle : sweepAngles)
            steps.push_back({angle, 1.25, -.625, -.625, 1.25});
    } else {
        steps = {{5.25, 0., 0., 0., 0.}, {5.25, .125, -.0625, -.0625, .125},
                 {5.25, 1.25, -.625, -.625, 1.25}};
        if (ring)
            steps.push_back({5.25, 1.25, -.625, -.625, -1.25});
        steps.push_back({5.25, -1.25, .5, .25, -1.25});
        steps.push_back({5.25, 5., -2.5, -2.5, 5.});
        steps.push_back({5.25, 0., 0., 0., 0.});
    }
    return steps;
}

void driveMachine(AnalysisSession &path, const std::vector<Step> &steps,
                  std::size_t i, bool ring, const std::string &gap)
{
    const auto &step = steps[i];
    if (!i || steps[i - 1].angle != step.angle)
        path.setAirGapAngle(path.model().airGap(gap), step.angle, 0.);
    if (!i || steps[i - 1].angle == step.angle) {
        path.setCircuitCurrent(femm::CircuitId{0}, CComplex(step.a));
        path.setCircuitCurrent(femm::CircuitId{1}, CComplex(step.b));
        path.setCircuitCurrent(femm::CircuitId{2}, CComplex(step.c));
        if (ring)
            path.setCircuitCurrent(path.model().circuit("local_slot0"), CComplex(step.slot));
    }
}

// Test-only coverage map. Each nonlinear element must be seen exactly once
// per B-H assembly, even when H2 processes occurrences out of logical order.
struct ToothSurvey {
    const femm::mesh::LogicalMeshView &view;
    const femm::PreparedAnalysis &prepared;
    const std::vector<std::size_t> bases;
    std::vector<int> visits;
    int iteration = 0;
    bool seeded = false;
    std::size_t saturated = 0;
    double matrixError = 0., loadError = 0., muError = 0.;
    struct Tooth {
        std::size_t count = 0;
        double area = 0., flux = 0., incremental = 0.;
        double distance = 1., diagonal = 0.;
        std::size_t local = 0;
    };
    std::array<Tooth, 3> teeth{};

    explicit ToothSurvey(const AnalysisSession &session)
        : view(*session.logicalView()), prepared(session.prepared()), bases(session.instanceLabelBases()),
          visits(view.elementCount()) {}

    const femm::CMMaterialProp &material(std::size_t e) const
    {
        const auto label = bases.at(view.elementInstance(e)) + view.elementRegionAttribute(e) - 1;
        return prepared.materials.at(prepared.labels.at(label).BlockType);
    }

    void reset()
    {
        std::fill(visits.begin(), visits.end(), 0);
        iteration = 0;
        seeded = false;
        matrixError = loadError = muError = 0.;
        teeth = {};
    }

    void observe(const femm::NativeTangentSample &s)
    {
        // Warm iteration zero evaluates the B-H curve. A cold retry
        // begins a separate survey after the rejected warm trajectory.
        if (seeded && !s.seeded)
            reset();
        seeded = s.seeded;
        const int evaluation = s.iteration + (seeded ? 1 : 0);
        if (++visits.at(s.element) != evaluation || evaluation < iteration)
            throw std::runtime_error("missing or repeated tooth tangent");
        if (iteration != evaluation) {
            iteration = evaluation;
            saturated = 0;
            teeth = {};
        }
        const auto check = xfemm_test::checkTangent(view, s, material(s.element));
        saturated += check.fluxDensity > 1.9 && check.incrementalMu < 10.;
        matrixError = std::max(matrixError, check.matrixError);
        loadError = std::max(loadError, check.loadError);
        muError = std::max(muError, check.muError);

        // The teeth straddle tile seams. Combine both halves of the
        // shank, excluding shoe and back iron, at 10, 20 and 30 degrees.
        double x[3], y[3];
        view.elementCoordinates(s.element, x, y);
        const double cx = (x[0]+x[1]+x[2])/3., cy = (y[0]+y[1]+y[2])/3.;
        const double r = std::hypot(cx, cy);
        const int tooth = static_cast<int>(std::round(std::atan2(cy, cx)*18./PI));
        if (r < .063 || r > .075 || tooth < 1 || tooth > 3)
            return;
        const double area = .5*((x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]));
        auto &t = teeth[tooth-1];
        ++t.count;
        t.area += area;
        t.flux += area*check.fluxDensity;
        t.incremental += area*check.incrementalMu;
        // Match one template triangle per tooth near r = 69 mm, one
        // degree past each seam. Keep just its diagonal as a witness.
        const double angle = (10.*tooth + 1.)*DEG;
        const double distance = std::hypot(cx - .069*std::cos(angle), cy - .069*std::sin(angle));
        if (distance < t.distance) {
            t.distance = distance;
            t.local = view.elementProvenance(s.element).localElement;
            t.diagonal = s.upper[0];
        }
    }

    std::size_t checkCoverage(std::size_t assemblies) const
    {
        std::size_t steel = 0;
        for (std::size_t e = 0; e < visits.size(); ++e) {
            const bool nonlinear = material(e).BHpoints > 0;
            if (visits[e] != (nonlinear ? iteration : 0))
                throw std::runtime_error("incomplete steel coverage");
            steel += nonlinear;
        }
        if (!steel || iteration + (seeded ? 0 : 1) != static_cast<int>(assemblies))
            throw std::runtime_error("missing final tangent assembly");
        if (std::max({matrixError, loadError, muError}) > 1.e-8)
            throw std::runtime_error("independent tangent comparison failed");
        return steel;
    }

    std::size_t finish(std::size_t assemblies, const std::string &plan, double current) const
    {
        const auto steel = checkCoverage(assemblies);
        std::cout << std::setprecision(17) << "tooth_check plan=" << plan << " current=" << current
                  << " steel=" << steel << " evaluations=" << steel*iteration
                  << " matrix_error=" << matrixError << " load_error=" << loadError << " mu_error=" << muError;
        for (std::size_t k = 0; k < teeth.size(); ++k) {
            const auto &t = teeth[k];
            if (!t.count || t.count != teeth[1].count || !(t.area > 0.) || t.local != teeth[1].local)
                throw std::runtime_error("unequal tooth samples");
            std::cout << " count" << k << "=" << t.count << " B" << k << "=" << t.flux/t.area
                      << " mu_inc" << k << "=" << t.incremental/t.area
                      << " K00_" << k << "=" << t.diagonal;
        }
        std::cout << " local=" << teeth[1].local << std::endl;
        // Fixture-specific contrast gates. A strong drive that saturates
        // all three teeth would not exercise occurrence isolation.
        const auto &target = teeth[1];
        if (current < 0.) {
            if (!(target.flux/target.area > 1.9 && target.incremental/target.area < 10.))
                throw std::runtime_error("driven tooth did not saturate");
            for (const auto &t : {teeth[0], teeth[2]})
                if (!(t.flux/t.area < 1. && t.incremental/t.area > 500. &&
                      target.diagonal > 10.*t.diagonal))
                    throw std::runtime_error("insufficient tangent contrast to neighbouring tooth");
        } else if (!(target.flux/target.area < 1. && target.incremental/target.area > 1000.)) {
            throw std::runtime_error("missing unsaturated tooth control");
        }
        return steel;
    }
};

// One domain per winding side or magnet. Retain changing air and steel.
// Group by resolved occurrence label, never by shared material or phase.
std::shared_ptr<femm::mesh::ElementPartition> linearRegions(const AnalysisSession &session)
{
    using Plan = femm::mesh::ElementPartition;
    const auto view = session.logicalView();
    const auto &prepared = session.prepared();
    const auto bases = session.instanceLabelBases();
    std::vector<Plan::Range> ranges;
    for (std::size_t e = 0; e < view->elementCount(); ++e) {
        const auto label = bases.at(view->elementInstance(e)) + view->elementRegionAttribute(e) - 1;
        const auto &region = prepared.labels.at(label);
        const auto &material = prepared.materials.at(region.BlockType);
        const auto owner = region.InCircuit >= 0 || material.H_c != 0. ? label : Plan::Global;
        if (ranges.empty() || ranges.back().owner != owner)
            ranges.push_back({e, e + 1, owner});
        else
            ++ranges.back().end;
    }
    return std::make_shared<Plan>(*view, std::move(ranges));
}

// M7 uses the M5 operating points with a normal return to light load.
// Only the qualification process that owns this path holds a solver.
std::vector<Step> newtonSeries(const Options &options)
{
    if (options.tooth())
        return {{5.25, 0., 0., 0., 5.}, {5.25, 0., 0., 0., -5.}};
    const auto loads = machineSteps(options, false);
    auto motion = loads.at(3);
    motion.angle = 5.5;
    return {loads.at(1), loads.at(1), loads.at(4), loads.at(3), motion, loads.at(1)};
}

// M1 compares at two levels. A full solve of each current tangent checks
// the raw equation and relaxation. A separate session takes its own Newton
// trajectory and supplies the converged field and physical control.
void verifyNewton(AnalysisSession &session, FSolverAnalysisBackend &backend,
                  const femm::tiled::TiledModel &model, const Options &options)
{
    const auto view = session.logicalView();
    const auto plan = machinePartition(session, model, options);
    const bool tooth = options.tooth();
    const bool lagged = options.newton == "lagged" || options.newton == "lagged-tooth";
    const bool warm = lagged || options.newton == "warm" || options.newton == "warm-tooth";
    const bool compareHybrid = (warm && !lagged) || options.newton == "hybrid" || options.newton == "hybrid-tooth";
    const bool symbolic = options.newton == "symbolic" || compareHybrid;
    std::shared_ptr<ToothSurvey> survey;
    femm::NativeTangentObserver observer;
    if (tooth) {
        survey = std::make_shared<ToothSurvey>(session);
        observer = [survey](const femm::NativeTangentSample &s) { survey->observe(s); };
    }
    if (lagged) {
        backend.setNativeLaggedPartition(plan, true, observer);
        session.setNativeWarmStart(true);
    } else {
        backend.setNativeNewtonPartition(plan, true, observer, symbolic);
    }
    const auto gap = airGapBoundaryName(model);
    const auto loads = machineSteps(options, false);
    std::vector<Step> steps{loads.at(2)};
    const auto makeBackend = [&]() {
        auto solver = std::make_shared<FSolverAnalysisBackend>();
        solver->setTemplateOrdering(true);
        solver->setNativeMultigrid(options.multigrid);
        solver->setNativeStiffnessCache(options.stiffnessCache == "on");
        solver->setNativeVolumeBatching(options.batchVolume);
        return solver;
    };
    std::shared_ptr<FSolverAnalysisBackend> mixed;
    std::unique_ptr<AnalysisSession> hybrid;
    std::shared_ptr<ToothSurvey> mixedSurvey;
    if (compareHybrid) {
        steps = {loads.at(1), loads.at(4), loads.at(3)};
        mixed = makeBackend();
        hybrid = std::make_unique<AnalysisSession>(machineProblem(model), mixed);
        hybrid->setInstancedMesh(session.instancedMesh().value());
        hybrid->setNativeInstanced(true);
        if (warm) {
            session.setNativeWarmStart(true);
            hybrid->setNativeWarmStart(true);
        }
        hybrid->synchronize();
        mixedSurvey = std::make_shared<ToothSurvey>(*hybrid);
        mixed->setNativeHybridPartition(linearRegions(*hybrid), true,
            [mixedSurvey](const femm::NativeTangentSample &s) { mixedSurvey->observe(s); });
    }
    if (tooth || warm)
        steps = newtonSeries(options);
    else if (options.newton == "series")
        steps = {loads.at(0), loads.at(2), loads.at(4), loads.at(3), {8., 1.25, -.625, -.625, 1.25}};
    for (std::size_t i = 0; i < steps.size(); ++i) {
        auto direct = makeBackend();
        AnalysisSession control(machineProblem(model), direct);
        control.setInstancedMesh(session.instancedMesh().value());
        control.setNativeInstanced(true);
        control.setNativeWarmStart(true); // cold first solve with nonlinear residual checks
        const auto drive = [&](AnalysisSession *path) {
            path->setAirGapAngle(path->model().airGap(gap), steps[i].angle, 0.);
            path->setCircuitCurrent(femm::CircuitId{0}, CComplex(steps[i].a));
            path->setCircuitCurrent(femm::CircuitId{1}, CComplex(steps[i].b));
            path->setCircuitCurrent(femm::CircuitId{2}, CComplex(steps[i].c));
            if (tooth)
                path->setCircuitCurrent(femm::CircuitId{3}, CComplex(steps[i].slot));
        };
        drive(&control);
        drive(&session);
        if (hybrid)
            drive(hybrid.get());
        const bool repeat = warm && !tooth && i == 1;
        const bool forceRetry = warm && !tooth && i + 1 == steps.size();
        if (forceRetry) {
            backend.setNativeNewtonWarmAssemblyLimit(1);
            if (mixed)
                mixed->setNativeNewtonWarmAssemblyLimit(1);
        }
        const auto reference = control.solve();
        if (survey)
            survey->reset();
        const auto candidate = session.solve();
        const auto field = xfemm_test::compareNodalSolutions(reference, candidate);
        if (!field.passed)
            throw std::runtime_error(field.message);
        MachineLoads a, b;
        const auto ordinaryCircuits = nativeCircuits(control, *direct, &a, gap);
        const auto fullCircuits = nativeCircuits(session, backend, &b, gap);
        const auto circuits = compareCircuits(ordinaryCircuits, fullCircuits);
        const double torqueError = std::abs(a.torque - b.torque);
        const auto &ordinary = direct->nativeSolveReport().first;
        // Check the seed decision and compare each changed warm point
        // directly with a new cold session using the identical partition.
        const auto checkedAttempt = [&](const FSolverAnalysisBackend &solver, bool isHybrid,
                                        const TrialSolution &trial, const std::vector<CircuitOutput> &outputs,
                                        double torque) -> const femm::NativeStaticSolveReport & {
            using Status = femm::NativeStaticSolveReport::Status;
            const auto &attempts = solver.nativeSolveReport();
            const auto &first = attempts.first;
            const auto &retry = attempts.coldRetry;
            const auto &result = forceRetry ? retry : first;
            const bool used = !first.newtonSteps.empty() &&
                (lagged ? first.newtonSteps.front().fieldSeedUsed : first.newtonSteps.front().traceSeedUsed);
            if (first.seedUsed != (warm && i != 0) || retry.seedUsed ||
                (forceRetry ? first.status != Status::IterationLimit || first.assemblies != 1 ||
                              first.newtonSteps.size() != 1 || !used ||
                              (lagged && first.newtonSteps.front().laggedBuilds != first.domains + 1)
                            : retry.status != Status::NotRun) ||
                result.status != Status::Converged || result.newtonSteps.empty() != repeat ||
                result.assemblies != result.newtonSteps.size() + 1 ||
                (repeat && (result.linearIterations || !(result.initialNonlinearResidual <= model.precision))) ||
                (!repeat && (result.newtonSteps.front().correction || !result.newtonSteps.back().correction)))
                throw std::runtime_error("unexpected Newton seed, retry or correction sequence");
            for (std::size_t j = 0; j < result.newtonSteps.size(); ++j)
                if (result.newtonSteps[j].traceSeedUsed != (!lagged && result.seedUsed && j == 0) ||
                    result.newtonSteps[j].fieldSeedUsed != (lagged && result.seedUsed && j == 0))
                    throw std::runtime_error("unexpected Newton initial guess");
            if (!warm)
                return result;
            const std::string name = isHybrid ? "hybrid" : options.reusePartition;
            std::cout << std::setprecision(17) << "warm_attempt plan=" << name << " point=" << i
                      << " seed=" << first.seedUsed << " retry=" << forceRetry
                      << " initial=" << first.initialNonlinearResidual
                      << " rejected_steps=" << (forceRetry ? first.newtonSteps.size() : 0)
                      << " rejected_iterations=" << (forceRetry ? first.linearIterations : 0)
                      << (lagged ? " field_seed=" : " trace_seed=") << used
                      << " iterations=" << result.linearIterations << std::endl;
            if (!i || repeat)
                return result;
            auto cold = makeBackend();
            AnalysisSession baseline(machineProblem(model), cold);
            baseline.setInstancedMesh(session.instancedMesh().value());
            baseline.setNativeInstanced(true);
            drive(&baseline);
            baseline.synchronize();
            if (isHybrid)
                cold->setNativeHybridPartition(linearRegions(baseline), true);
            else
                cold->setNativeNewtonPartition(plan, true, {}, true);
            const auto coldTrial = baseline.solve();
            const auto error = xfemm_test::compareNodalSolutions(coldTrial, trial);
            MachineLoads loads;
            const auto physical = compareCircuits(nativeCircuits(baseline, *cold, &loads, gap), outputs);
            const auto &r = cold->nativeSolveReport().first;
            if (!error.passed || r.seedUsed || !(r.finalNonlinearResidual >= 0. &&
                r.finalNonlinearResidual <= model.precision) || r.retainedDofs != result.retainedDofs ||
                !(std::abs(torque - loads.torque) <= 1.e-7 + 1.e-3 * std::abs(loads.torque)) ||
                (forceRetry && !lagged && (r.linearIterations != result.linearIterations ||
                                r.assemblies != result.assemblies || result.newtonSteps.front().factorHits)))
                throw std::runtime_error("warm path differs from same-partition cold solve");
            std::cout << "cold_check plan=" << name << " point=" << i
                      << " assemblies=" << r.assemblies << " iterations=" << r.linearIterations
                      << " residual=" << r.finalNonlinearResidual << " max_A=" << error.maxAbsoluteError
                      << " max_flux_Wb=" << physical.first << " max_voltage_V=" << physical.second
                      << " torque_error_Nm=" << std::abs(torque - loads.torque) << std::endl;
            return result;
        };
        const auto &report = checkedAttempt(backend, false, candidate, fullCircuits, b.torque);
        if (!(torqueError <= 1.e-7 + 1.e-3 * std::abs(a.torque)) ||
            ordinary.seedUsed || session.logicalView() != view ||
            control.materializationCount() || session.materializationCount() ||
            backend.nativeOrderingBuildCount() != 1 || session.solveParameters().initialState)
            throw std::runtime_error("invalid Newton sector result");
        for (const auto *r : {&ordinary, &report})
            if (r->status != femm::NativeStaticSolveReport::Status::Converged ||
                !(r->finalNonlinearResidual >= 0. && r->finalNonlinearResidual <= model.precision))
                throw std::runtime_error("Newton full residual check failed");
        const std::size_t domains = options.reusePartition == "tiles" ? 7 : 3;
        const auto printStep = [&](const std::string &name, std::size_t iteration,
                                   const femm::NativeNewtonStep &s) {
            std::cout << std::setprecision(17) << "newton_step plan=" << name
                      << " point=" << i << " iteration=" << iteration << " correction=" << s.correction
                      << " builds=" << s.factorBuilds << " iterations=" << s.iterations
                      << " relaxation=" << s.relaxation << " nonlinear=" << s.nonlinearResidual
                      << (lagged ? " pcg=" : " trace=") << (lagged ? s.pcgResidual : s.traceResidual) << " full=" << s.fullResidual
                      << " interior=" << s.interiorResidual << " equation_error=" << s.equationError
                      << " update_error=" << s.updateError;
            if (lagged)
                std::cout << " restarted_iterations=" << s.restartedIterations
                          << " lagged_builds=" << s.laggedBuilds << " factor_bytes=" << s.laggedBytes
                          << " applications=" << s.applications << " products=" << s.products;
            if (compareHybrid)
                std::cout << " hits=" << s.factorHits << " schur_builds=" << s.schurBuilds
                          << " schur_hits=" << s.schurHits << " loads=" << s.loadBuilds
                          << " trace_entries=" << s.traceEntries << " symbolic_hits=" << s.symbolicHits;
            std::cout << '\n';
        };
        std::size_t iteration = 0, hits = 0;
        for (const auto &s : report.newtonSteps) {
            if (lagged) {
                const bool restart = s.restartedIterations != 0;
                if ((restart && (!iteration || s.restartedIterations != femm::NativeLaggedNewton::TrialLimit ||
                                 s.iterations <= s.restartedIterations)) ||
                    report.domains != domains || s.laggedBuilds != (iteration && !restart ? 0 : domains + 1) ||
                    s.factorBuilds || s.factorHits || !s.laggedBytes || s.equationError < 0. || s.updateError < 0. ||
                    s.applications != std::size_t(s.iterations) || s.products != s.applications + 1 + s.fieldSeedUsed ||
                    !(s.pcgResidual >= 0. && s.pcgResidual <= 1.e-5))
                    throw std::runtime_error("invalid lagged preconditioner or unchecked step");
                printStep(options.reusePartition, iteration++, s);
                continue;
            }
            if (s.symbolicBuilds + s.symbolicHits != domains ||
                ((!symbolic || (i == 0 && iteration == 0)) && s.symbolicHits) ||
                symbolic != (s.symbolicBytes != 0))
                throw std::runtime_error("incorrect symbolic reuse after plan installation");
            hits += s.symbolicHits;
            if (tooth)
                std::cout << std::setprecision(17) << "symbolic_step plan=" << options.reusePartition
                          << " point=" << i << " iteration=" << iteration
                          << " builds=" << s.symbolicBuilds << " hits=" << s.symbolicHits
                          << " numeric=" << s.factorBuilds << " bytes=" << s.symbolicBytes
                          << " factor_s=" << s.factorSeconds << '\n';
            if (s.factorBuilds != domains || s.equationError < 0. || s.updateError < 0.)
                throw std::runtime_error("Newton step was not independently checked");
            printStep(options.reusePartition, iteration++, s);
        }
        if (symbolic && !repeat && !hits)
            throw std::runtime_error("no symbolic hits on repeated steel tangents");
        if (tooth)
            survey->finish(report.assemblies, options.reusePartition, steps[i].slot);
        std::cout << "newton_check plan=" << options.reusePartition << " point=" << i
                  << " nodes=" << view->nodeCount() << " retained=" << report.retainedDofs
                  << " angle_deg=" << steps[i].angle << " A=" << steps[i].a
                  << " B=" << steps[i].b << " C=" << steps[i].c
                  << " ordinary_assemblies=" << ordinary.assemblies << " assemblies=" << report.assemblies
                  << " ordinary_residual=" << ordinary.finalNonlinearResidual
                  << " residual=" << report.finalNonlinearResidual
                  << " max_A=" << field.maxAbsoluteError << " max_flux_Wb=" << circuits.first
                  << " max_voltage_V=" << circuits.second << " torque_error_Nm=" << torqueError << std::endl;
        if (!hybrid)
            continue;
        mixedSurvey->reset();
        const auto solution = hybrid->solve();
        MachineLoads c;
        const auto outputs = nativeCircuits(*hybrid, *mixed, &c, gap);
        const auto &r = checkedAttempt(*mixed, true, solution, outputs, c.torque);
        if (hybrid->solveParameters().initialState ||
            !(r.finalNonlinearResidual >= 0. && r.finalNonlinearResidual <= model.precision) ||
            (!repeat && !r.domains) || !r.localElements ||
            r.localElements + r.globalElements != view->elementCount() ||
            r.retainedDofs <= report.retainedDofs || r.retainedDofs >= view->nodeCount() ||
            hybrid->materializationCount() || mixed->nativeOrderingBuildCount() != 1)
            throw std::runtime_error("invalid hybrid sector result");
        iteration = 0;
        for (const auto &s : r.newtonSteps) {
            if (s.factorBuilds + s.factorHits != r.domains || s.loadBuilds != r.domains ||
                s.schurBuilds + s.schurHits != r.domains || s.equationError < 0. || s.updateError < 0. ||
                (iteration && (s.factorBuilds || s.schurBuilds)))
                throw std::runtime_error("incorrect hybrid linear operator reuse");
            printStep("hybrid", iteration++, s);
        }
        // Balanced excitation can leave the same deeply saturated magnet
        // corners at both loads. Use the M2 tooth contrast for saturation.
        const auto steel = tooth ? mixedSurvey->finish(r.assemblies, "hybrid", steps[i].slot)
                                 : mixedSurvey->checkCoverage(r.assemblies);
        const auto hybridField = xfemm_test::compareNodalSolutions(reference, solution);
        const auto pairedField = xfemm_test::compareNodalSolutions(candidate, solution);
        const auto physical = compareCircuits(ordinaryCircuits, outputs);
        const auto paired = compareCircuits(fullCircuits, outputs);
        if (!hybridField.passed || !pairedField.passed ||
            !(std::abs(a.torque - c.torque) <= 1.e-7 + 1.e-3 * std::abs(a.torque)) ||
            !(std::abs(b.torque - c.torque) <= 1.e-7 + 1.e-3 * std::abs(b.torque)))
            throw std::runtime_error("hybrid field or AGE torque differs");
        std::cout << "newton_check plan=hybrid point=" << i << " nodes=" << view->nodeCount()
                  << " retained=" << r.retainedDofs << " domains=" << r.domains
                  << " local=" << r.localElements << " global=" << r.globalElements
                  << " steel=" << steel << " saturated=" << mixedSurvey->saturated
                  << " matrix_error=" << mixedSurvey->matrixError << " load_error=" << mixedSurvey->loadError
                  << " mu_error=" << mixedSurvey->muError << " assemblies=" << r.assemblies
                  << " residual=" << r.finalNonlinearResidual << " max_A=" << hybridField.maxAbsoluteError
                  << " max_flux_Wb=" << physical.first << " max_voltage_V=" << physical.second
                  << " torque_error_Nm=" << std::abs(a.torque - c.torque)
                  << " paired_A=" << pairedField.maxAbsoluteError << " paired_flux_Wb=" << paired.first
                  << " paired_voltage_V=" << paired.second << " paired_torque_Nm=" << std::abs(b.torque - c.torque)
                  << std::endl;
    }
}

void printNewtonWork(const FSolverAnalysisBackend::NativeSolveReport &attempt, int limit)
{
    const bool retry = attempt.coldRetry.status != femm::NativeStaticSolveReport::Status::NotRun;
    const auto &result = retry ? attempt.coldRetry : attempt.first;
    std::size_t factors = 0, hits = 0, symbolic = 0, sets = 0, corrections = 0;
    std::size_t restarts = 0, discarded = 0, bytes = 0, peak = 0, applications = 0, products = 0;
    femm::NativeLocalTimings phases;
    double local = 0., factor = 0., assembly = 0., trace = 0., recovery = 0.;
    double setup = 0., snapshot = 0., wasted = 0., full = 0., interior = 0., reduced = 0.;
    for (const auto *a : {&attempt.first, &attempt.coldRetry}) {
        std::size_t previous = 0;
        for (const auto &s : a->newtonSteps) {
            if (s.equationError >= 0. || s.updateError >= 0.)
                throw std::runtime_error("unexpected reference solve during qualification");
            factors += s.factorBuilds + s.laggedBuilds;
            hits += s.factorHits;
            symbolic += s.symbolicHits;
            corrections += s.correction;
            sets += s.laggedBuilds != 0;
            restarts += s.restartedIterations != 0;
            discarded += s.restartedIterations;
            applications += s.applications;
            products += s.products;
            bytes = std::max(bytes, s.laggedBytes);
            peak = std::max(peak, s.laggedBytes + (s.restartedIterations ? previous : 0));
            previous = s.laggedBytes;
            phases += s.phases;
            local += s.localSeconds;
            factor += s.factorSeconds;
            assembly += s.traceAssemblySeconds;
            trace += s.traceSeconds;
            recovery += s.recoverySeconds;
            setup += s.preconditionerSetupSeconds;
            snapshot += s.snapshotSeconds;
            wasted += s.discardedSeconds;
            if (a == &result) {
                full = std::max(full, s.fullResidual);
                interior = std::max(interior, s.interiorResidual);
                reduced = std::max(reduced, std::max(s.traceResidual, s.pcgResidual));
            }
        }
    }
    xfemm_test::printLocalProfile(std::cout, phases);
    std::cout << " assemblies=" << result.assemblies << " corrections=" << corrections
              << " rejected_assemblies=" << (retry ? attempt.first.assemblies : 0)
              << " rejected_iterations=" << (retry ? attempt.first.linearIterations : 0)
              << " full_residual=" << full << " private_residual=" << interior << " inner_residual=" << reduced
              << " builds=" << factors << " hits=" << hits << " symbolic_hits=" << symbolic
              << " local_s=" << local << " factor_s=" << factor << " trace_assembly_s=" << assembly
              << " trace_s=" << trace << " recovery_s=" << recovery << " budget=" << limit
              << " sets=" << sets << " restarts=" << restarts << " discarded=" << discarded
              << " applications=" << applications << " products=" << products
              << " lagged_bytes=" << bytes << " overlap_bytes=" << peak
              << " pc_setup_s=" << setup << " snapshot_s=" << snapshot << " discarded_s=" << wasted;
}

// One process, one numerical path. Persist results for a separate comparison
// process so no second solver or reference field contributes to peak RSS.
void qualifySeries(AnalysisSession &session, FSolverAnalysisBackend &backend,
                   const femm::tiled::TiledModel &model, const Options &options,
                   const Report &report, Clock::time_point start)
{
    const bool ring = model.tiles.at(0).repeat.count == 6;
    const bool ordinary = options.reusePartition == "ordinary";
    const bool implicit = options.reusePartition == "implicit";
    const bool warm = options.qualification == "warm";
    const bool reuse = options.qualification != "fresh";
    const auto view = session.logicalView();
    const bool nonlinear = options.qualifyNewton;
    const auto &plan = options.reusePartition;
    int limit = 0;
    // Even cold ordinary solves need the native nonlinear residual check.
    session.setNativeWarmStart(nonlinear || warm);
    if (nonlinear) {
        if (plan == "hybrid")
            backend.setNativeHybridPartition(linearRegions(session));
        else if (plan == "tiles" || plan == "triples")
            backend.setNativeNewtonPartition(machinePartition(session, model, options), false, {}, true);
        else if (!ordinary) {
            backend.setNativeLaggedPartition(machinePartition(session, model, options));
            limit = plan.find("short-") == 0 ? 32 : femm::NativeLaggedNewton::TrialLimit;
            backend.setNativeLaggedTrialLimit(limit);
        }
    } else {
        backend.setNativeLinearQualification(true);
        session.setMaterialProperty(session.model().material("1117 Steel"),
                                    femm::MaterialProperty::BHCurve, femm::BHCurve{});
        if (!ordinary)
            backend.setNativeAssemblyPartition(machinePartition(session, model, options), {}, true,
                implicit ? femm::NativeRecovery::Implicit : femm::NativeRecovery::KeepFactors, reuse);
    }
    const auto steps = nonlinear ? newtonSeries(options) : machineSteps(options, ring);
    const auto gap = airGapBoundaryName(model);
    const double setup = elapsed(start);
    std::ofstream out(options.fieldFile, std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    const auto write = [&](const std::vector<double> &v) {
        if (v.size() != view->nodeCount())
            throw std::runtime_error("incomplete qualification field");
        if (nonlinear) {
            // Global and template orderings differ, including at coincident
            // nodes. Export in logical order outside the timed interval.
            std::vector<double> logical;
            logical.reserve(v.size());
            for (auto row : backend.nativeOrdering())
                logical.push_back(v.at(row));
            out.write(reinterpret_cast<const char *>(logical.data()), logical.size() * sizeof(double));
        } else {
            out.write(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(double));
        }
    };
    for (std::size_t i = 0; i < steps.size(); ++i) {
        const auto begin = Clock::now();
        if (nonlinear) {
            if (!warm && i) {
                session.setNativeWarmStart(false);
                session.setNativeWarmStart(true);
            }
            const auto &d = steps[i];
            session.setAirGapAngle(session.model().airGap(gap), d.angle, 0.);
            session.setCircuitCurrent(femm::CircuitId{0}, CComplex(d.a));
            session.setCircuitCurrent(femm::CircuitId{1}, CComplex(d.b));
            session.setCircuitCurrent(femm::CircuitId{2}, CComplex(d.c));
            if (options.tooth())
                session.setCircuitCurrent(femm::CircuitId{3}, CComplex(d.slot));
        } else {
            driveMachine(session, steps, i, ring, gap);
        }
        const auto solveStart = Clock::now();
        const auto trial = session.solve();
        const double solve = elapsed(solveStart);
        const auto postStart = Clock::now();
        MachineLoads loads;
        const auto circuits = nativeCircuits(session, backend, &loads, gap, ring, nonlinear);
        const double post = elapsed(postStart);
        const double point = elapsed(begin);
        const auto &field = trial.real.value().nodal;
        if (!i) {
            write(field.x);
            write(field.y);
        }
        write(field.magneticVectorPotential);
        const auto &attempt = backend.nativeSolveReport();
        const bool retry = attempt.coldRetry.status != femm::NativeStaticSolveReport::Status::NotRun;
        const auto &a = retry ? attempt.coldRetry : attempt.first;
        const auto &z = a.retained;
        const auto &r = z.reuse;
        const auto &stats = backend.solvedSolver().planarStatistics;
        if (session.logicalView() != view || session.materializationCount() || backend.topologyImportCount() ||
            backend.nativeOrderingBuildCount() != 1 || backend.nativeSolveCount() != i + 1 ||
            attempt.first.seedUsed != (warm && i > 0) ||
            a.status != femm::NativeStaticSolveReport::Status::Converged ||
            circuits.size() != (ring || options.tooth() ? 4u : 3u))
            throw std::runtime_error("unexpected qualification session state");
        if (nonlinear) {
            if (!(a.finalNonlinearResidual >= 0. && a.finalNonlinearResidual <= model.precision) ||
                (!ordinary && a.newtonSteps.size() + 1 != a.assemblies))
                throw std::runtime_error("unchecked nonlinear qualification result");
        } else if (a.linearResidual < 0. || (!ordinary &&
            (!z.recovered || !a.domains || r.loadBuilds != a.domains ||
             r.factorHits + r.factorBuilds != a.domains || (reuse && i && r.factorBuilds) ||
             (!reuse && r.factorHits) || (implicit && (r.schurBuilds || r.schurBytes)) ||
             (!implicit && r.schurBuilds + r.schurHits != a.domains))))
            throw std::runtime_error("unexpected linear qualification state");
        const auto &step = steps[i];
        std::cout << std::setprecision(17) << "qualification sweep=" << options.reuseSweep
                  << " plan=" << options.reusePartition << " mode=" << options.qualification
                  << " petsc=" << (femm::default_backend_kind() == femm::BackendKind::Petsc)
                  << " gamg=" << options.multigrid << " point=" << i << " nodes=" << view->nodeCount()
                  << " angle_deg=" << step.angle << " A=" << step.a << " B=" << step.b
                  << " C=" << step.c << " slot0=" << (nonlinear && !options.tooth() ? 0. : step.slot)
                  << " setup_s=" << setup << " mesh_s=" << report.meshSeconds
                  << " sync_s=" << report.setupSeconds << " order_s=" << backend.orderingSeconds()
                  << " point_s=" << point << " solve_s=" << solve << " post_s=" << post
                  << " assembly_s=" << stats.assemblySeconds << " linear_s=" << stats.linearSeconds
                  << " volume_s=" << a.volumeAssemblySeconds << " seed=" << attempt.first.seedUsed
                  << " retry=" << retry << " iterations=" << stats.iterations
                  << " orders=" << backend.nativeOrderingBuildCount() << " views=" << session.viewGenerationCount()
                  << " materializations=" << session.materializationCount()
                  << " h1_reuses=" << a.stiffnessReuses << " batches=" << a.volumeBatches
                  << " domains=" << a.domains << " retained=" << a.retainedDofs;
        if (nonlinear) {
            std::cout << " template=" << options.templateOrdering << " residual=" << a.finalNonlinearResidual;
            printNewtonWork(attempt, limit);
        } else {
            std::cout << " check_s=" << a.linearCheckSeconds << " residual=" << a.linearResidual
                  << " trace_residual=" << z.residual << " private_residual=" << z.interiorResidual
                  << " ii=" << a.iiEntries
                  << " factors=" << r.factorEntries << " builds=" << r.factorBuilds << " hits=" << r.factorHits
                  << " schur_builds=" << r.schurBuilds << " schur_hits=" << r.schurHits
                  << " factor_s=" << r.factorSeconds << " local_s=" << z.schurSeconds
                  << " trace_assembly_s=" << z.assemblySeconds << " trace_s=" << z.solveSeconds
                  << " recover_s=" << z.recoverySeconds << " apply_s=" << z.implicit.applySeconds
                  << " applications=" << z.implicit.applications << " action_solves=" << z.implicit.localSolves;
        }
        std::cout << " torque=" << loads.torque << " fx=" << loads.fx.re << " fy=" << loads.fy.re;
        for (std::size_t j = 0; j < circuits.size(); ++j) {
            const auto &c = circuits[j];
            if (c.current.im || c.flux.im || c.voltage.im)
                throw std::runtime_error("expected real DC circuit outputs");
            std::cout << " name" << j << "=" << c.name << " current" << j << "=" << c.current.re
                      << " flux" << j << "=" << c.flux.re << " voltage" << j << "=" << c.voltage.re;
        }
        std::cout << std::endl;
    }
    out.close();
}

void compareReuseSweep(AnalysisSession &session, FSolverAnalysisBackend &backend,
                       const femm::tiled::TiledModel &model, const Options &options)
{
    const auto view = session.logicalView();
    const bool ring = model.tiles.at(0).repeat.count == 6;
    const auto plan = machinePartition(session, model, options);

    // Independent explicit control (L6 for reuse, L7 for implicit). Never toggle the candidate's plan or use
    // a reference field as a seed. Alternate solve order at each point.
    auto fresh = std::make_shared<FSolverAnalysisBackend>();
    fresh->setNativeVolumeBatching(options.batchVolume);
    fresh->setNativeStiffnessCache(options.stiffnessCache == "on");
    fresh->setNativeMultigrid(options.multigrid || options.explicitMultigrid);
    fresh->setTemplateOrdering(true);
    AnalysisSession control(machineProblem(model), fresh);
    control.setInstancedMesh(session.instancedMesh().value());
    control.setNativeInstanced(true);
    control.synchronize();
    for (auto *path : {&control, &session})
        path->setMaterialProperty(path->model().material("1117 Steel"),
                                  femm::MaterialProperty::BHCurve, femm::BHCurve{});
    fresh->setNativeAssemblyPartition(plan, {}, true, femm::NativeRecovery::KeepFactors, options.implicitSweep);
    backend.setNativeAssemblyPartition(plan, {}, true, options.implicitSweep ?
        femm::NativeRecovery::Implicit : femm::NativeRecovery::KeepFactors, true);

    const auto steps = machineSteps(options, ring);
    const auto gap = airGapBoundaryName(model);
    std::vector<double> last;
    for (std::size_t i = 0; i < steps.size(); ++i) {
        const auto &step = steps[i];
        for (auto *path : {&control, &session})
            driveMachine(*path, steps, i, ring, gap);
        TrialSolution reference, candidate;
        double freshSeconds, cachedSeconds;
        const auto run = [&](bool cached) {
            auto &path = cached ? session : control;
            const auto start = Clock::now();
            (cached ? candidate : reference) = path.solve();
            (cached ? cachedSeconds : freshSeconds) = elapsed(start);
        };
        const bool cachedFirst = (i % 2 == 0) == options.cachedFirst;
        run(cachedFirst);
        run(!cachedFirst);
        const auto &report = backend.nativeSolveReport().first;
        const auto &z = report.retained;
        const auto &baseline = fresh->nativeSolveReport().first.retained;
        const auto &r = z.reuse;
        const auto domains = report.domains;
        if (!z.recovered || !baseline.recovered || z.fullRows != baseline.fullRows ||
            session.logicalView() != view || session.materializationCount() || control.materializationCount() ||
            backend.nativeOrderingBuildCount() != 1 || fresh->nativeOrderingBuildCount() != 1 ||
            !domains || r.loadBuilds != domains ||
            r.factorHits + r.factorBuilds != domains || (i && (r.schurBuilds || r.factorBuilds)) ||
            baseline.reuse.schurBuilds + baseline.reuse.schurHits != domains)
            throw std::runtime_error("unexpected ownership or rebuild count");
        if (options.implicitSweep) {
            if (r.schurBuilds || r.schurHits || r.schurBytes || !baseline.reuse.schurBytes ||
                baseline.reuse.factorBuilds != r.factorBuilds || baseline.reuse.factorBytes != r.factorBytes ||
                baseline.recoveryPayloadBytes != z.recoveryPayloadBytes ||
                (i && baseline.reuse.schurBuilds) ||
                z.implicit.applications != std::size_t(z.iterations) + 1 ||
                z.implicit.localSolves != domains * z.implicit.applications ||
                z.implicit.preconditionerSolves != std::size_t(z.iterations))
                throw std::runtime_error("unexpected implicit operation counts or storage");
        } else if (r.schurBuilds + r.schurHits != domains ||
                   baseline.reuse.schurBuilds != domains || baseline.reuse.factorBuilds != domains)
            throw std::runtime_error("unexpected reuse, ownership or rebuild count");
        const auto field = xfemm_test::compareNodalSolutions(reference, candidate);
        if (!field.passed)
            throw std::runtime_error(field.message);
        const auto circuits = compareCircuits(nativeCircuits(control, *fresh), nativeCircuits(session, backend));
        const auto &a = candidate.real.value().nodal.magneticVectorPotential;
        double delta = 0.;
        if (i) {
            for (std::size_t j = 0; j < a.size(); ++j)
                delta = std::max(delta, std::abs(a[j] - last.at(j)));
            if (delta < 1.e-7)
                throw std::runtime_error("reuse sweep has no measurable field change");
        }
        last = a;
        if (options.implicitSweep) {
            const auto &stats = z.implicit;
            std::cout << std::setprecision(17) << "implicit_check sweep=" << options.reuseSweep
                      << " partition=" << options.reusePartition << " point=" << i
                      << " implicit_first=" << cachedFirst
                      << " nodes=" << view->nodeCount() << " retained=" << z.fullRows.size()
                      << " angle_deg=" << step.angle << " A=" << step.a << " B=" << step.b
                      << " C=" << step.c << " slot0=" << (ring ? step.slot : step.a)
                      << " domains=" << domains << " factor_builds=" << r.factorBuilds
                      << " factor_hits=" << r.factorHits << " loads=" << r.loadBuilds
                      << " explicit_builds=" << baseline.reuse.schurBuilds
                      << " explicit_hits=" << baseline.reuse.schurHits
                      << " explicit_s=" << freshSeconds << " implicit_s=" << cachedSeconds
                      << " explicit_local_s=" << baseline.schurSeconds << " implicit_local_s=" << z.schurSeconds
                      << " explicit_assembly_s=" << baseline.assemblySeconds << " implicit_assembly_s=" << z.assemblySeconds
                      << " explicit_solve_s=" << baseline.solveSeconds << " implicit_solve_s=" << z.solveSeconds
                      << " explicit_recovery_s=" << baseline.recoverySeconds << " implicit_recovery_s=" << z.recoverySeconds
                      << " explicit_iterations=" << baseline.iterations << " iterations=" << z.iterations
                      << " applications=" << stats.applications << " apply_s=" << stats.applySeconds
                      << " local_solves=" << stats.localSolves << " pc_solves=" << stats.preconditionerSolves
                      << " pc_s=" << stats.preconditionerSeconds << " setup_s=" << stats.setupSeconds
                      << " explicit_keys_B=" << baseline.reuse.keyBytes << " implicit_keys_B=" << r.keyBytes
                      << " factors_B=" << r.factorBytes << " recovery_B=" << z.recoveryPayloadBytes
                      << " explicit_schur_B=" << baseline.reuse.schurBytes << " implicit_schur_B=" << r.schurBytes
                      << " explicit_upper_B=" << baseline.upperBytes << " implicit_upper_B=" << z.upperBytes
                      << " explicit_nnz=" << baseline.upperEntries << " implicit_nnz=" << z.upperEntries
                      << " pc_B=" << stats.preconditionerBytes << " vectors_B=" << stats.workspaceBytes
                      << " trace_residual=" << z.residual << " full_residual=" << z.fullResidual
                      << " interior_residual=" << z.interiorResidual << " delta_A=" << delta
                      << " max_A=" << field.maxAbsoluteError << " max_flux_Wb=" << circuits.first
                      << " max_voltage_V=" << circuits.second << std::endl;
            continue;
        }
        std::cout << std::setprecision(17) << "reuse_check sweep=" << options.reuseSweep
                  << " partition=" << options.reusePartition << " point=" << i
                  << " nodes=" << view->nodeCount() << " retained=" << z.fullRows.size()
                  << " angle_deg=" << step.angle << " A=" << step.a << " B=" << step.b
                  << " C=" << step.c << " slot0=" << (ring ? step.slot : step.a)
                  << " domains=" << domains << " factor_builds=" << r.factorBuilds
                  << " factor_hits=" << r.factorHits << " schur_builds=" << r.schurBuilds
                  << " schur_hits=" << r.schurHits << " within_hits=" << r.withinSolveHits
                  << " loads=" << r.loadBuilds << " keys_B=" << r.keyBytes
                  << " factors_B=" << r.factorBytes << " schur_B=" << r.schurBytes
                  << " fresh_s=" << freshSeconds << " cached_s=" << cachedSeconds
                  << " fresh_schur_s=" << baseline.schurSeconds << " cached_schur_s=" << z.schurSeconds
                  << " recovery_s=" << z.recoverySeconds << " iterations=" << z.iterations
                  << " trace_residual=" << z.residual << " full_residual=" << z.fullResidual
                  << " interior_residual=" << z.interiorResidual << " delta_A=" << delta
                  << " max_A=" << field.maxAbsoluteError << " max_flux_Wb=" << circuits.first
                  << " max_voltage_V=" << circuits.second << std::endl;
    }
}

// Compare the independent drawing and both instanced paths on the same
// drives. Export in solver order outside the clock. The reader matches
// coordinates on identical meshes and compares physical outputs on redraws.
void matchedSeries(AnalysisSession &session, FSolverAnalysisBackend &backend,
                   const Options &options, const Report &report, Clock::time_point start,
                   const femm::tiled::TiledModel *model)
{
    const bool native = options.method == "native";
    const bool linear = options.matched == "linear";
    const bool warm = options.qualification == "warm";
    const auto &plan = options.reusePartition;
    const int limit = plan == "short-tiles" ? 32 :
                      plan == "lagged-tiles" ? femm::NativeLaggedNewton::TrialLimit : 0;
    const auto &problem = session.model().problem();
    std::string gap;
    for (const auto &p : problem.lineproplist) {
        const auto &b = dynamic_cast<const femm::CMBoundaryProp &>(*p);
        if (b.BdryFormat == 6 || b.BdryFormat == 7)
            gap = b.BdryName;
    }
    if (gap.empty() || problem.circproplist.size() != 3 || problem.Precision != 1.e-12)
        throw std::runtime_error("unexpected matched machine");
    bool curve = false;
    for (const auto &m : problem.blockproplist)
        curve |= dynamic_cast<const femm::CMMaterialProp &>(*m).BHpoints != 0;
    if (curve == linear)
        throw std::runtime_error("wrong steel for matched machine");

    if (native) {
        session.setNativeWarmStart(warm || !linear);
        if (linear)
            backend.setNativeLinearQualification(true);
        if (plan == "hybrid")
            backend.setNativeHybridPartition(linearRegions(session));
        else if (plan != "ordinary") {
            const auto partition = machinePartition(session, *model, options);
            if (linear)
                backend.setNativeAssemblyPartition(partition, {}, true,
                    plan == "implicit" ? femm::NativeRecovery::Implicit : femm::NativeRecovery::KeepFactors,
                    options.qualification != "fresh");
            else if (plan == "tiles" || plan == "triples") {
                backend.setNativeNewtonPartition(partition, false, {}, true);
                if (options.newtonAMD)
                    backend.setNativeNewtonCholesky(true);
                if (options.localGram)
                    backend.setNativeNewtonLocalGram(true);
                if (!options.gramStudy.empty())
                    backend.setNativeGramStudy(xfemm_test::gramStudy(options.gramStudy));
            } else {
                backend.setNativeLaggedPartition(partition);
                backend.setNativeLaggedTrialLimit(limit);
            }
        }
    }
    xfemm_test::LocalArchive archiveLocal;
    if (options.captureLocal)
        archiveLocal.install(backend, options.fieldFile);
    const double setup = elapsed(start);
    const Step standard[] = {{5.,1.25,-.625,-.625,0.}, {5.25,1.25,-.625,-.625,0.},
                          {11.25,1.25,-.625,-.625,0.}, {11.25,5.,-2.5,-2.5,0.},
                          {11.25,-1.25,.5,.25,0.}, {11.25,0.,0.,0.,0.}};
    // Bracket the near-zero torque at 5 degrees on independently
    // triangulated sectors. Keep identical excitations at each position.
    const Step refinement[] = {{4.75,0.,0.,0.,0.}, {5.,0.,0.,0.,0.}, {5.25,0.,0.,0.,0.},
                               {4.75,1.25,-.625,-.625,0.}, {5.,1.25,-.625,-.625,0.},
                               {5.25,1.25,-.625,-.625,0.}};
    const auto &steps = options.torqueRefinement ? refinement : standard;
    std::ofstream out(options.fieldFile, std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    std::size_t air = 0, steel = 0, copper = 0, magnets = 0;
    std::size_t i = 0;
    for (const auto &step : steps) {
        archiveLocal.point = i;
        const auto begin = Clock::now();
        if (native && !linear && !warm && i) {
            session.setNativeWarmStart(false);
            session.setNativeWarmStart(true);
        }
        session.setAirGapAngle(session.model().airGap(gap), step.angle, 0.);
        const double currents[] = {step.a, step.b, step.c};
        for (std::size_t j = 0; j < 3; ++j)
            session.setCircuitCurrent(session.model().circuit(std::to_string(j+1)), currents[j]);
#ifdef XFEMM_GAMG_STUDY
        gamg::beginSeriesPoint(static_cast<int>(i), options.guard);
#endif
        const auto solveStart = Clock::now();
        const auto trial = session.solve();
        const auto solve = elapsed(solveStart);
        const auto postStart = Clock::now();
        FPProc post;
        const auto &a = trial.real.value().nodal.magneticVectorPotential;
        const auto &solver = backend.solvedSolver();
        MachineLoads load;
        double flux[3], voltage[3], measured[3];
        femm::NativeMachineOutputs scalar;
        double windingFx = 0., windingFy = 0., peak = 0.;
        if (options.nativeOutputs) {
            scalar = femm::NativeMachineOutputs::evaluate(backend, gap, options.sectorReference,
                                                          options.sectorReference);
            windingFx = scalar.windingFx;
            windingFy = scalar.windingFy;
            peak = scalar.peakSteel;
            if (scalar.circuits.size() != 3 || backend.nativeOutputExpansions() ||
                scalar.gapCopies != options.instanceDivisor)
                throw std::runtime_error("unexpected native output state");
            load = {scalar.torque, scalar.fx, scalar.fy};
            for (std::size_t j = 0; j < 3; ++j) {
                const auto &c = scalar.circuits[j];
                if (c.name != std::to_string(j+1) || std::abs(c.current-currents[j]) >= 1.e-12)
                    throw std::runtime_error("unexpected native output circuit");
                measured[j] = c.current;
                flux[j] = c.linkage;
                voltage[j] = c.voltage;
            }
        } else {
            const bool opened = native ? post.OpenNativeDocument(problem, backend)
                                       : post.OpenDocument(problem, solver, a);
            if (!opened || post.circproplist.size() != 3 || a.size() != post.meshnode.size() ||
                post.gapDCTorqueIntegral(gap, load.torque) != FPProcError::NoError ||
                post.gapDCForceIntegral(gap, load.fx, load.fy) != FPProcError::NoError)
                throw std::runtime_error("cannot postprocess matched field");
            if (options.sectorReference) {
                for (auto &label : post.blocklist)
                    label.IsSelected = label.InCircuit >= 0;
                windingFx = post.BlockIntegral(11).re;
                windingFy = post.BlockIntegral(12).re;
                for (const auto &e : post.meshelem)
                    if (post.blockproplist.at(e.blk).BHpoints)
                        peak = std::max(peak, std::hypot(e.B1.re, e.B2.re));
            }
            for (std::size_t j = 0; j < 3; ++j) {
                const auto &c = post.circproplist[j];
                if (c.CircName != std::to_string(j+1) || abs(c.Amps-CComplex(currents[j])) >= 1.e-12)
                    throw std::runtime_error("unexpected matched circuit");
                measured[j] = c.Amps.re;
                flux[j] = post.GetFluxLinkage(j).re;
                voltage[j] = post.GetVoltageDrop(j).re;
            }
        }
        const auto postTime = elapsed(postStart);
        const auto pointTime = elapsed(begin);
        const auto &stats = solver.planarStatistics;
        const auto &attempt = backend.nativeSolveReport();
        const auto &r = attempt.first;
        if (options.newtonAMD) {
            if (r.newtonSteps.empty() || r.linearIterations)
                throw std::runtime_error("expected direct Newton");
            for (const auto &step : r.newtonSteps)
                if (step.direct.factors != 1)
                    throw std::runtime_error("missing direct factor");
        }
        if (native && (r.status != femm::NativeStaticSolveReport::Status::Converged ||
            attempt.coldRetry.status != femm::NativeStaticSolveReport::Status::NotRun ||
            r.seedUsed != (warm && i > 0) || session.materializationCount() ||
            backend.nativeOrderingBuildCount() != 1 ||
            (!linear && !(r.finalNonlinearResidual >= 0. && r.finalNonlinearResidual <= problem.Precision))))
            throw std::runtime_error("unexpected matched session or convergence state");
        const auto d = session.diagnostics(true);
        if (!i) {
            const auto count = [&](const std::string &name, std::size_t n) {
                if (name == "Air") air += n;
                else if (name == "1117 Steel") steel += n;
                else if (name == "36 AWG") copper += n;
                else if (name == "NdFeB 40 MGOe") magnets += n;
                else if (n) throw std::runtime_error("unknown material on matched mesh");
            };
            if (options.nativeOutputs) {
                for (std::size_t k = 0; k < scalar.materialElements.size(); ++k)
                    count(solver.blockproplist.at(k).BlockName, scalar.materialElements[k]);
            } else {
                for (const auto &e : post.meshelem)
                    count(post.blockproplist.at(e.blk).BlockName, 1);
            }
            for (const auto *axis : {&trial.real->nodal.x, &trial.real->nodal.y}) {
                if (axis->size() != a.size())
                    throw std::runtime_error("missing matched coordinates");
                out.write(reinterpret_cast<const char *>(axis->data()), axis->size()*sizeof(double));
            }
        }
        out.write(reinterpret_cast<const char *>(a.data()), a.size()*sizeof(double));
        std::cout << std::setprecision(17) << "qualification point=" << i
                  << " method=" << options.method << " plan=" << plan << " mode=" << options.qualification
                  << " gram_patterns=" << backend.nativeGramPatterns()
                  << " steel=" << options.matched
                  << " petsc=" << (femm::default_backend_kind() == femm::BackendKind::Petsc)
                  << " template=" << options.templateOrdering << " gamg_reuse=" << options.multigrid
                  << " nodes=" << a.size() << " triangles=" << air+steel+copper+magnets
                  << " gap_copies=" << scalar.gapCopies << " gap_anti=" << scalar.antiperiodic
                  << " native_outputs=" << options.nativeOutputs << " expansions=" << backend.nativeOutputExpansions()
                  << " air=" << air << " steel_elements=" << steel << " coils=" << copper << " magnets=" << magnets
                  << " angle_deg=" << step.angle << " rows=" << (r.retainedDofs ? r.retainedDofs : a.size())
                  << " mesh_s=" << (i ? 0. : report.meshSeconds) << " setup_s=" << (i ? 0. : setup)
                  << " order_s=" << (i ? 0. : backend.orderingSeconds())
                  << " solve_s=" << solve << " assembly_s=" << stats.assemblySeconds
                  << " linear_s=" << stats.linearSeconds << " post_s=" << postTime << " point_s=" << pointTime
                  << " iterations=" << stats.iterations << " domains=" << r.domains
                  << " seed=" << r.seedUsed << " residual=" << (linear ? r.linearResidual : r.finalNonlinearResidual)
                  << " volume_s=" << r.volumeAssemblySeconds << " h1=" << r.stiffnessReuses << " batches=" << r.volumeBatches
                  << " stored_bytes=" << d.storedBytes
                  << " expanded_bytes=" << d.expandedBytes << " torque=" << load.torque
                  << " fx=" << load.fx.re << " fy=" << load.fy.re;
        if (options.torqueRefinement)
            std::cout << " age_intervals=" << post.agelist.at(0).totalArcElements;
        if (options.sectorReference)
            std::cout << " winding_fx=" << windingFx << " winding_fy=" << windingFy << " peak_T=" << peak;
        if (native && !linear) {
            printNewtonWork(attempt, limit);
        } else {
            const auto &z = r.retained;
            const auto &reuse = z.reuse;
            std::cout << " assemblies=" << stats.assemblies
                      << " builds=" << reuse.factorBuilds << " hits=" << reuse.factorHits
                      << " schur_builds=" << reuse.schurBuilds << " schur_hits=" << reuse.schurHits
                      << " applications=" << z.implicit.applications << " factor_s=" << reuse.factorSeconds
                      << " local_s=" << z.schurSeconds << " trace_assembly_s=" << z.assemblySeconds
                      << " trace_s=" << z.solveSeconds << " recovery_s=" << z.recoverySeconds
                      << " inner_residual=" << z.residual << " private_residual=" << z.interiorResidual;
        }
        for (int j = 0; j < 3; ++j)
            std::cout << " name" << j << "=" << j+1 << " " << "ABC"[j] << "=" << currents[j]
                      << " current" << j << "=" << measured[j]
                      << " flux" << j << "=" << flux[j] << " voltage" << j << "=" << voltage[j];
        std::cout << std::endl;
        ++i;
    }
    out.close();
}

// Diagnostic control only. Rounded mesher coordinates on two cuts can
// differ within the weld tolerance. A closed ring chooses a single node
// at each join, whereas an open sector retains both end coordinates.
void alignSeams(const femm::tiled::TiledModel &model, femm::mesh::InstancedMesh &mesh)
{
    const auto geometry = femm::tiled::validateTiledModel(model);
    if (!geometry.succeeded())
        throw std::runtime_error("invalid tiled geometry");
    for (std::size_t i = 0; i < mesh.templates.size(); ++i) {
        const auto &repeat = model.tiles.at(i).repeat;
        const auto step = femm::mesh::RigidTransform2D::rotationAbout(
            repeat.centerXMetres, repeat.centerYMetres, geometry.tiles.at(i).pitchDegrees);
        auto &tile = mesh.templates[i];
        const auto &lead = tile.seams.at(0).orderedNodes;
        const auto &trail = tile.seams.at(1).orderedNodes;
        if (lead.empty() || lead.size() != trail.size())
            throw std::runtime_error("incompatible template seams");
        for (std::size_t j = 0; j < lead.size(); ++j) {
            const auto &a = tile.localMesh.nodes.at(lead[j]);
            auto &b = tile.localMesh.nodes.at(trail[j]);
            double x, y;
            step.applyPoint(a.x, a.y, x, y);
            if (!(std::hypot(x-b.x, y-b.y) <= femm::mesh::InstancedMeshWeldToleranceMetres))
                throw std::runtime_error("seam alignment exceeds weld tolerance");
            b.x = x;
            b.y = y;
        }
    }
}

Report runTiled(const Options &options, const std::string &method)
{
    const auto start = Clock::now();
    std::ifstream input(options.tiled);
    if (!input)
        throw std::runtime_error("could not open tiled model: " + options.tiled);
    std::ostringstream buffer;
    buffer << input.rdbuf();

    femm::tiled::TiledModel model;
    std::vector<femm::tiled::TiledDiagnostic> errors;
    if (!femm::tiled::loadTiledModelJson(buffer.str(), model, errors))
        throw std::runtime_error("could not parse tiled model: " + options.tiled);

    // Optionally shrink the machine to a sector by dividing every tile's repeat
    // count. Use the declared seam sign for the newly exposed cuts.
    if (options.instanceDivisor > 1) {
        for (auto &tile : model.tiles) {
            if (tile.repeat.count % options.instanceDivisor != 0)
                throw std::runtime_error("instance divisor does not divide tile count");
            tile.repeat.count /= options.instanceDivisor;
            tile.repeat.closure = femm::tiled::Closure::Periodic;
            for (const auto &b : model.boundaryProps)
                if (b->BdryName == tile.seamBoundary && b->BdryFormat == 5)
                    tile.repeat.closure = femm::tiled::Closure::Antiperiodic;
        }
        for (auto &override : model.overrides) {
            std::size_t count = 0;
            for (const auto &tile : model.tiles)
                if (tile.name == override.tile)
                    count = tile.repeat.count;
            if (count == 0)
                continue;
            if (override.circuit.size() > count)
                override.circuit.resize(count);
            if (override.turnScale.size() > count)
                override.turnScale.resize(count);
            if (override.magDir.size() > count)
                override.magDir.resize(count);
        }
    }

    // As in G5.7, tighten the opposing iterative solves when comparing
    // different orderings. Leave the acceptance tolerances unchanged.
    if (options.tightPrecision || !options.reuseSweep.empty() || !options.newton.empty())
        model.precision = std::min(model.precision, 1.e-12);

    // M2 test winding: the +200 turn side of slot 1 and the -200
    // turn side of slot 2 surround the tooth centred on the 20 degree
    // seam. The three original phases are unenergised.
    if (options.tooth()) {
        auto coil = std::make_unique<femm::CMCircuit>();
        coil->CircName = "test_tooth";
        coil->CircType = 1;
        coil->Amps = 0.;
        unsigned sides = 0;
        for (auto &entry : model.overrides) {
            if (entry.tile != "stator" || (entry.label != "coil1" && entry.label != "coil2"))
                continue;
            entry.circuit.at(entry.label == "coil1" ? 1 : 2) = static_cast<int>(model.circuitProps.size());
            ++sides;
        }
        if (sides != 2)
            throw std::runtime_error("missing test winding sides");
        model.circuitProps.push_back(std::move(coil));
    }

    // G5.7 independent winding. Keep both sides of slot 0 on their own
    // series circuit, leaving every other slot on its original phase.
    if ((retainedSolve(options.verify) || !options.reuseSweep.empty()) && model.tiles.at(0).repeat.count == 6) {
        auto local = std::make_unique<femm::CMCircuit>();
        local->CircName = "local_slot0";
        local->CircType = 1;
        local->Amps = 0.;
        unsigned sides = 0;
        for (auto &entry : model.overrides) {
            if (entry.tile != "stator" || (entry.label != "coil1" && entry.label != "coil2"))
                continue;
            if (entry.circuit.at(0) != 0 || entry.circuit.at(6) != 0)
                throw std::runtime_error("unexpected reference phase for slot 0");
            entry.circuit[0] = static_cast<int>(model.circuitProps.size());
            ++sides;
        }
        if (sides != 2)
            throw std::runtime_error("missing independent winding sides");
        model.circuitProps.push_back(std::move(local));
    }

    const femm::tiled::TiledValidationResult validation = femm::tiled::validateTiledModel(model);
    if (!validation.succeeded())
        throw std::runtime_error("invalid tiled model: " +
                                 validation.diagnostics.front().message);

    Report report;
    report.method = method;

    fmesher::TangleMesherBackend backend;
    const auto meshStart = Clock::now();
    femm::mesh::MeshingOptions sizing;
    if (options.tileSize > 0.) {
        sizing.defaultElementSize = options.tileSize;
        sizing.forceMaximumElementArea = true;
    }
    auto meshed = options.templateCache.empty()
        ? fmesher::meshTiledModel(model, backend, sizing)
        : fmesher::meshTiledModelCached(model, backend, options.templateCache, sizing);
    report.meshSeconds = elapsed(meshStart);
    if (meshed.ok && !options.templateCache.empty())
        std::cerr << "templates=" << (meshed.templatesLoaded ? "loaded" : "created")
                  << " mesh_s=" << report.meshSeconds << '\n';
    if (!meshed.ok)
        throw std::runtime_error("meshTiledModel failed: " +
                                 (meshed.diagnostics.empty()
                                      ? options.tiled
                                      : meshed.diagnostics.front().message));
    if (options.sectorReference)
        alignSeams(model, meshed.instanced);

    auto solver = std::make_shared<FSolverAnalysisBackend>();
    solver->setNativeVolumeBatching(options.batchVolume);
    solver->setNativeStiffnessCache(options.stiffnessCache == "on");
    AnalysisSession session(machineProblem(model), solver);
    solver->setNativeMultigrid(options.multigrid);
    solver->setTemplateOrdering(options.templateOrdering);
    session.setInstancedMesh(std::move(meshed.instanced));
    if (method == "native")
        session.setNativeInstanced(true);

    const std::string gapName = airGapBoundaryName(model);
    if (options.warmStep) {
        if (gapName.empty())
            throw std::runtime_error("warm step requires an AGE");
        session.setNativeWarmStart(true);
    }
    if (options.setAngle && !gapName.empty())
        session.setAirGapAngle(session.model().airGap(gapName), options.innerAngle,
                               options.outerAngle);

    // synchronize() selects the logical view or materialized mesh according
    // to the session mode, and includes the solver's topology/ordering setup.
    // ensureMesh() would explicitly materialize even a native session.
    const auto setupStart = Clock::now();
    session.synchronize();
    report.setupSeconds = elapsed(setupStart);

    if (!options.matched.empty()) {
        matchedSeries(session, *solver, options, report, start, &model);
        return report;
    }
    if (!options.newton.empty()) {
        verifyNewton(session, *solver, model, options);
        if (options.newton == "symbolic") {
            // Keep the backend, mesh and ordering. Even the unchanged
            // rotor domain must start afresh on the new partition.
            auto other = options;
            other.reusePartition = options.reusePartition == "tiles" ? "triples" : "tiles";
            verifyNewton(session, *solver, model, other);
        }
        return report;
    }
    if (!options.qualification.empty()) {
        qualifySeries(session, *solver, model, options, report, start);
        return report;
    }
    if (!options.reuseSweep.empty()) {
        compareReuseSweep(session, *solver, model, options);
        return report;
    }
    if (!options.linearExperiment.empty()) {
        exportLinearExperiment(options.linearExperiment, session, *solver, model, options.sweep,
                               options.verify);
        return report;
    }
    if (!options.partitionInput.empty()) {
        if (session.materializationCount() || solver->topologyImportCount() || solver->nativeSolveCount())
            throw std::runtime_error("partition export must use an unsolved logical view");
        writePartitionInput(options.partitionInput, session, model);
        return report;
    }
    runRepeats(session, options, report, *solver, gapName);

    if (method == "native") {
        const auto view = session.logicalView();
        if (!view || !view->valid() || session.materializationCount() != 0 ||
            solver->topologyImportCount() != 0 || solver->nativeOrderingBuildCount() != 1 ||
            solver->nativeSolveCount() != static_cast<std::size_t>(options.repeats))
            throw std::runtime_error("benchmark did not run exclusively on the compressed native path");
        report.nodes = view ? view->nodeCount() : 0;
        report.elements = view ? view->elementCount() : 0;
        report.bandwidth = static_cast<std::size_t>(solver->nativeBandwidth());
    } else {
        const auto mesh = session.mesh();
        report.nodes = mesh ? mesh->nodes.size() : 0;
        report.elements = mesh ? mesh->elements.size() : 0;
        report.bandwidth = static_cast<std::size_t>(solver->solvedSolver().BandWidth);
    }
    const auto diagnostics = session.diagnostics(true);
    report.storedBytes = diagnostics.storedBytes;
    report.expandedBytes = diagnostics.expandedBytes;
    if (options.details)
        std::cout << "mesh_s=" << report.meshSeconds << " setup_s=" << report.setupSeconds
                  << " stored_bytes=" << report.storedBytes << " expanded_bytes=" << report.expandedBytes
                  << '\n';
    report.rssKb = peakRssKb();
    return report;
}

Report runConventional(const Options &options)
{
    Report report;
    report.method = "conventional";
    const auto start = Clock::now();

    auto solver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(readProblem(options.redraw)),
                            std::make_shared<fmesher::TangleMesherBackend>(), solver);
    const auto meshStart = Clock::now();
    const auto mesh = session.ensureMesh();
    report.meshSeconds = elapsed(meshStart);
    report.nodes = mesh->nodes.size();
    report.elements = mesh->elements.size();
    report.storedBytes = session.diagnostics().storedBytes;
    report.expandedBytes = report.storedBytes;

    if (options.setAngle) {
        const auto &boundaries = session.model().problem().lineproplist;
        const auto age = std::find_if(boundaries.begin(), boundaries.end(), [](const auto &p) {
            const auto *magnetic = dynamic_cast<const femm::CMBoundaryProp *>(p.get());
            return magnetic && (magnetic->BdryFormat == 6 || magnetic->BdryFormat == 7);
        });
        if (age == boundaries.end())
            throw std::runtime_error("specified an AGE angle for a conventional model without an AGE");
        session.setAirGapAngle(session.model().airGap((*age)->BdryName),
                               options.innerAngle, options.outerAngle);
    }
    const auto setupStart = Clock::now();
    session.synchronize();
    report.setupSeconds = elapsed(setupStart);
    if (!options.matched.empty()) {
        matchedSeries(session, *solver, options, report, start, nullptr);
        return report;
    }
    runRepeats(session, options, report, *solver);
    report.bandwidth = static_cast<std::size_t>(solver->solvedSolver().BandWidth);
    if (options.details)
        std::cout << "mesh_s=" << report.meshSeconds << " setup_s=" << report.setupSeconds
                  << " stored_bytes=" << report.storedBytes << " expanded_bytes=" << report.expandedBytes
                  << '\n';
    report.rssKb = peakRssKb();
    return report;
}

void printHeader()
{
    std::printf("%-14s %9s %9s %9s %9s %8s %8s %8s %8s %8s %12s %8s\n", "method", "nodes",
                "elements", "store_MB", "expand_MB", "mesh_s", "setup_s", "first_s", "median_s", "band", "sumA2",
                "rss_MB");
}

void printReport(const Report &report)
{
    std::printf("%-14s %9zu %9zu %9.2f %9.2f %8.2f %8.2f %8.2f %8.2f %8zu %12.4g %8.1f\n",
                report.method.c_str(), report.nodes, report.elements,
                report.storedBytes / (1024.0 * 1024.0),
                report.expandedBytes / (1024.0 * 1024.0), report.meshSeconds,
                report.setupSeconds, report.firstSolveSeconds, report.solveSeconds, report.bandwidth, report.sumA2,
                report.rssKb / 1024.0);
}

void printUsage(const char *program)
{
    std::cout << "Native solver options [--template-ordering] [--multigrid]\n";
    std::cout << "usage: " << program
              << " [--tile-size LENGTH] [--matched linear|nonlinear PLAN cold|warm|fresh FIELD_FILE [--native-outputs] [--sector-reference] [--torque-refinement] [--newton-amd [--capture-local] [--local-gram [--gram-study split|reach|two-pass|fused-reach|runs|reserve|indexed|combined]]] | --verify-newton tiles|triples loaded|series|tooth|symbolic|hybrid|hybrid-tooth|warm|warm-tooth|lagged|lagged-tooth | --qualify-newton phase|tooth ordinary|tiles|triples|hybrid|lagged-tiles|lagged-triples|short-tiles|short-triples cold|warm FIELD_FILE | --qualify loads|positions ordinary|tiles|triples|implicit cold|warm|fresh FIELD_FILE | --partition-input FILE | --linear-experiment PREFIX [--verify-local | --verify-schur | --verify-retained | --verify-recovery keep|refactor [--tight-precision]] | --linear-sweep PREFIX | --reuse-sweep loads|positions tiles|triples [--cached-first] | --implicit-sweep loads|positions tiles|triples [--cached-first] [--explicit-multigrid]] [--details] [--warm-step INNER] [--template-cache FILE] [--method conventional|materialized|native|all]"
                 " [--tiled FILE] [--redraw FILE] [--repeats N]"
                 " [--instance-divisor N] [--position INNER OUTER] [--stiffness-cache on|off] [--batch-volume]\n";
}

} // namespace

int main(int argc, char **argv)
{
#ifdef XFEMM_GAMG_STUDY
    if (!gamg::isolate()) return 1;
#endif
    Options options;
    options.tiled = "mfemm/testing/radial_machine/data/radial_machine_tiled.json";
    options.redraw = "mfemm/testing/radial_machine/data/radial_machine_redraw_01.fem";

    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        auto next = [&](const char *name) {
            if (i + 1 >= argc)
                throw std::runtime_error(std::string("missing value for ") + name);
            return std::string(argv[++i]);
        };
        if (argument == "--method")
            options.method = next("--method");
        else if (argument == "--tile-size") {
            if (options.tileSize || i+1 >= argc)
                return 2;
            std::istringstream size(next("--tile-size"));
            if (!(size >> options.tileSize) || !size.eof() || !(options.tileSize > 0.))
                return 2;
        }
#ifdef XFEMM_GAMG_STUDY
        else if (argument == "--guard-gamg")
            options.guard = true;
#endif
        else if (argument == "--torque-refinement")
            options.torqueRefinement = true;
        else if (argument == "--sector-reference")
            options.sectorReference = true;
        else if (argument == "--native-outputs")
            options.nativeOutputs = true;
        else if (argument == "--gram-study") {
            options.gramStudy = next("--gram-study");
            xfemm_test::gramStudy(options.gramStudy);
        } else if (argument == "--local-gram")
            options.localGram = true;
        else if (argument == "--capture-local")
            options.captureLocal = true;
        else if (argument == "--newton-amd")
            options.newtonAMD = true;
        else if (argument == "--matched") {
            if (!options.matched.empty() || i+4 >= argc || !options.reuseSweep.empty())
                return 2;
            options.matched = next("--matched");
            options.reusePartition = next("--matched");
            options.qualification = next("--matched");
            options.fieldFile = next("--matched");
            if (options.matched != "linear" && options.matched != "nonlinear")
                return 2;
        }
        else if (argument == "--verify-newton") {
            if (!options.newton.empty() || i + 2 >= argc || !options.reuseSweep.empty())
                return 2;
            options.reusePartition = next("--verify-newton");
            options.newton = next("--verify-newton");
            if ((options.reusePartition != "tiles" && options.reusePartition != "triples") ||
                (options.newton != "loaded" && options.newton != "series" &&
                 options.newton != "hybrid" && options.newton != "warm" &&
                 options.newton != "lagged" && !options.tooth()))
                return 2;
        }
        else if (argument == "--qualify-newton") {
            if (!options.reuseSweep.empty() || i + 4 >= argc)
                return 2;
            options.qualifyNewton = true;
            options.reuseSweep = next("--qualify-newton");
            const auto &plan = options.reusePartition = next("--qualify-newton");
            options.qualification = next("--qualify-newton");
            options.fieldFile = next("--qualify-newton");
            if ((options.reuseSweep != "phase" && options.reuseSweep != "tooth") ||
                (plan != "ordinary" && plan != "tiles" && plan != "triples" && plan != "hybrid" &&
                 plan != "lagged-tiles" && plan != "lagged-triples" && plan != "short-tiles" &&
                 plan != "short-triples") ||
                (options.qualification != "cold" && options.qualification != "warm"))
                return 2;
        }
        else if (argument == "--qualify") {
            if (!options.reuseSweep.empty() || i + 4 >= argc)
                return 2;
            options.reuseSweep = next("--qualify");
            options.reusePartition = next("--qualify");
            options.qualification = next("--qualify");
            options.fieldFile = next("--qualify");
            if ((options.reuseSweep != "loads" && options.reuseSweep != "positions") ||
                (options.reusePartition != "ordinary" && options.reusePartition != "tiles" &&
                 options.reusePartition != "triples" && options.reusePartition != "implicit") ||
                (options.qualification != "cold" && options.qualification != "warm" &&
                 options.qualification != "fresh") ||
                (options.reusePartition == "ordinary" && options.qualification == "fresh"))
                return 2;
        }
        else if (argument == "--cached-first")
            options.cachedFirst = true;
        else if (argument == "--reuse-sweep" || argument == "--implicit-sweep") {
            options.implicitSweep = argument == "--implicit-sweep";
            if (!options.reuseSweep.empty() || i + 2 >= argc)
                return 2;
            options.reuseSweep = next(argument.c_str());
            options.reusePartition = next(argument.c_str());
            if ((options.reuseSweep != "loads" && options.reuseSweep != "positions") ||
                (options.reusePartition != "tiles" && options.reusePartition != "triples")) {
                std::cerr << "Expected " << argument << " loads|positions tiles|triples\n";
                return 2;
            }
        } else if (argument == "--tight-precision")
            options.tightPrecision = true;
        else if (argument == "--verify-schur" || argument == "--verify-local" ||
                 argument == "--verify-retained" || argument == "--verify-recovery") {
            if (options.verify != Verification::None) {
                std::cerr << "Select one linear verification mode\n";
                return 2;
            }
            if (argument == "--verify-recovery") {
                const auto mode = next("--verify-recovery");
                if (mode != "keep" && mode != "refactor")
                    throw std::runtime_error("expected --verify-recovery keep or refactor");
                options.verify = mode == "keep" ? Verification::Recover : Verification::Refactor;
            } else {
                options.verify = argument == "--verify-schur" ? Verification::Schur :
                                 argument == "--verify-local" ? Verification::Local : Verification::Retained;
            }
        } else if (argument == "--linear-experiment" || argument == "--linear-sweep") {
            if (!options.linearExperiment.empty() || i + 1 >= argc || !*argv[i + 1]) {
                std::cerr << "Specify one linear experiment with a file prefix\n";
                return 2;
            }
            options.linearExperiment = next(argument.c_str());
            options.sweep = argument == "--linear-sweep";
        } else if (argument == "--partition-input")
            options.partitionInput = next("--partition-input");
        else if (argument == "--details")
            options.details = true;
        else if (argument == "--warm-step") {
            options.warmStep = true;
            options.nextAngle = std::stod(next("--warm-step"));
        } else if (argument == "--batch-volume")
            options.batchVolume = true;
        else if (argument == "--stiffness-cache")
            options.stiffnessCache = next("--stiffness-cache");
        else if (argument == "--tiled")
            options.tiled = next("--tiled");
        else if (argument == "--redraw")
            options.redraw = next("--redraw");
        else if (argument == "--template-cache")
            options.templateCache = next("--template-cache");
        else if (argument == "--repeats")
            options.repeats = std::stoi(next("--repeats"));
        else if (argument == "--instance-divisor")
            options.instanceDivisor = std::stoi(next("--instance-divisor"));
        else if (argument == "--explicit-multigrid")
            options.explicitMultigrid = true;
        else if (argument == "--multigrid")
            options.multigrid = true;
        else if (argument == "--template-ordering")
            options.templateOrdering = true;
        else if (argument == "--position") {
            options.innerAngle = std::stod(next("--position"));
            options.outerAngle = std::stod(next("--position"));
            options.setAngle = true;
        } else if (argument == "--help" || argument == "-h") {
            printUsage(argv[0]);
            return 0;
        } else {
            std::cerr << "unknown argument: " << argument << '\n';
            printUsage(argv[0]);
            return 2;
        }
    }
    if (options.torqueRefinement && (options.matched != "nonlinear" ||
        options.instanceDivisor != 6 || options.qualification != "cold" ||
        options.reusePartition != "ordinary" || options.sectorReference || options.nativeOutputs))
        return 2;
    if ((options.nativeOutputs || options.sectorReference) && (options.matched.empty() || options.method != "native"))
        return 2;
    if (!options.gramStudy.empty() && !options.localGram)
        return 2;
    if ((options.captureLocal || options.localGram) &&
        (!options.newtonAMD || options.instanceDivisor != 1 || (options.captureLocal && !options.gramStudy.empty())))
        return 2;
    if (options.newtonAMD && (options.matched != "nonlinear" || options.method != "native" ||
                              options.reusePartition != "tiles" || options.multigrid))
        return 2;
    if (options.tileSize && options.method == "conventional")
        return 2;
    if (!options.matched.empty()) {
        const auto &plan = options.reusePartition;
        const bool native = options.method == "native";
        const bool linear = options.matched == "linear";
        if (!options.reuseSweep.empty() || !options.newton.empty() || options.repeats != 1 ||
            options.setAngle || !options.partitionInput.empty() || !options.linearExperiment.empty() ||
            options.fieldFile.empty() || options.warmStep || options.details ||
            (!native && options.method != "conventional" && options.method != "materialized") ||
            (!native && (options.qualification != "cold" || plan != "ordinary")) ||
            (options.qualification != "warm" && options.qualification != "cold" &&
             !(options.qualification == "fresh" && linear && plan != "ordinary")) ||
            (plan != "ordinary" && !options.templateOrdering) ||
            (plan != "ordinary" && plan != "tiles" && plan != "triples" &&
             !(linear && plan == "implicit" && options.instanceDivisor == 6) &&
             !(!linear && (plan == "hybrid" || plan == "lagged-tiles" || plan == "short-tiles"))))
            return 2;
    }
    if (!options.newton.empty() && (options.instanceDivisor != 6 || options.warmStep ||
        !options.reuseSweep.empty() || !options.linearExperiment.empty() || options.tightPrecision))
        return 2;
    if (options.qualifyNewton && (options.instanceDivisor != 6 || options.sweep ||
        !options.templateCache.empty() || (options.reusePartition != "ordinary" && !options.templateOrdering)))
        return 2;
#ifdef XFEMM_GAMG_STUDY
    if (options.matched.empty() || options.method != "native" || !options.multigrid ||
        options.reusePartition != "ordinary" || femm::default_backend_kind() != femm::BackendKind::Petsc)
        return 2;
#endif
    // Both diagnostic and production GAMG controls can run 120/180 degree
    // sectors, which contain complete pole pairs and phase periods.
    const bool intermediate = !options.matched.empty() && options.method == "native" &&
        options.multigrid && options.reusePartition == "ordinary" &&
        (options.instanceDivisor == 2 || options.instanceDivisor == 3);
    if (!options.qualification.empty() && (options.cachedFirst || options.warmStep ||
        (options.instanceDivisor != 1 && options.instanceDivisor != 6 && !intermediate)))
        return 2;
    if ((options.explicitMultigrid && !options.implicitSweep) ||
        (options.implicitSweep && options.multigrid)) {
        std::cerr << "Use --explicit-multigrid only for the explicit control of --implicit-sweep\n";
        return 2;
    }
    if (options.cachedFirst && options.reuseSweep.empty()) {
        std::cerr << "--cached-first requires --reuse-sweep or --implicit-sweep\n";
        return 2;
    }
    if (options.tightPrecision && !retainedSolve(options.verify)) {
        std::cerr << "--tight-precision requires --verify-retained or --verify-recovery\n";
        return 2;
    }
    if (options.verify != Verification::None && (options.sweep || options.linearExperiment.empty())) {
        std::cerr << "Linear verification requires --linear-experiment\n";
        return 2;
    }
    if (options.batchVolume && options.stiffnessCache.empty())
        options.stiffnessCache = "off";
    if (!options.stiffnessCache.empty() &&
        (options.method != "native" ||
         (options.stiffnessCache != "on" && options.stiffnessCache != "off"))) {
        std::cerr << "--stiffness-cache requires on or off and --method native\n";
        return 2;
    }
    if (options.warmStep) {
        if (options.method != "native" || options.repeats != 1 || !options.setAngle) {
            std::cerr << "--warm-step requires --method native, --position and one initial solve\n";
            return 2;
        }
        options.repeats = 2;
    }
    if (options.repeats < 1)
        options.repeats = 1;

    if ((options.templateOrdering || options.multigrid) && options.method != "native") {
        std::cerr << "--template-ordering and --multigrid require --method native\n";
        return 2;
    }

    try {
        if (!options.reuseSweep.empty() && !options.linearExperiment.empty())
            throw std::runtime_error("select one linear experiment");
        if (!options.linearExperiment.empty() || !options.reuseSweep.empty() || !options.newton.empty()) {
            if (options.method != "native" || (!options.templateOrdering && !options.qualifyNewton) || options.repeats != 1 ||
                !options.partitionInput.empty() || options.setAngle)
                throw std::runtime_error("Partition experiment requires native template ordering at base position");
            runTiled(options, options.method);
            return 0;
        }
        if (!options.partitionInput.empty()) {
            if (options.method != "native" || options.setAngle || options.repeats != 1)
                throw std::runtime_error("--partition-input requires --method native and base position");
            runTiled(options, options.method);
            return 0;
        }
        if (!options.matched.empty()) {
            if (options.method == "conventional")
                runConventional(options);
            else
                runTiled(options, options.method);
            return 0;
        }
        printHeader();
        if (options.method == "conventional") {
            printReport(runConventional(options));
        } else if (options.method == "materialized" || options.method == "native") {
            printReport(runTiled(options, options.method));
        } else if (options.method == "all") {
            printReport(runTiled(options, "materialized"));
            printReport(runTiled(options, "native"));
        } else {
            std::cerr << "unknown method: " << options.method << '\n';
            return 2;
        }
    } catch (const std::exception &error) {
        std::cerr << "benchmark failed: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
