#include "NativeCircuitEnergyEquivalence.h"

#include "AnalysisSession.h"
#include "MesherBackend.h"
#include "FSolverAnalysisBackend.h"
#include "fpproc.h"
#include "CBlockLabel.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "CPointProp.h"
#include "mesh/InstancedMesh.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace femm;
using namespace femm::mesh;

const double pi = std::acos(-1.0);

bool require(bool ok, const std::string &label, const std::string &detail = {})
{
    if (!ok)
        std::cerr << "FAIL G5.3 " << label << ": " << detail << '\n';
    return ok;
}

std::unique_ptr<FemmProblem> makeProblem(bool nonlinear, bool opposing)
{
    auto problem = std::make_unique<FemmProblem>(FileType::MagneticsFile);
    problem->Depth = 0.15;
    problem->Precision = 1e-9;

    auto fixed = std::make_unique<CMPointProp>();
    fixed->PointName = "fixed";
    fixed->A = 0;
    problem->nodeproplist.push_back(std::move(fixed));

    auto steel = std::make_unique<CMMaterialProp>();
    steel->BlockName = "steel";
    steel->mu_x = steel->mu_y = 1000;
    steel->LamType = 0;
    steel->LamFill = 1;
    if (nonlinear) {
        steel->Bdata = {0., 0.5, 1., 1.5, 2.};
        steel->Hdata = {0., 100., 500., 2000., 10000.};
        steel->BHpoints = 5;
    }
    problem->blockproplist.push_back(std::move(steel));

    auto phase = std::make_unique<CMCircuit>();
    phase->CircName = "phase";
    phase->CircType = 1; // Series; expanded internally to per-label subcircuits.
    phase->Amps = nonlinear ? 50. : 3.;
    problem->circproplist.push_back(std::move(phase));

    if (opposing) {
        auto sense = std::make_unique<CMCircuit>();
        sense->CircName = "sense";
        sense->CircType = 1;
        sense->Amps = 0.; // Passive coil: flux linkage must still be measured.
        problem->circproplist.push_back(std::move(sense));
    }

    auto label = std::make_unique<CMBlockLabel>();
    label->BlockType = 0;
    label->BlockTypeName = "steel";
    label->InCircuit = 0;
    label->Turns = 2;
    problem->labellist.push_back(std::move(label));
    return problem;
}

InstancedMesh makeRing(bool opposing)
{
    const std::size_t count = 6;
    const double step = 360. / static_cast<double>(count);
    const double angle = step * pi / 180.;
    SolverMesh mesh;
    mesh.nodes = {{1., 0., 2}, {2., 0., 0},
                  {std::cos(angle), std::sin(angle), 0},
                  {2.*std::cos(angle), 2.*std::sin(angle), 0}};
    mesh.elements = {{{{0, 1, 3}}, 1}, {{{0, 3, 2}}, 1}};
    mesh.edges = {{0, 1, 0}, {1, 3, 0}, {2, 3, 0}, {0, 2, 0}, {0, 3, 0}};

    MeshTemplate prototype;
    prototype.localMesh = std::move(mesh);
    prototype.seams = {{"left", {0, 1}}, {"right", {2, 3}}};
    InstancedMesh result;
    result.templates.push_back(std::move(prototype));
    for (std::size_t i = 0; i < count; ++i) {
        MeshInstance instance;
        instance.templateIndex = 0;
        instance.transform.rotationDegrees = i * step;
        SeamConnection connection;
        connection.seam = 1;
        connection.otherInstance = (i + 1) % count;
        connection.otherSeam = 0;
        instance.seamConnections.push_back(connection);
        if (opposing) {
            InstanceRegionOverride override;
            override.sourceBlockLabel = 0;
            if (i == 2 || i == 4) override.circuit = 1;
            if (i == 3 || i == 4) override.currentScale = -1.;
            if (i == 5) override.currentScale = 2.;
            instance.regionOverrides.push_back(override);
        }
        result.instances.push_back(std::move(instance));
    }
    return result;
}

bool verifyNativeResult(const FemmProblem &problem,
                        const FSolverAnalysisBackend &backend,
                        const xfemm_test::CircuitEnergyMeasurements &expected)
{
    FPProc post;
    if (!require(post.OpenNativeDocument(problem, backend), "open native postprocessor"))
        return false;
    if (!require(post.circproplist.size() == expected.circuits.size(), "native visible circuits"))
        return false;
    for (std::size_t i = 0; i < expected.circuits.size(); ++i) {
        if (!require(std::abs(post.GetFluxLinkage(static_cast<int>(i)).re -
                              expected.circuits[i].fluxLinkage) <= 1e-12,
                     "production native flux linkage")) return false;
        if (!require(post.circproplist[i].Amps.re == expected.circuits[i].current,
                     "production native circuit current")) return false;
    }
    for (auto &label : post.blocklist) label.IsSelected = true;
    return require(std::abs(post.BlockIntegral(2).re - expected.energy) <= 1e-12 &&
                   std::abs(post.BlockIntegral(17).re - expected.coenergy) <= 1e-12,
                   "production native energy and coenergy");
}

struct Fixture {
    std::shared_ptr<FSolverAnalysisBackend> referenceSolver =
        std::make_shared<FSolverAnalysisBackend>();
    std::shared_ptr<FSolverAnalysisBackend> nativeSolver =
        std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference;
    AnalysisSession native;

    Fixture(bool nonlinear, bool opposing)
        : reference(ModelDefinition(makeProblem(nonlinear, opposing)), referenceSolver),
          native(ModelDefinition(makeProblem(nonlinear, opposing)), nativeSolver)
    {
        auto ring = makeRing(opposing);
        reference.setInstancedMesh(ring);
        native.setInstancedMesh(std::move(ring));
        native.setNativeInstanced(true);
    }
};

bool testLinearSeries()
{
    Fixture setup(false, false);
    xfemm_test::CircuitEnergyOptions opts;
    opts.field.maximumRelativeResidual = 1e-4;
    auto result = xfemm_test::compareCircuitEnergySessions(
        setup.reference, *setup.referenceSolver,
        setup.native, *setup.nativeSolver, opts);
    if (!require(result.passed, "linear series", result.message)) return false;
    if (!verifyNativeResult(setup.native.model().problem(), *setup.nativeSolver, result.native))
        return false;
    if (!require(result.reference.circuits.size() == 1, "one series circuit")) return false;
    if (!require(result.reference.circuits[0].fluxLinkage != 0,
                 "series circuit does not silently report placeholder zero")) return false;
    if (!require(result.reference.energy > 0, "positive magnetic energy")) return false;
    const double gap = std::abs(result.reference.energy - result.reference.coenergy);
    if (!require(gap <= 1e-6 * std::max(result.reference.energy, 1e-9),
                 "linear energy equals coenergy", std::to_string(gap))) return false;
    if (!require(setup.native.materializationCount() == 0,
                 "native solver has no materialization")) return false;
    std::cout << "G5.3 linear " << result.message << '\n';
    return true;
}

bool testOpposingAndPassive()
{
    Fixture setup(false, true);
    xfemm_test::CircuitEnergyOptions opts;
    opts.field.maximumRelativeResidual = 1e-4;
    auto result = xfemm_test::compareCircuitEnergySessions(
        setup.reference, *setup.referenceSolver,
        setup.native, *setup.nativeSolver, opts);
    if (!require(result.passed, "opposing and passive circuits", result.message))
        return false;
    if (!verifyNativeResult(setup.native.model().problem(), *setup.nativeSolver, result.native))
        return false;
    if (!require(result.reference.circuits.size() == 2,
                 "two original user-visible circuits")) return false;
    if (!require(result.reference.circuits[0].current == 3. &&
                 result.reference.circuits[1].current == 0.,
                 "prescribed versus passive currents")) return false;
    if (!require(std::isfinite(result.reference.circuits[1].fluxLinkage),
                 "passive flux linkage is finite")) return false;
    if (!require(std::abs(result.reference.circuits[1].fluxLinkage) > 1e-12,
                 "passive coil has induced linkage from the driven phase"))
        return false;

    // A different field must change measured energy; comparing two calls
    // with reference-field values would be a vacuous test.
    const auto &rhs = setup.referenceSolver->solvedSystem().rhs();
    std::vector<double> altered(rhs.begin(), rhs.end());
    for (double &a : altered) a *= 1.1;
    const auto changed = xfemm_test::measureCircuitEnergy(
        setup.reference.model().problem(), setup.referenceSolver->solvedSolver(),
        setup.referenceSolver->solvedSolver(), altered);
    if (!require(std::abs(changed.energy - result.reference.energy) >
                     1e-5 * result.reference.energy,
                 "postprocessor measures supplied field, not cached reference"))
        return false;

    std::cout << "G5.3 opposed " << result.message << '\n';
    return true;
}

bool testNonlinearEnergy()
{
    Fixture setup(true, false);
    xfemm_test::CircuitEnergyOptions opts;
    opts.field.nodal.absoluteTolerance = opts.field.nodal.relativeTolerance = 1e-4;
    opts.field.matrixRelativeTolerance = 1e-3;
    opts.field.rhsRelativeTolerance = 1e-3;
    opts.field.maximumRelativeResidual = 1e-2;
    opts.field.fieldRelativeTolerance = 1e-4;
    opts.field.hRelativeTolerance = 1e-3;
    opts.fluxRelativeTolerance = 1e-3;
    opts.energyRelativeTolerance = 1e-3;
    auto result = xfemm_test::compareCircuitEnergySessions(
        setup.reference, *setup.referenceSolver,
        setup.native, *setup.nativeSolver, opts);
    if (!require(result.passed, "nonlinear energy/coenergy", result.message))
        return false;
    if (!verifyNativeResult(setup.native.model().problem(), *setup.nativeSolver, result.native))
        return false;
    if (!require(result.reference.energy > 0 && result.reference.coenergy > 0,
                 "nonlinear magnetic energy and coenergy are positive")) return false;
    std::cout << "G5.3 nonlinear " << result.message << '\n';
    return true;
}

bool testRejectedCircuitStep()
{
    // A single triangular winding in metres has A_z = B*y, with A = 0
    // on the base and uniform B and H. The height is 1 m and area is 0.5 m².
    // The weak form gives H*area = N*i/3. The integrated linkage is
    // N*depth*B/3. With N = 2 and depth = 0.15 m, this gives the exact
    // (i, linkage) pairs (150 A, 0.05 Wb-turn), (375 A, 0.10 Wb-turn),
    // and (675 A, 0.15 Wb-turn) at three tabulated B-H points.
    auto problem = makeProblem(true, false);
    problem->LengthUnits = LengthMeters;
    // A smooth saturating law preserves the tabulated points during spline
    // preparation, so the reference values need no solver-dependent fit.
    static_cast<CMMaterialProp &>(*problem->blockproplist[0]).Hdata = {0., 200., 500., 900., 1400.};
    SolverMesh triangle;
    triangle.nodes = {{0., 0., 2}, {1., 0., 2}, {0., 1., 0}};
    triangle.elements = {{{{0, 1, 2}}, 1}};
    triangle.edges = {{0, 1, 0}, {1, 2, 0}, {2, 0, 0}};
    InstancedMesh mesh;
    mesh.templates.emplace_back();
    mesh.templates.back().localMesh = std::move(triangle);
    mesh.instances.emplace_back();

    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession field(ModelDefinition(std::move(problem)), backend);
    field.setInstancedMesh(std::move(mesh));
    field.setNativeInstanced(true);
    field.setNativeWarmStart(true);
    const auto phase = field.model().circuit("phase");

    struct CircuitState {
        double time;
        double current;
        double linkage;
    };
    const auto evaluateField = [&](double current) {
        field.setCircuitCurrent(phase, current);
        const auto trial = field.solve();
        FPProc post;
        if (!post.OpenNativeDocument(field.model().problem(), *backend))
            throw std::runtime_error("cannot read the trial field");
        const double linkage = post.GetFluxLinkage(0).re;
        if (!std::isfinite(linkage))
            throw std::runtime_error("non-finite trial flux linkage");
        return CircuitState{trial.time, current, linkage};
    };

    // The external circuit uses backward Euler with the last accepted
    // linkage as history and asks the field solver for linkage at each guess.
    constexpr double resistance = 0.02;
    constexpr double sourceVoltage = 20.;
    constexpr double voltageTolerance = 1e-7;
    const auto residual = [=](const CircuitState &trial, const CircuitState &accepted, double dt) {
        return resistance * trial.current + (trial.linkage - accepted.linkage) / dt - sourceVoltage;
    };
    const auto solveCircuit = [&](const CircuitState &accepted, double dt, const CircuitState &upper) {
        double low = accepted.current;
        double high = upper.current;
        if (residual(accepted, accepted, dt) >= 0. || residual(upper, accepted, dt) <= 0.)
            throw std::runtime_error("circuit current root is not bracketed");
        for (int i = 0; i < 60; ++i) {
            const auto trial = evaluateField((low + high) / 2.);
            const double voltageError = residual(trial, accepted, dt);
            if (std::abs(voltageError) <= voltageTolerance)
                return trial;
            if (voltageError < 0.)
                low = trial.current;
            else
                high = trial.current;
        }
        throw std::runtime_error("circuit iteration did not satisfy the voltage equation");
    };
    const auto matches = [](const CircuitState &state, double current, double linkage, const char *point) {
        return require(std::abs(state.current - current) < 2e-5 &&
                       std::abs(state.linkage - linkage) < 3e-9, point,
                       "current=" + std::to_string(state.current) +
                       " linkage=" + std::to_string(state.linkage));
    };

    const auto accepted = evaluateField(150.);
    if (!matches(accepted, 150., 0.05, "initial accepted circuit state"))
        return false;

    const double rejectedDt = (0.15 - 0.05) / (sourceVoltage - resistance * 675.);
    field.setTime(accepted.time + rejectedDt);
    const auto rejected = solveCircuit(accepted, rejectedDt, evaluateField(sourceVoltage / resistance));
    if (!matches(rejected, 675., 0.15, "converged circuit trial before rejection"))
        return false;

    // Force a rejection at the circuit level. The retry begins at the
    // rejected current as a predictor, but uses the original accepted flux
    // in d(linkage)/dt. The same current at an earlier time still has the
    // same magnetostatic field, and the rejected field is still the seed.
    const double retryDt = (0.10 - 0.05) / (sourceVoltage - resistance * 375.);
    field.setTime(accepted.time + retryDt);
    const auto predictor = evaluateField(rejected.current);
    const auto &report = backend->nativeSolveReport();
    if (!require(report.first.seedUsed && report.first.assemblies == 1 &&
                 report.first.linearIterations == 0 &&
                 report.coldRetry.status == NativeStaticSolveReport::Status::NotRun &&
                 predictor.time == accepted.time + retryDt && predictor.time < rejected.time &&
                 predictor.linkage == rejected.linkage,
                 "retry reuses the last converged trial field"))
        return false;
    const auto retried = solveCircuit(accepted, retryDt, predictor);
    if (!matches(retried, 375., 0.10, "retry uses accepted circuit history") ||
        !require(std::abs(residual(retried, rejected, retryDt)) > sourceVoltage,
                 "rejected flux would give an incorrect circuit voltage"))
        return false;

    // Commit the successful retry in the circuit, then advance once more
    // so retaining the original accepted flux indefinitely also fails.
    const double nextDt = (0.15 - 0.10) / (sourceVoltage - resistance * 675.);
    field.setTime(retried.time + nextDt);
    const auto next = solveCircuit(retried, nextDt, evaluateField(sourceVoltage / resistance));
    return matches(next, 675., 0.15, "next step uses the committed retry") &&
           require(field.viewGenerationCount() == 1 && field.materializationCount() == 0 &&
                   backend->nativeOrderingBuildCount() == 1, "circuit steps reuse native topology");
}

// Construct the whole annulus independently of template expansion and welding.
class FullRingMesher final : public fmesher::MesherBackend {
public:
    const char *name() const override { return "full-ring"; }
    MeshResult mesh(FemmProblem &, const MeshingRequest &) override
    {
        MeshResult result;
        result.status = MeshStatus::Success;
        auto &m = result.mesh;
        for (int i = 0; i < 6; ++i) {
            const double a = i * pi / 3.;
            m.nodes.push_back({std::cos(a), std::sin(a), 2});
            m.nodes.push_back({2 * std::cos(a), 2 * std::sin(a), 0});
            const MeshIndex l = 2*i, r = (l+2)%12;
            m.elements.push_back({{{l, l+1, r+1}}, i+1});
            m.elements.push_back({{{l, r+1, r}}, i+1});
            m.edges.insert(m.edges.end(), {{l,l+1,0}, {l+1,r+1,0}, {l,r,0}, {l,r+1,0}});
        }
        return result;
    }
};

enum class Path { Full, Materialized, Native };

std::vector<double> circuitValues(Path path, bool series, bool conductive, bool nonlinear)
{
    auto problem = makeProblem(nonlinear, true);
    problem->LengthUnits = LengthMeters;
    auto &material = dynamic_cast<CMMaterialProp &>(*problem->blockproplist[0]);
    material.Cduct = conductive ? 58. : 0.;
    for (auto &c : problem->circproplist)
        c->CircType = series ? 1 : 0;
    auto &source = dynamic_cast<CMBlockLabel &>(*problem->labellist[0]);
    source.Turns = 1;
    auto ring = makeRing(false);
    // Pin the complete inner rim, including both sides of each seam.
    ring.templates[0].localMesh.nodes[2].boundaryMarker = 2;
    for (int i = 0; i < 6; ++i) {
        const int turns = series && i >= 4 ? -1 : 1;
        if (path == Path::Full) {
            auto label = std::make_unique<CMBlockLabel>(source);
            label->Turns = turns;
            label->InCircuit = i % 2;
            if (i) problem->labellist.push_back(std::move(label));
        } else {
            InstanceRegionOverride change;
            change.sourceBlockLabel = 0;
            change.circuit = i % 2;
            change.currentScale = turns;
            ring.instances[i].regionOverrides.push_back(change);
        }
    }
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(std::move(problem)),
                            std::make_shared<FullRingMesher>(), backend);
    if (path != Path::Full) session.setInstancedMesh(std::move(ring));
    session.setNativeInstanced(path == Path::Native);
    std::vector<double> values;
    for (double sense : {0., -1.}) {
        session.setCircuitCurrent(session.model().circuit("sense"), sense);
        session.solve();
        FPProc post;
        const auto &model = session.model().problem();
        const bool opened = path == Path::Native ? post.OpenNativeDocument(model, *backend)
            : post.OpenDocument(model, backend->solvedSolver(), backend->solvedSystem());
        if (!opened || post.circproplist.size() != 2 || post.blocklist.size() != 6 ||
            session.materializationCount() != (path == Path::Materialized ? 1u : 0u))
            throw std::runtime_error("unexpected circuit layout or solve path");
        for (int k = 0; k < 2; ++k) {
            const auto &c = post.circproplist[k];
            const double amps = k ? sense : (nonlinear ? 50. : 3.);
            if (c.CircName != (k ? "sense" : "phase") || c.Amps != amps)
                throw std::runtime_error("wrong solved circuit identity or current");
            const auto flux = post.GetFluxLinkage(k);
            if (k == 0 && !(std::abs(flux.re) > 1e-12))
                throw std::runtime_error("trivial drive linkage");
            values.push_back(flux.re);
            values.push_back(post.GetVoltageDrop(k).re);
            for (int i = k; i < 6; i += 2) {
                auto &label = post.blocklist[i];
                if (label.InCircuit != k || label.Turns != (series && i >= 4 ? -1 : 1))
                    throw std::runtime_error("wrong phase or turn sign");
                label.IsSelected = true;
                const auto current = post.BlockIntegral(7).re;
                const double expected = series ? amps * label.Turns : amps / 3.;
                if (!(std::abs(current - expected) < 1e-8))
                    throw std::runtime_error("incorrect integrated branch current");
                values.push_back(current / post.BlockIntegral(5).re);
                if (conductive) values.push_back(post.BlockIntegral(4).re);
                label.IsSelected = false;
            }
        }
        for (auto &label : post.blocklist) label.IsSelected = true;
        values.push_back(post.BlockIntegral(2).re);
        values.push_back(post.BlockIntegral(17).re);
    }
    return values;
}

bool testCircuitPaths()
{
    for (bool series : {false, true})
        for (bool conductive : {false, true})
            for (bool nonlinear : {false, true}) {
                const auto full = circuitValues(Path::Full, series, conductive, nonlinear);
                for (auto path : {Path::Materialized, Path::Native}) {
                    const auto actual = circuitValues(path, series, conductive, nonlinear);
                    for (std::size_t i = 0; i < full.size(); ++i)
                        if (!require(std::abs(full[i] - actual.at(i)) <=
                                     1e-13 + 1e-6 * std::abs(full[i]),
                                     "circuit path mismatch at value " + std::to_string(i),
                                     std::string(series ? "series" : "parallel") +
                                     (conductive ? " solid" : " insulating") +
                                     (nonlinear ? " nonlinear" : " linear") +
                                     (path == Path::Native ? " native" : " materialized")))
                            return false;
                }
            }
    return true;
}

bool testInputGuard()
{
    Fixture setup(false, false);
    // First prepare a real materialized solve; a vector of the wrong dimension
    // must never silently read the solver's previous RHS.
    setup.reference.solve();
    try {
        (void)xfemm_test::measureCircuitEnergy(
            setup.reference.model().problem(), setup.referenceSolver->solvedSolver(),
            setup.referenceSolver->solvedSolver(), {1.});
        return require(false, "reject incorrect nodal field dimensions");
    } catch (const std::invalid_argument &) {
        return true;
    }
}

} // namespace

int main(int argc, char **argv)
{
    if (argc == 2 && std::string(argv[1]) == "--rejected-step") {
        try {
            return testRejectedCircuitStep() ? 0 : 1;
        } catch (const std::exception &error) {
            std::cerr << "Rejected circuit step: " << error.what() << '\n';
            return 1;
        }
    }

    bool success = testCircuitPaths();
    success = testLinearSeries() && success;
    success = testOpposingAndPassive() && success;
    success = testNonlinearEnergy() && success;
    success = testInputGuard() && success;
    if (success)
        std::cout << "G5.3 circuit, energy and coenergy equivalence tests passed\n";
    return success ? 0 : 1;
}
