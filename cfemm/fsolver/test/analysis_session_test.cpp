#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"

#include "CBoundaryProp.h"
#include "CBlockLabel.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "MesherBackend.h"
#include "TriangleMesherBackend.h"

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#define REQUIRE(expr) do { if (!(expr)) throw std::runtime_error("Session requirement failed: " #expr); } while (false)

namespace {

class RecordingBackend final : public femm::AnalysisSolverBackend {
public:
    void synchronize(const femm::ModelDefinition &, const femm::SolveParameters &,
                     const femm::PreparedAnalysis &,
                     std::shared_ptr<const femm::mesh::SolverMesh> mesh,
                     std::uint64_t topology, femm::Dirty rebuilt) override
    {
        lastMesh = std::move(mesh);
        lastTopology = topology;
        lastRebuilt = rebuilt;
        ++synchronizations;
    }

    femm::TrialSolution solve(const femm::ModelDefinition &,
                              const femm::SolveParameters &parameters,
                              const femm::PreparedAnalysis &) override
    {
        ++solves;
        femm::TrialSolution result;
        result.backendState = "accepted-field-state";
        for (const auto &entry : parameters.circuitConstraints) {
            if (entry.second.kind == femm::CircuitConstraintKind::PrescribedCurrent)
                result.circuits.push_back({entry.first, entry.second.value,
                                           entry.second.value * 2.0, std::nullopt});
        }
        return result;
    }

    femm::Dirty lastRebuilt = femm::Dirty::None;
    int synchronizations = 0;
    int solves = 0;
    std::shared_ptr<const femm::mesh::SolverMesh> lastMesh;
    std::uint64_t lastTopology = 0;
};

class RecordingMesher final : public fmesher::MesherBackend {
public:
    const char *name() const override { return "Recording"; }
    femm::mesh::MeshResult mesh(femm::FemmProblem &,
                                const femm::mesh::MeshingRequest &request) override
    {
        ++calls;
        lastPeriodic = request.createPeriodicFieldConstraints;
        femm::mesh::MeshResult result;
        result.status = femm::mesh::MeshStatus::Success;
        // Marker two selects the first point property (SolverMesh.h: a node
        // marker m maps to point property m - 2). Pinning one node to A = 0
        // makes the single-element patch well posed; without a Dirichlet
        // constraint the stiffness matrix is singular and a nonzero
        // excitation drives the solution to infinity.
        result.mesh.nodes = {{0, 0, 2}, {1, 0, 0}, {0, 1, 0}};
        result.mesh.elements.push_back({{{0, 1, 2}}, 1});
        result.mesh.edges = {{0, 1, 0}, {1, 2, 0}, {2, 0, 0}};
        return result;
    }
    int calls = 0;
    bool lastPeriodic = false;
};

class HoleRegionMesher final : public fmesher::MesherBackend {
public:
    const char *name() const override { return "HoleRegion"; }
    femm::mesh::MeshResult mesh(femm::FemmProblem &,
                                const femm::mesh::MeshingRequest &) override
    {
        femm::mesh::MeshResult result;
        result.status = femm::mesh::MeshStatus::Success;
        // Region attribute one denotes the first non-hole label even though a
        // hole precedes it in FemmProblem::labellist.
        result.mesh.nodes = {{0, 0, 2}, {1, 0, 0}, {0, 1, 0}};
        result.mesh.elements.push_back({{{0, 1, 2}}, 1});
        result.mesh.edges = {{0, 1, 0}, {1, 2, 0}, {2, 0, 0}};
        return result;
    }
};

std::unique_ptr<femm::FemmProblem> makeHoleRegionProblem()
{
    auto problem = std::make_unique<femm::FemmProblem>(femm::FileType::MagneticsFile);
    auto point = std::make_unique<femm::CMPointProp>();
    point->PointName = "fixed";
    point->A = 0;
    problem->nodeproplist.push_back(std::move(point));
    auto material = std::make_unique<femm::CMMaterialProp>();
    material->BlockName = "air";
    material->mu_x = material->mu_y = 1;
    problem->blockproplist.push_back(std::move(material));
    auto hole = std::make_unique<femm::CMBlockLabel>();
    hole->BlockType = -1;
    hole->BlockTypeName = "<No Mesh>";
    problem->labellist.push_back(std::move(hole));
    auto region = std::make_unique<femm::CMBlockLabel>();
    region->BlockType = 0;
    region->BlockTypeName = "air";
    problem->labellist.push_back(std::move(region));
    return problem;
}

std::unique_ptr<femm::FemmProblem> makeProblem()
{
    auto problem = std::make_unique<femm::FemmProblem>(femm::FileType::MagneticsFile);

    // RecordingMesher tags one node with this property so that the mesh
    // carries a Dirichlet constraint.
    auto point = std::make_unique<femm::CMPointProp>();
    point->PointName = "fixed";
    point->A = 0;
    problem->nodeproplist.push_back(std::move(point));

    auto material = std::make_unique<femm::CMMaterialProp>();
    material->BlockName = "steel";
    material->mu_x = 100;
    material->mu_y = 100;
    problem->blockproplist.push_back(std::move(material));

    auto circuit = std::make_unique<femm::CMCircuit>();
    circuit->CircName = "phase-a";
    circuit->CircType = 1;
    circuit->Amps = 3;
    problem->circproplist.push_back(std::move(circuit));

    auto first = std::make_unique<femm::CMBlockLabel>();
    first->BlockType = 0;
    first->BlockTypeName = "steel";
    first->InCircuit = 0;
    first->Turns = 10;
    problem->labellist.push_back(std::move(first));
    auto second = std::make_unique<femm::CMBlockLabel>();
    second->BlockType = 0;
    second->BlockTypeName = "steel";
    second->InCircuit = 0;
    second->Turns = -5;
    problem->labellist.push_back(std::move(second));

    auto gap = std::make_unique<femm::CMBoundaryProp>();
    gap->BdryName = "rotor-gap";
    gap->BdryFormat = 6;
    gap->InnerAngle = 1;
    gap->OuterAngle = 2;
    problem->lineproplist.push_back(std::move(gap));
    return problem;
}

} // namespace

int main()
{
    {
        // Tangle is the default session backend; Triangle stays explicitly
        // injectable for compatibility and baseline generation.
        auto solver = std::make_shared<femm::FSolverAnalysisBackend>();
        femm::AnalysisSession defaultSession(femm::ModelDefinition(makeProblem()), solver);
        REQUIRE(std::string(defaultSession.mesherBackendName()) == "Tangle");
        defaultSession.setMesher(std::make_shared<fmesher::TriangleMesherBackend>());
        REQUIRE(std::string(defaultSession.mesherBackendName()) == "Triangle");
    }

    {
        auto solver = std::make_shared<femm::FSolverAnalysisBackend>();
        auto mesher = std::make_shared<HoleRegionMesher>();
        femm::AnalysisSession holeSession(femm::ModelDefinition(makeHoleRegionProblem()),
                                          mesher, solver);
        holeSession.solve();
        const auto &imported = solver->solvedSolver();
        REQUIRE(imported.labellist.size() == 1);
        REQUIRE(imported.labellist.front().BlockType == 0);
        REQUIRE(imported.labellist.front().BlockTypeName == "air");
        REQUIRE(imported.meshele.size() == 1);
        REQUIRE(imported.meshele.front().lbl == 0);
        REQUIRE(imported.meshele.front().blk == 0);
    }

    auto backend = std::make_shared<RecordingBackend>();
    auto mesher = std::make_shared<RecordingMesher>();
    femm::AnalysisSession session(femm::ModelDefinition(makeProblem()), mesher, backend);

    const auto circuit = session.model().circuit("phase-a");
    const auto material = session.model().material("steel");
    const auto gap = session.model().airGap("rotor-gap");

    session.synchronize();
    REQUIRE(backend->synchronizations == 1);
    REQUIRE(mesher->calls == 1);
    REQUIRE(backend->lastMesh == session.mesh());
    REQUIRE(backend->lastTopology == session.meshTopologyIdentity());
    REQUIRE(session.prepared().circuits.size() == 2);
    REQUIRE(session.prepared().circuits[0].signedTurns == 10);
    REQUIRE(session.prepared().circuits[1].signedTurns == -5);
    // Preparing series windings must not rewrite the authoritative labels or circuit.
    REQUIRE(session.model().problem().labellist[0]->InCircuit == 0);
    REQUIRE(dynamic_cast<const femm::CMCircuit *>(
               session.model().problem().circproplist[0].get())->CircType == 1);

    session.setCircuitCurrent(circuit, CComplex(7, 0));
    session.synchronize();
    REQUIRE(backend->synchronizations == 2);
    REQUIRE(mesher->calls == 1); // circuit changes do not affect topology.
    REQUIRE((session.dirty() & femm::Dirty::SolveState) != femm::Dirty::None);
    REQUIRE(session.prepared().circuits[0].constraint.value == CComplex(7, 0));

    session.setAirGapAngle(gap, 12, 2);
    session.setFrequency(50);
    session.setMaterialProperty(material, femm::MaterialProperty::Conductivity, 5.8);
    session.synchronize();
    REQUIRE(session.prepared().frequency == 50);
    REQUIRE(session.prepared().airGapPositions.at(gap).innerAngle == 12);
    REQUIRE(session.model().problem().Frequency == 0); // not copied to the model.

    const auto trial = session.solve();
    REQUIRE(backend->solves == 1);
    REQUIRE(trial.id != 0);
    REQUIRE(trial.circuits[0].fluxLinkage == CComplex(14, 0));
    const auto accepted = session.acceptSolution(trial);
    REQUIRE(accepted->backendState == "accepted-field-state");
    REQUIRE(session.solveParameters().initialState == accepted);

    session.setTime(0.01);
    bool staleRejected = false;
    try {
        session.acceptSolution(trial);
    } catch (const std::invalid_argument &) {
        staleRejected = true;
    }
    REQUIRE(staleRejected);

    const auto before = session.solveParameters();
    bool invalidBatchRejected = false;
    try {
        session.updateSolveParameters([](femm::SolveParameters &parameters) {
            parameters.frequency = -1;
        });
    } catch (const std::invalid_argument &) {
        invalidBatchRejected = true;
    }
    REQUIRE(invalidBatchRejected);
    REQUIRE(session.solveParameters().frequency == before.frequency);

    auto concrete = std::make_shared<femm::FSolverAnalysisBackend>();
    auto concreteMesher = std::make_shared<RecordingMesher>();
    femm::AnalysisSession concreteSession(femm::ModelDefinition(makeProblem()),
                                          concreteMesher, concrete);
    concreteSession.synchronize();
    REQUIRE(concreteSession.meshGenerationCount() == 1);
    REQUIRE(concrete->topologyImportCount() == 1);
    REQUIRE(concrete->orderingCount() == 1);
    constexpr int evaluations = 3;
    femm::TrialSolution lastTrial;
    for (int step = 0; step < evaluations; ++step) {
        concreteSession.setCircuitCurrent(concreteSession.model().circuit("phase-a"),
                                          CComplex(9 + step, 0));
        concreteSession.setAirGapAngle(concreteSession.model().airGap("rotor-gap"),
                                       4 + step, 5);
        concreteSession.setTime(0.01 * step);
        lastTrial = concreteSession.solve();
    }
    REQUIRE(concreteMesher->calls == 1);
    REQUIRE(concreteSession.meshGenerationCount() == 1);
    REQUIRE(concrete->topologyImportCount() == 1);
    REQUIRE(concrete->orderingCount() == 1);
    REQUIRE(concrete->solveCount() == evaluations);
    // Assembly reuse is intentionally not part of this contract yet.
    REQUIRE(concrete->operatorAssemblyCount() >= 1);
    REQUIRE(concrete->operatorAssemblyCount() <= evaluations);
    REQUIRE(concrete->rightHandSideAssemblyCount() >= 1);
    REQUIRE(concrete->rightHandSideAssemblyCount() <= evaluations);
    REQUIRE(concrete->meshFileWriteCount() == 0);
    REQUIRE(concrete->meshFileReadCount() == 0);

    const auto &solved = concrete->solvedSolver();
    REQUIRE(solved.NumCircProps == 3);
    REQUIRE(solved.labellist[0].InCircuit == 1);
    REQUIRE(solved.labellist[1].InCircuit == 2);
    REQUIRE(solved.circproplist[1].Amps == CComplex(110, 0));
    REQUIRE(solved.circproplist[2].Amps == CComplex(-55, 0));
    // The expanded excitation must produce a finite field. A singular,
    // unconstrained patch would still be reported as solved by the legacy
    // conjugate-gradient backend while returning infinities, and would make
    // the PETSc backend report a divergence instead.
    REQUIRE(lastTrial.real);
    for (double a : lastTrial.real->nodal.magneticVectorPotential)
        REQUIRE(std::isfinite(a));

    auto parallelProblem = makeProblem();
    dynamic_cast<femm::CMCircuit *>(parallelProblem->circproplist[0].get())->CircType = 0;
    auto parallelBackend = std::make_shared<femm::FSolverAnalysisBackend>();
    auto parallelMesher = std::make_shared<RecordingMesher>();
    femm::AnalysisSession parallelSession(femm::ModelDefinition(std::move(parallelProblem)),
                                          parallelMesher, parallelBackend);
    parallelSession.setCircuitVoltage(parallelSession.model().circuit("phase-a"),
                                      CComplex(5, 0));
    bool parallelVoltageRejected = false;
    try {
        parallelSession.solve();
    } catch (const std::invalid_argument &) {
        parallelVoltageRejected = true;
    }
    REQUIRE(parallelVoltageRejected);

    concreteSession.setFrequency(50.);
    try {
        concreteSession.solve();
    } catch (const std::invalid_argument &error) {
        REQUIRE(std::string(error.what()).find("zero-frequency") != std::string::npos);
        return 0;
    }
    throw std::runtime_error("harmonic session unexpectedly accepted");
}
