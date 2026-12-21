// These checks must also run in Release machine builds.
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"
#include "NativeEquivalence.h"

#include "CBlockLabel.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "CPointProp.h"

#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace {

using namespace femm;
using namespace femm::mesh;

std::unique_ptr<FemmProblem> makeProblem()
{
    auto problem = std::make_unique<FemmProblem>(FileType::MagneticsFile);

    auto point = std::make_unique<CMPointProp>();
    point->PointName = "fixed";
    point->A = 0;
    problem->nodeproplist.push_back(std::move(point));

    auto material = std::make_unique<CMMaterialProp>();
    material->BlockName = "copper";
    material->mu_x = material->mu_y = 1;
    material->H_c = 1;
    problem->blockproplist.push_back(std::move(material));

    auto circuit = std::make_unique<CMCircuit>();
    circuit->CircName = "phase";
    circuit->CircType = 1;
    circuit->Amps = 1;
    problem->circproplist.push_back(std::move(circuit));

    auto label = std::make_unique<CMBlockLabel>();
    label->BlockType = 0;
    label->BlockTypeName = "copper";
    label->InCircuit = 0;
    label->Turns = 1;
    problem->labellist.push_back(std::move(label));
    return problem;
}

MeshTemplate makeSquareTemplate()
{
    MeshTemplate meshTemplate;
    SolverMesh &mesh = meshTemplate.localMesh;
    // Node 0 carries point-property marker 2 (SolverMesh marker m maps to point
    // property m - 2), pinning A = 0 so the patch is well posed.
    mesh.nodes = {{0, 0, 2}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    mesh.elements.push_back({{{0, 1, 2}}, 1});
    mesh.elements.push_back({{{0, 2, 3}}, 1});
    mesh.edges = {{0, 1, 0}, {1, 2, 0}, {2, 3, 0}, {3, 0, 0}, {0, 2, 0}};
    return meshTemplate;
}

InstancedMesh makeInstanced()
{
    InstancedMesh instanced;
    instanced.templates.push_back(makeSquareTemplate());
    MeshInstance first;
    first.templateIndex = 0;
    MeshInstance second;
    second.templateIndex = 0;
    second.transform.translationXMetres = 2.0;
    instanced.instances.push_back(first);
    instanced.instances.push_back(second);
    return instanced;
}

bool testIndependentPhysicsAndCaches()
{
    auto solver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeProblem()), solver);
    session.setInstancedMesh(makeInstanced());

    session.synchronize();
    const auto mesh = session.mesh();
    // Two instances of a one-label template produce two independent labels.
    for (const auto &element : mesh->elements)
        assert(element.regionAttribute >= 1 && element.regionAttribute <= 2);
    assert(session.prepared().labels.size() == 2);
    assert(session.prepared().circuits.size() == 2);
    assert(session.materializationCount() == 1);
    assert(session.templateTopologyIdentity() != 0);
    assert(session.instanceLayoutIdentity() != 0);
    assert(session.instancingProvenance().elementProvenance.size() == mesh->elements.size());
    assert(session.elementsForInstance(0).size() + session.elementsForInstance(1).size() ==
           mesh->elements.size());
    assert(session.elementsForInstance(0).size() == 2);
    assert(session.nodesForInstance(0).size() == 4);

    // Instancing alone introduces no periodic constraint.
    assert(mesh->periodicConstraints.empty());

    // Alternating physics on the second instance: reversed current and a
    // rotated magnetisation, resolved without touching the template.
    std::vector<InstanceRegionOverride> overrides;
    InstanceRegionOverride override0;
    override0.sourceBlockLabel = 0;
    override0.currentScale = -1.0;
    override0.magnetisationRotationDegrees = 180.0;
    overrides.push_back(override0);
    session.setInstanceRegionOverrides(1, overrides);

    session.synchronize();
    assert(session.prepared().labels[0].Turns == 1);
    assert(session.prepared().labels[1].Turns == -1);
    assert(session.prepared().labels[0].MagDir == 0.0);
    assert(session.prepared().labels[1].MagDir == 180.0);
    assert(session.prepared().labels[0].InCircuit == 0);
    assert(session.prepared().labels[1].InCircuit == 0);
    // Physics changes reuse topology: no re-materialisation and no re-import.
    assert(session.materializationCount() == 1);
    assert(solver->topologyImportCount() == 1);

    const auto trial = session.solve();
    assert(solver->solveCount() == 1);
    assert(trial.real);
    bool nonTrivial = false;
    for (double value : trial.real->nodal.magneticVectorPotential) {
        assert(std::isfinite(value));
        nonTrivial = nonTrivial || std::abs(value) > 1e-12;
    }
    assert(nonTrivial);

    // A transform change refreshes imported coordinates. A rigid
    // rotation also carries the constant magnetisation with it: the instance
    // rotation (90) is added before the explicit override delta (180).
    RigidTransform2D moved;
    moved.translationXMetres = 4.0;
    moved.rotationDegrees = 90.0;
    session.setInstanceTransform(1, moved);
    session.synchronize();
    assert(session.materializationCount() == 2);
    assert(solver->topologyImportCount() == 1);
    assert(session.prepared().labels[1].MagDir == 270.0);

    assert(solver->coordinateRefreshCount() == 1);
    const auto movedState = session.prepared().identities;
    session.setInstanceTransform(1, moved);
    session.synchronize();
    assert(session.prepared().identities.geometry == movedState.geometry);
    assert(solver->coordinateRefreshCount() == 1);

    // Circuit, material, and solve-parameter changes never touch topology.
    session.setCircuitCurrent(session.model().circuit("phase"), CComplex(2, 0));
    session.synchronize();
    const auto driven = session.prepared().identities;
    assert(driven.load != movedState.load);
    assert(driven.system == movedState.system);
    assert(driven.geometry == movedState.geometry);
    assert(driven.frames == movedState.frames);
    session.setMaterialProperty(session.model().material("copper"),
                                MaterialProperty::Conductivity, 5.8);
    session.synchronize();
    assert(session.materializationCount() == 2);
    assert(solver->topologyImportCount() == 1);

    const auto material = session.prepared().identities;
    assert(driven.coefficients != material.coefficients);
    assert(driven.system != material.system);
    assert(driven.load != material.load);
    assert(driven.layout == material.layout);
    assert(driven.geometry == material.geometry);

    // Clearing instancing returns to the mesher path.
    session.clearInstancedMesh();
    assert(!session.instancedMesh());
    return true;
}

// Two initially rotated squares share the edge from (2,3) to (2,4).
// Reflect the second before rotation. A third, independent square stays put.
InstancedMesh rigidFixture()
{
    auto input = makeInstanced();
    input.templates[0].seams.push_back({"join", {0, 1}});
    input.instances[0].transform = {90., 2., 3.};
    input.instances[1].transform = {90., 2., 3., true};
    input.instances[0].seamConnections.push_back({0, 1, 0});
    input.instances.emplace_back();
    input.instances.back().transform = {-0., -3., -0.};
    return input;
}

// Reuse connectivity only. Supply all world coordinates and magnet angles
// directly on a single identity placement, without calling a pose evaluator.
InstancedMesh explicitPatch(const AnalysisSession::GroupPose &p, double c, double s)
{
    auto expanded = rigidFixture().materialize();
    assert(expanded.succeeded() && expanded.mesh.nodes.size() == 10);
    auto &mesh = expanded.mesh;
    mesh.nodes = {{2,3,2}, {2,4}, {1,4}, {1,3}, {3,4}, {3,3},
                  {-3,0,2}, {-2,0}, {-2,1}, {-3,1}};
    for (std::size_t i = 0; i < 6; ++i) {
        const double x = mesh.nodes[i].x - p.centerXMetres;
        const double y = mesh.nodes[i].y - p.centerYMetres;
        mesh.nodes[i].x = p.centerXMetres + c*x - s*y + p.translationXMetres;
        mesh.nodes[i].y = p.centerYMetres + s*x + c*y + p.translationYMetres;
    }
    for (std::size_t i = 0; i < mesh.elements.size(); ++i)
        mesh.elements[i].regionAttribute = 1 + i / 2;

    InstancedMesh patch;
    patch.templates.emplace_back();
    patch.templates.front().localMesh = std::move(mesh);
    patch.instances.emplace_back();
    auto problem = makeProblem();
    const auto &label = static_cast<const CMBlockLabel &>(*problem->labellist.front());
    patch.templateLabels = {{label, label, label}};
    patch.templateLabels[0][0].MagDir = 90. + p.rotationDegrees;
    patch.templateLabels[0][1].MagDir = 270. + p.rotationDegrees;
    return patch;
}

void testRigidPose(bool native)
{
    using Pose = AnalysisSession::GroupPose;
    using Placement = AnalysisDiagnostics::Placement;
    auto solver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeProblem()), solver);
    session.setNativeInstanced(native);
    if (native) {
        solver->setNativeLinearQualification(true);
        session.setNativeWarmStart(true);
    }
    session.setInstancedMesh(rigidFixture());
    const auto body = session.assemblyGroup({0, 1});
    const auto initial = session.solve();
    const auto ids = session.prepared().identities;
    const auto capture = session.logicalView();
    const auto bytes = session.diagnostics().storedBytes;
    auto previous = initial;
    const auto move = [&](const Pose &pose, double cosine, double sine) {
        session.setGroupPose(body, pose);
        assert(session.diagnostics().placement == Placement::Committed);
        assert(!session.solveParameters().initialState);
        assert(!solver->hasNativeSessionResult());
        try {
            session.acceptSolution(previous);
            assert(false);
        } catch (const std::invalid_argument &) {}
        const auto moved = session.solve();
        assert(moved.modelRevision == previous.modelRevision + 1);
        const auto &now = session.prepared().identities;
        assert(now.sameOrdering(ids) && session.diagnostics().storedBytes == bytes);
        assert(solver->orderingCount() + solver->nativeOrderingBuildCount() == 1);
        assert(solver->topologyImportCount() == (native ? 0u : 1u));
        if (native)
            assert(!session.materializationCount() && !solver->nativeSolveReport().first.seedUsed);

        AnalysisSession control(ModelDefinition(makeProblem()), std::make_shared<FSolverAnalysisBackend>());
        control.setInstancedMesh(explicitPatch(pose, cosine, sine));
        const auto expected = control.solve();
        const auto comparison = xfemm_test::compareNodalSolutions(expected, moved);
        if (!comparison.passed)
            throw std::runtime_error(comparison.message);
        for (std::size_t i = 0; i < 3; ++i)
            assert(session.prepared().labels[i].MagDir == control.prepared().labels[i].MagDir);

        std::vector<double> x, y;
        if (native)
            session.logicalView()->allNodeCoordinates(x, y);
        const auto &nodes = control.mesh()->nodes;
        assert((native ? x.size() : session.mesh()->nodes.size()) == nodes.size());
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            double a, b;
            if (native) {
                session.logicalView()->nodeCoordinates(i, a, b);
                assert(x.at(i) == a && y.at(i) == b);
            } else {
                a = session.mesh()->nodes[i].x;
                b = session.mesh()->nodes[i].y;
            }
            assert(std::abs(a - nodes[i].x) < 1.e-14 && std::abs(b - nodes[i].y) < 1.e-14);
        }
        previous = moved;
    };

    move({1., 3., 0., .25, -.125}, 1., 0.);
    assert(session.prepared().identities.orientation == ids.orientation);
    assert(session.prepared().identities.frames == ids.frames);
    move({1., 3., 90.}, 0., 1.);
    assert(session.prepared().identities.orientation != ids.orientation);
    assert(session.prepared().identities.frames != ids.frames);
    const Pose combined{1.25, 3.5, -36.86989764584402, -.125, .375};
    move(combined, .8, -.6); // clockwise 3-4-5 triangle, then world shift
    const auto first = previous;
    session.setGroupPose(body, combined);
    assert(session.diagnostics().placement == Placement::Unchanged);
    if (native) {
        previous = session.solve();
        assert(solver->nativeSolveReport().first.seedUsed);
        assert(solver->nativeSolveReport().first.linearIterations == 0);
    }
    const auto currentView = session.logicalView();
    const auto currentMesh = session.mesh();
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const auto &bad : {Pose{inf}, Pose{0., nan}, Pose{0., 0., nan},
                            Pose{0., 0., 0., inf}, Pose{0., 0., 0., 0., -inf}}) {
        try {
            session.setGroupPose(body, bad);
            assert(false);
        } catch (const std::invalid_argument &) {}
        assert(session.diagnostics().placement == Placement::Rejected);
    }
    try {
        session.setGroupPose(session.assemblyGroup({0}), {0., 0., 0., .25, 0.});
        assert(false);
    } catch (const std::runtime_error &) {}
    assert(session.logicalView() == currentView && session.mesh() == currentMesh);
    assert(session.dirty() == Dirty::None && solver->hasNativeSessionResult() == native);
    assert(session.acceptSolution(previous));

    move({}, 1., 0.);
    assert(initial.real->nodal.x == previous.real->nodal.x && initial.real->nodal.y == previous.real->nodal.y);
    assert(session.prepared().identities.geometry == ids.geometry);
    assert(xfemm_test::compareNodalSolutions(initial, previous).passed);
    session.setGroupPose(body, {1.25, 3.5, -720.});
    assert(session.diagnostics().placement == Placement::Unchanged);
    move(combined, .8, -.6);
    assert(previous.real->nodal.x == first.real->nodal.x && previous.real->nodal.y == first.real->nodal.y);
    if (native) {
        double x, y;
        capture->nodeCoordinates(0, x, y);
        assert(x == 2. && y == 3.);
    } else {
        assert(solver->coordinateRefreshCount() == 5);
    }

    // Placement identities include signed zero. Translation must leave
    // orientation untouched and undo must restore the original bits.
    const auto fixed = session.assemblyGroup({2});
    const auto before = session.prepared().identities;
    session.setGroupPose(fixed, {0., 0., 0., -.25, .5});
    session.synchronize();
    assert(session.prepared().identities.orientation == before.orientation);
    session.setGroupPose(fixed, {1., 2., 360.});
    session.synchronize();
    assert(session.prepared().identities.geometry == before.geometry);
}

} // namespace

int main()
{
    try {
        testIndependentPhysicsAndCaches();
        testRigidPose(false);
        testRigidPose(true);
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
