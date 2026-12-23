// These checks must also run in Release machine builds.
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"
#include "NativeDofPartition.h"
#include "NativeMachineOutputs.h"
#include "fpproc.h"

#include "CBlockLabel.h"
#include "CBoundaryProp.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "CPointProp.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using namespace femm;
using namespace femm::mesh;

constexpr double Pi = 3.141592653589793238462643383279502884;

std::unique_ptr<FemmProblem> makeModel()
{
    auto problem = std::make_unique<FemmProblem>(FileType::MagneticsFile);

    auto point = std::make_unique<CMPointProp>();
    point->PointName = "fixed";
    point->A = 0;
    problem->nodeproplist.push_back(std::move(point));

    auto coil = std::make_unique<CMMaterialProp>();
    coil->BlockName = "coil";
    coil->mu_x = coil->mu_y = 1;
    coil->J = CComplex(1, 0);
    problem->blockproplist.push_back(std::move(coil));

    auto magnet = std::make_unique<CMMaterialProp>();
    magnet->BlockName = "magnet";
    magnet->mu_x = magnet->mu_y = 1;
    magnet->H_c = 1;
    problem->blockproplist.push_back(std::move(magnet));

    auto circuit = std::make_unique<CMCircuit>();
    circuit->CircName = "phase";
    circuit->CircType = 1;
    circuit->Amps = 1;
    problem->circproplist.push_back(std::move(circuit));

    auto coilLabel = std::make_unique<CMBlockLabel>();
    coilLabel->BlockType = 0;
    coilLabel->BlockTypeName = "coil";
    coilLabel->InCircuit = 0;
    coilLabel->Turns = 1;
    problem->labellist.push_back(std::move(coilLabel));

    auto magnetLabel = std::make_unique<CMBlockLabel>();
    magnetLabel->BlockType = 1;
    magnetLabel->BlockTypeName = "magnet";
    problem->labellist.push_back(std::move(magnetLabel));

    auto age = std::make_unique<CMBoundaryProp>();
    age->BdryName = "sliding-gap";
    age->BdryFormat = 6;
    problem->lineproplist.push_back(std::move(age));
    return problem;
}

/** One annular sector tile with a radial seam on each edge. */
MeshTemplate annularTemplate(double innerRadius, double outerRadius, double sectorDegrees,
                             int angularDivisions, bool airGapOnInner,
                             std::int32_t regionAttribute)
{
    MeshTemplate meshTemplate;
    SolverMesh &mesh = meshTemplate.localMesh;
    std::vector<MeshIndex> innerNodes;
    std::vector<MeshIndex> outerNodes;
    for (int j = 0; j <= angularDivisions; ++j) {
        const double angle = sectorDegrees * Pi / 180.0 * j / angularDivisions;
        innerNodes.push_back(mesh.nodes.size());
        mesh.nodes.push_back({innerRadius * std::cos(angle), innerRadius * std::sin(angle), 0});
        outerNodes.push_back(mesh.nodes.size());
        mesh.nodes.push_back({outerRadius * std::cos(angle), outerRadius * std::sin(angle), 0});
    }
    for (int j = 0; j < angularDivisions; ++j) {
        mesh.elements.push_back({{{innerNodes[j], outerNodes[j], outerNodes[j + 1]}}, regionAttribute});
        mesh.elements.push_back(
            {{{innerNodes[j], outerNodes[j + 1], innerNodes[j + 1]}}, regionAttribute});
    }
    std::set<std::pair<MeshIndex, MeshIndex>> edges;
    for (const auto &element : mesh.elements)
        for (std::size_t j = 0; j < 3; ++j)
            edges.insert(std::minmax(element.nodes[j], element.nodes[(j + 1) % 3]));
    for (const auto &edge : edges)
        mesh.edges.push_back({edge.first, edge.second, 0});

    // Pin A = 0 at one node (marker 2 selects the first point property) so the
    // pure-Neumann problem is well posed.
    mesh.nodes.front().boundaryMarker = 2;

    meshTemplate.seams.push_back({"airgap", airGapOnInner ? innerNodes : outerNodes});
    meshTemplate.seams.push_back({"left", {innerNodes.front(), outerNodes.front()}});
    meshTemplate.seams.push_back({"right", {innerNodes.back(), outerNodes.back()}});
    return meshTemplate;
}

InstancedMesh makeMachine(bool sixRotors = false)
{
    InstancedMesh instanced;
    // Independent counts, with equal sampling on the two AGE traces.
    const int rotors = sixRotors ? 6 : 2;
    const int samples = sixRotors ? 12 : 8;
    instanced.templates.push_back(annularTemplate(0.04, 0.05, 360. / rotors, samples / rotors, false, 2));
    instanced.templates.push_back(annularTemplate(0.06, 0.08, 90.0, samples / 4, true, 1));

    const auto addRing = [&](std::size_t templateIndex, std::size_t count, double angleStep) {
        const std::size_t base = instanced.instances.size();
        for (std::size_t k = 0; k < count; ++k) {
            MeshInstance instance;
            instance.templateIndex = templateIndex;
            instance.transform =
                RigidTransform2D::rotationAbout(0.0, 0.0, static_cast<double>(k) * angleStep);
            instance.seamConnections.push_back(
                {2, base + (k + 1) % count, 1, SeamOrientation::Forward});
            instanced.instances.push_back(std::move(instance));
        }
    };
    addRing(0, rotors, 360. / rotors);
    addRing(1, 4, 90.0);

    AirGapCoupling coupling;
    coupling.innerTemplate = 0;
    coupling.innerSeam = 0;
    coupling.outerTemplate = 1;
    coupling.outerSeam = 0;
    coupling.boundaryName = "sliding-gap";
    coupling.innerRadiusMetres = 0.05;
    coupling.outerRadiusMetres = 0.06;
    coupling.totalArcLengthDegrees = 360.0;
    instanced.airGapCouplings.push_back(coupling);
    return instanced;
}

bool testIndependentDomainsAndSweep()
{
    auto solver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeModel()), solver);
    session.setInstancedMesh(makeMachine());

    const auto mesh = session.ensureMesh();
    assert(mesh->airGaps.size() == 1);
    const auto &gap = mesh->airGaps.front();
    assert(gap.innerRing.size() == 8);
    assert(gap.outerRing.size() == 8);
    assert(gap.quadraturePoints.size() == 9);
    assert(session.materializationCount() == 1);

    session.solve();
    assert(solver->topologyImportCount() == 1);
    const std::size_t importedTopology = session.meshTopologyIdentity();
    const std::size_t materializations = session.materializationCount();

    const auto before = session.prepared().identities;
    // Rotor-position sweep: changing the AGE angle reuses the topology and
    // does not re-materialise or re-import the solver mesh.
    for (double angle : {15.0, 30.0, 45.0}) {
        session.setAirGapAngle(session.model().airGap("sliding-gap"), angle, 0.0);
        session.solve();
    }
    assert(solver->solveCount() == 4);
    assert(session.materializationCount() == materializations);
    assert(solver->topologyImportCount() == 1);
    assert(session.meshTopologyIdentity() == importedTopology);

    const auto angle = session.diagnostics().sync;
    assert(angle.coupling && !angle.geometry && !angle.interfaceTopology);
    assert(angle.system && angle.load && !angle.work.orderings);
    const auto after = session.prepared().identities;
    assert(before.geometry == after.geometry);
    assert(before.interfaceTopology == after.interfaceTopology);
    assert(before.coupling != after.coupling);
    assert(before.coefficients == after.coefficients);
    assert(before.system != after.system);

    // Regenerate angle-sorted ring data after moving the entire machine
    // so the declared seams stay coincident.
    const std::size_t instanceCount = session.instancedMesh()->instances.size();
    for (std::size_t i = 0; i < instanceCount; ++i) {
        RigidTransform2D moved = session.instancedMesh()->instances[i].transform;
        moved.rotationDegrees += 5.0;
        session.setInstanceTransform(i, moved);
    }
    const auto moved = session.solve().real.value().nodal;
    assert(session.materializationCount() == materializations + 1);
    assert(solver->orderingCount() == 1);
    const auto &rotated = session.prepared().identities;
    assert(rotated.geometry != after.geometry);
    assert(rotated.frames != after.frames);
    assert(rotated.layout == after.layout);
    assert(rotated.load != after.load);
    assert(rotated.interfaceData != after.interfaceData);
    assert(rotated.coupling != after.coupling);

    // Replay of the cached permutation must also map the updated ring data.
    auto reference = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession cold(ModelDefinition(makeModel()), reference);
    cold.setInstancedMesh(*session.instancedMesh());
    cold.setAirGapAngle(cold.model().airGap("sliding-gap"), 45., 0.);
    const auto expected = cold.solve().real.value().nodal;
    assert(moved.x == expected.x && moved.y == expected.y);
    assert(moved.magneticVectorPotential == expected.magneticVectorPotential);
    return true;
}

template<typename Error, typename Operation>
void rejects(Operation operation)
{
    try {
        operation();
        assert(false);
    } catch (const Error &) {}
}

void slidingCollar(bool native)
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeModel()), backend);
    session.setNativeInstanced(native);
    const auto checkOutputs = [&] {
        if (!native) return;
        const auto count = backend->nativeOutputExpansions();
        const std::string gap = "sliding-gap";
        const auto outputs = NativeMachineOutputs::evaluate(*backend, gap);
        assert(backend->nativeOutputExpansions() == count && outputs.circuits.size() == 1);
        assert(outputs.gapCopies == 1 && !outputs.antiperiodic);
        FPProc reference;
        assert(reference.OpenNativeDocument(session.model().problem(), *backend));
        double torque;
        CComplex fx, fy;
        assert(reference.gapDCTorqueIntegral(gap, torque) == FPProcError::NoError);
        assert(reference.gapDCForceIntegral(gap, fx, fy) == FPProcError::NoError);
        assert(outputs.torque == torque && outputs.fx == fx.re && outputs.fy == fy.re);
        const auto &phase = outputs.circuits.front();
        const double flux = reference.GetFluxLinkage(0).re;
        assert(std::abs(phase.linkage-flux) <= 1.e-11*(1.+std::abs(flux)));
        assert(phase.voltage == reference.GetVoltageDrop(0).re);
    };
    auto m = makeMachine(true);
    // Multiplying a derived tile pitch by the repeat count can round
    // below 360 even when both traces weld into closed rings.
    m.airGapCouplings.at(0).totalArcLengthDegrees = std::nextafter(360.,0.);
    session.setInstancedMesh(m);
    if (native) {
        session.prepareMesh();
        auto plan = ElementPartition::byInstance(*session.logicalView(), {0,0,0,0,0,0,1,1,1,1});
        backend->setNativeAssemblyPartition(std::make_shared<ElementPartition>(std::move(plan)));
        backend->setNativePartitionTracing(true);
    }
    const auto initial = session.solve();
    checkOutputs();
    const auto keys = session.prepared().identities;
    Displacement2D f;
    f.collar = Displacement2D::Collar{.04, .05, .002, -.001};
    Displacements shifts;
    for (std::size_t i = 0; i < 6; ++i) shifts[i] = f;
    session.setDisplacements(shifts);
    rejects<std::logic_error>([&] { NativeMachineOutputs::evaluate(*backend, "sliding-gap"); });
    const auto moved = session.solve();
    checkOutputs();
    const auto next = session.prepared().identities;
    assert(keys.sameOrdering(next) && keys.geometry != next.geometry &&
           keys.interfaceData == next.interfaceData && keys.interfaceTopology == next.interfaceTopology);
    assert(backend->preparationWork().orderings == 1);
    rejects<std::invalid_argument>([&] { session.acceptSolution(initial); });
    for (auto &entry : shifts) entry.second.collar->innerX = .011;
    // The rotor still clears the stator at .06 m, but crosses the band at .05 m.
    rejects<std::runtime_error>([&] { session.setDisplacements(shifts); });
    for (auto &entry : shifts) entry.second.collar->outerRadius = .053;
    rejects<std::runtime_error>([&] { session.setDisplacements(shifts); });
    rejects<std::runtime_error>([&] { session.setDisplacements({{0, f}}); });
    assert(session.acceptSolution(moved));
    if (native) {
        session.setAirGapAngle(session.model().airGap("sliding-gap"), 7.5, 0.);
        session.solve();
        checkOutputs();
        const auto &changes = backend->nativePartitionChanges();
        assert(!changes.cold && changes.interfaceChanged && !changes.movedNodes);
        for (const auto &d : changes.domains)
            assert(!d.second.schurInvalid() && !d.second.loadInvalid());
    }
}

void testGroup(bool native)
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeModel()), backend);
    session.setNativeInstanced(native);
    session.setInstancedMesh(makeMachine(true));
    const auto rotor = session.assemblyGroup({0, 1, 2, 3, 4, 5});
    const auto partial = session.assemblyGroup({0, 1, 2, 3, 4});
    rejects<std::invalid_argument>([&] { session.assemblyGroup({}); });
    rejects<std::invalid_argument>([&] { session.assemblyGroup({1, 1}); });
    rejects<std::out_of_range>([&] { session.assemblyGroup({10}); });

    using Path = AnalysisDiagnostics::Path;
    using Placement = AnalysisDiagnostics::Placement;
    const auto initial = session.solve();
    const auto first = session.diagnostics(true);
    assert(first.lastSolve == (native ? Path::Native : Path::Materialized));
    assert(first.sync.path == first.lastSolve && first.solves == 1);
    assert(first.sync.reference && first.sync.layout && first.sync.geometry);
    assert(first.sync.work.orderings == 1 && first.sync.work.imports == (native ? 0u : 1u));
    assert(first.sync.work.orderingSeconds >= 0. && first.sync.seconds >= 0. && first.solveSeconds >= 0.);
    assert(first.storedBytes && first.expandedBytes);
    if (native) {
        assert(first.storedBytes == session.logicalView()->storedByteCount());
        assert(!session.diagnostics().expandedBytes && !first.materializations);
    } else {
        assert(first.storedBytes == first.expandedBytes && !first.views);
    }
    const auto ids = session.prepared().identities;
    const auto pose = RigidTransform2D::rotationAbout(0., 0., 5.25);
    session.setGroupTransform(rotor, pose);
    assert(!backend->hasNativeSessionResult());
    rejects<std::invalid_argument>([&] { session.acceptSolution(initial); });
    const auto moved = session.solve();
    const auto changed = session.diagnostics();
    assert(changed.placement == Placement::Committed && changed.validationSeconds >= 0.);
    assert(changed.sync.geometry && changed.sync.frames && changed.sync.coupling);
    assert(!changed.sync.layout && !changed.sync.reference && !changed.sync.coefficients);
    assert(changed.sync.system && changed.sync.load && !changed.sync.work.orderings);
    assert(changed.solves == 2 && changed.lastSolve == first.lastSolve);
    assert(moved.modelRevision == initial.modelRevision + 1);
    assert(session.prepared().identities.geometry != ids.geometry);
    assert(session.prepared().identities.layout == ids.layout);
    assert(backend->orderingCount() + backend->nativeOrderingBuildCount() == 1);
    const auto values = backend->solvedSystem().solution();
    const std::vector<double> field(values.begin(), values.end());
    const auto mesh = session.mesh();
    const auto view = session.logicalView();
    const auto builds = session.viewGenerationCount() + session.materializationCount();
    // J1 poses preserve the I4 concentric AGE contract. A whole turn
    // added to the current mechanical angle must leave the trial usable.
    session.setGroupPose(rotor, {0., 0., 365.25});
    assert(session.diagnostics().placement == Placement::Unchanged);
    rejects<std::invalid_argument>([&] { session.setGroupPose(rotor, {.001, 0., 5.25}); });
    rejects<std::invalid_argument>([&] { session.setGroupPose(rotor, {0., 0., 5.25, .001, 0.}); });
    session.setGroupTransform(rotor, pose); // no-op
    session.synchronize();
    const auto reused = session.diagnostics();
    assert(reused.placement == Placement::Unchanged && reused.validationSeconds == 0.);
    assert(reused.sync.requested == Dirty::None && !reused.sync.system && !reused.sync.load);
    assert(!reused.sync.work.orderings && !reused.sync.work.imports && !reused.sync.work.coordinateRefreshes);
    rejects<std::runtime_error>([&] { session.setGroupTransform(partial, {}); });
    const auto failed = session.diagnostics();
    assert(failed.placement == Placement::Rejected && failed.validationSeconds >= 0.);
    assert(failed.storedBytes == reused.storedBytes && failed.lastSolve == first.lastSolve);
    assert(failed.solves == 2 && failed.solveSeconds == changed.solveSeconds);
    assert(failed.sync.seconds == reused.sync.seconds && failed.views == reused.views);
    rejects<std::invalid_argument>([&] { session.setGroupTransform(rotor, {0., .001}); });
    rejects<std::invalid_argument>([&] {
        session.setGroupTransform(rotor, {std::numeric_limits<double>::infinity()});
    });
    assert(session.mesh() == mesh && session.logicalView() == view);
    assert(session.viewGenerationCount() + session.materializationCount() == builds);
    assert(session.dirty() == Dirty::None);
    assert(backend->hasNativeSessionResult() == native);
    const auto after = backend->solvedSystem().solution();
    assert(!field.empty() && std::equal(field.begin(), field.end(), after.begin(), after.end()));
    for (std::size_t i = 0; i < 10; ++i)
        assert(session.instancedMesh()->instances[i].transform.rotationDegrees ==
               (i < 6 ? 60. * i + 5.25 : 90. * (i - 6)));

    AnalysisSession fresh(ModelDefinition(makeModel()), std::make_shared<FSolverAnalysisBackend>());
    fresh.setNativeInstanced(native);
    fresh.setInstancedMesh(*session.instancedMesh());
    rejects<std::invalid_argument>([&] { fresh.setGroupTransform(rotor, {}); });
    const auto expected = fresh.solve().real.value().nodal;
    const auto &actual = moved.real.value().nodal;
    assert(actual.x == expected.x && actual.y == expected.y);
    assert(actual.magneticVectorPotential == expected.magneticVectorPotential);
    assert(session.acceptSolution(moved));

    session.setInstanceTransform(0, {});
    rejects<std::logic_error>([&] { session.setGroupTransform(rotor, {}); });
    session.setInstanceTransform(0, pose);
    session.setGroupTransform(rotor, {});
    assert(!session.solveParameters().initialState);
    const auto reset = session.solve();
    assert(reset.modelRevision == moved.modelRevision + 1);
    assert(initial.real->nodal.x == reset.real->nodal.x && initial.real->nodal.y == reset.real->nodal.y);
    assert(session.prepared().identities.geometry == ids.geometry);
    session.setCircuitCurrent(session.model().circuit("phase"), 2.);
    session.synchronize();
    const auto drive = session.diagnostics().sync;
    assert(drive.load && !drive.system && !drive.geometry && !drive.coupling);
    assert(!drive.work.orderings && !drive.work.imports);

    auto uncoupled = makeMachine(true);
    uncoupled.airGapCouplings.clear();
    session.setInstancedMesh(std::move(uncoupled));
    rejects<std::invalid_argument>([&] { session.setGroupTransform(rotor, pose); });
    session.setGroupTransform(session.assemblyGroup({0, 1, 2, 3, 4, 5}), {0., .001, -.002});
    const auto offset = session.assemblyGroup({0, 1, 2, 3, 4, 5});
    session.setGroupTransform(offset, {90.});
    session.setGroupTransform(offset, {180.});
    const auto &last = session.instancedMesh()->instances[5].transform;
    assert(last.rotationDegrees == 480.);
    assert(std::abs(last.translationXMetres + .001) < 1.e-15);
    assert(std::abs(last.translationYMetres - .002) < 1.e-15);
}

void testPartitionSupport()
{
    using D = NativeDofPartition;
    using P = ElementPartition;
    InstancedMesh input;
    input.templates.emplace_back();
    input.instances.emplace_back();
    auto &mesh = input.templates.front().localMesh;
    mesh.nodes = {{0., 0.}, {1., 0.}, {0., 1.}, {-1., 0.}, {0., -1.}};
    mesh.elements = {{{{0, 1, 2}}, 1}, {{{0, 2, 3}}, 1},
                     {{{0, 3, 4}}, 1}, {{{0, 4, 1}}, 1}};
    const auto build = [&] {
        std::vector<MaterializationDiagnostic> errors;
        auto view = LogicalMeshView::build(input, errors);
        assert(view.valid());
        return view;
    };
    const auto view = build();
    // Owners 9 and 7 share only the centre vertex. One triangle is global.
    const P split(view, {{0, 1, 9}, {1, 2, 8}, {2, 3, 7}, {3, 4, P::Global}});
    const D cut(view, split, {}, {});
    assert(cut.interiorCount() == 0 && cut.reasons(0) == (D::Shared | D::GlobalElement));
    assert(cut.reasons(1) == D::GlobalElement && cut.reasons(4) == D::GlobalElement);
    assert(cut.reasons(2) == D::Shared && cut.reasons(3) == D::Shared);
    const auto whole = P::byInstance(view, {27});
    const D uncut(view, whole, {}, {});
    assert(uncut.owner(0) == 27 && uncut.interiorCount() == 5);

    // Two triangles with no common edge still share a canonical row.
    auto opposite = input;
    auto &triangles = opposite.templates.front().localMesh.elements;
    triangles = {mesh.elements[0], mesh.elements[2]};
    std::vector<MaterializationDiagnostic> errors;
    const auto corners = LogicalMeshView::build(opposite, errors);
    const D touching(corners, P(corners, {{0, 1, 3}, {1, 2, 8}}), {}, {});
    assert(touching.retainedCount() == 1 && touching.reasons(0) == D::Shared);

    mesh.nodes[1].boundaryMarker = 2; // prescribed gauge
    mesh.nodes[2].boundaryMarker = 3; // point current
    mesh.edges.push_back({3, 4, -2});
    std::vector<CMPointProp> points(2);
    points[1].J = 3.;
    std::vector<CMBoundaryProp> lines(1);
    lines[0].BdryFormat = 0;
    const auto marked = build();
    const auto plan = P::byInstance(marked, {27});
    rejects<std::invalid_argument>([&] { D stale(marked, whole, points, lines); });
    rejects<std::invalid_argument>([&] { D missing(marked, plan, {}, lines); });
    rejects<std::invalid_argument>([&] { D missing(marked, plan, points, {}); });
    const D fixed(marked, plan, points, lines);
    assert(fixed.interiorCount() == 1 && fixed.owner(0) == 27);
    assert(fixed.reasons(1) == D::Prescribed && fixed.reasons(2) == D::PointSource);
    assert(fixed.reasons(3) == D::Prescribed && fixed.reasons(4) == D::Prescribed);
    lines[0].BdryFormat = 2;
    const D mixed(marked, plan, points, lines);
    assert(mixed.owner(3) == 27 && mixed.owner(4) == 27);
    for (auto sign : {SolverMesh::Periodicity::Periodic, SolverMesh::Periodicity::Antiperiodic}) {
        mesh.periodicConstraints = {{3, 4, sign}};
        const D signedPair(build(), plan, points, lines);
        assert(signedPair.reasons(3) == D::SignedPair && signedPair.reasons(4) == D::SignedPair);
    }
    mesh.periodicConstraints.clear();
    // Deliberately disjoint sources of AGE support. Only the rings mention
    // nodes 3 and 4, and the active quadrature has a zero-weight entry.
    SolverMesh::AirGap gap;
    gap.totalArcElements = 1;
    gap.innerRing = {{3, 0., 1.}};
    gap.outerRing = {{4, 0., 1.}};
    gap.nodeIndices = {0};
    gap.quadraturePoints.resize(2);
    for (auto &q : gap.quadraturePoints) {
        q.nodes = {{1, 1, 1, 2}};
        q.weights = {{1., 1., 1., 0.}};
    }
    mesh.airGaps.push_back(gap);
    const D moving(build(), plan, points, lines);
    for (MeshIndex i = 0; i < 5; ++i)
        assert(moving.reasons(i) & D::AirGap);
}

void checkMachinePartitions(const AnalysisSession &session)
{
    const auto &view = *session.logicalView();
    std::vector<CMPointProp> points;
    std::vector<CMBoundaryProp> lines;
    for (const auto &point : session.model().problem().nodeproplist)
        points.push_back(dynamic_cast<const CMPointProp &>(*point));
    for (const auto &line : session.model().problem().lineproplist)
        lines.push_back(dynamic_cast<const CMBoundaryProp &>(*line));
    for (bool triples : {true, false}) {
        std::vector<std::size_t> owners;
        for (std::size_t i = 0; i < view.instanceCount(); ++i)
            owners.push_back(!triples || i < 6 ? i : 6 + (i - 6) / 3);
        const auto plan = ElementPartition::byInstance(view, owners);
        const NativeDofPartition dofs(view, plan, points, lines);
        assert(dofs.retainedCount() == (triples ? 3480 : 6048));
        std::size_t age = 0, fixed = 0;
        for (MeshIndex i = 0; i < view.nodeCount(); ++i) {
            age += (dofs.reasons(i) & NativeDofPartition::AirGap) != 0;
            fixed += (dofs.reasons(i) & NativeDofPartition::Prescribed) != 0;
        }
        assert(age == 1440 && fixed == 360);
        for (const auto &range : plan.ranges())
            for (auto e = range.first; e < range.end; ++e)
                for (auto n : view.elementNodes(e))
                    assert(dofs.owner(n) == range.owner || dofs.owner(n) == ElementPartition::Global);
    }
}

void testFullRingGroup(const std::string &path)
{
    auto session = AnalysisSession::fromTiledModelFile(path, std::make_shared<FSolverAnalysisBackend>());
    session->setNativeInstanced(true);
    const auto count = session->prepareMesh();
    const auto original = session->logicalView();
    assert(original->instanceCount() == 42);
    checkMachinePartitions(*session);
    const auto group = session->assemblyGroup({0, 1, 2, 3, 4, 5});
    session->setGroupPose(group, {0., 0., 5.25});
    assert(session->prepareMesh() == count);
    const auto rotated = session->logicalView();
    assert(original != rotated);
    checkMachinePartitions(*session);
    const auto incomplete = session->assemblyGroup({0, 1, 2, 3, 4});
    rejects<std::runtime_error>([&] { session->setGroupTransform(incomplete, {2.}); });
    assert(session->logicalView() == rotated);
    rejects<std::invalid_argument>([&] { session->setGroupPose(group, {0., 0., 0., .0001, 0.}); });
    assert(session->logicalView() == rotated);
    session->setGroupPose(group, {});
    const auto restored = session->logicalView();
    assert(session->viewGenerationCount() == 3 && !session->materializationCount());
    assert(restored->identities().geometry == original->identities().geometry);
    assert(rotated->identities().sameOrdering(original->identities()));

    // Apply one world rotation to each original rotor point independently
    // of the composed instance transforms. Every stator node stays fixed.
    const double c = std::cos(5.25 * Pi / 180.), s = std::sin(5.25 * Pi / 180.);
    double worst = 0.;
    std::size_t rotorNodes = 0;
    for (MeshIndex i = 0; i < original->nodeCount(); ++i) {
        double x, y, a, b;
        original->nodeCoordinates(i, x, y);
        restored->nodeCoordinates(i, a, b);
        assert(a == x && b == y);
        rotated->nodeCoordinates(i, a, b);
        if (original->nodeProvenance(i).instanceIndex < 6) {
            ++rotorNodes;
            const double error = std::hypot(a - (c*x - s*y), b - (s*x + c*y));
            assert(error < 1.e-14);
            worst = std::max(worst, error);
        } else {
            assert(a == x && b == y);
        }
    }
    assert(rotorNodes && rotorNodes < original->nodeCount());
    std::cout << "rigid pose nodes=" << original->nodeCount() << " rotor=" << rotorNodes
              << " max_error_m=" << worst << '\n';
}

} // namespace

int main(int argc, char **argv)
{
    try {
        if (argc == 2) {
            testFullRingGroup(argv[1]);
            return 0;
        }
        testPartitionSupport();
        slidingCollar(false);
        slidingCollar(true);
        testGroup(false);
        testGroup(true);
        if (!testIndependentDomainsAndSweep())
            return 1;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    std::cout << "instanced machine session smoke test passed\n";
    return 0;
}
