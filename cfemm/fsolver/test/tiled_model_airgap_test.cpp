#include "AnalysisSession.h"
#include "CAirGapElement.h"
#include "FSolverAnalysisBackend.h"
#include "NativeEquivalence.h"
#include "NativeMatrixFieldEquivalence.h"
#include "NativeCircuitEnergyEquivalence.h"
#include "fpproc.h"

#include "TangleMesherBackend.h"
#include "TiledModel.h"
#include "TiledModelMesher.h"

#include "mesh/LogicalMeshView.h"
#include "mesh/SolverMeshValidator.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace {

using namespace femm::mesh;

constexpr double Pi = 3.141592653589793238462643383279502884;

int fail(const std::string &message)
{
    std::cerr << message << '\n';
    return 1;
}

femm::tiled::Tile annularTile(const std::string &name, double innerRadius,
                              double outerRadius, double sectorDegrees,
                              std::size_t count, femm::tiled::Closure closure,
                              bool airGapOnOuter)
{
    const double sector = sectorDegrees * Pi / 180.0;
    femm::tiled::Tile tile;
    tile.name = name;
    tile.repeat.count = count;
    tile.repeat.closure = closure;
    tile.seamBoundary = "seam";
    tile.airGapBoundary = "gap";
    tile.geometry.nodes = {
        {innerRadius, 0.0, -1, 0},
        {outerRadius, 0.0, -1, 0},
        {innerRadius * std::cos(sector), innerRadius * std::sin(sector), -1, 0},
        {outerRadius * std::cos(sector), outerRadius * std::sin(sector), -1, 0},
    };
    tile.geometry.segments = {{0, 1, -1, 0, false, 0}, {2, 3, -1, 0, false, 0}};
    // Boundary 1 = "outer" (non-physical), boundary 2 = "gap" (AGE).
    const int outerArcBoundary = airGapOnOuter ? 2 : 1;
    const int innerArcBoundary = airGapOnOuter ? 1 : 2;
    tile.geometry.arcs = {
        {1, 3, sectorDegrees, 2.0, outerArcBoundary, false, 0},
        {2, 0, sectorDegrees, 2.0, innerArcBoundary, false, 0},
    };
    tile.geometry.labels = {{"coil", 0.5 * (innerRadius + outerRadius),
                             0.5 * (innerRadius + outerRadius) * 0.1, 0, 0, 1, 0.0, "",
                             1e-4, 0, false}};
    return tile;
}

femm::tiled::TiledModel makeTwoTileModel()
{
    femm::tiled::TiledModel model;
    model.depth = 0.1;

    auto seam = std::make_unique<femm::CMBoundaryProp>();
    seam->BdryName = "seam";
    seam->BdryFormat = 4; // periodic
    model.boundaryProps.push_back(std::move(seam));

    auto outer = std::make_unique<femm::CMBoundaryProp>();
    outer->BdryName = "outer";
    outer->BdryFormat = 0;
    model.boundaryProps.push_back(std::move(outer));

    auto gap = std::make_unique<femm::CMBoundaryProp>();
    gap->BdryName = "gap";
    gap->BdryFormat = 6; // periodic AGE
    model.boundaryProps.push_back(std::move(gap));

    auto material = std::make_unique<femm::CMMaterialProp>();
    material->BlockName = "steel";
    material->mu_x = material->mu_y = 1000;
    model.materialProps.push_back(std::move(material));

    auto circuit = std::make_unique<femm::CMCircuit>();
    circuit->CircName = "phase";
    circuit->CircType = 1;
    circuit->Amps = 1;
    model.circuitProps.push_back(std::move(circuit));

    // Rotor pole (30 deg, air gap on its outer arc) and stator slot (10 deg,
    // air gap on its inner arc); both cover the 60-degree sector.
    model.tiles.push_back(annularTile("rotor", 0.04, 0.05, 30.0, 2,
                                      femm::tiled::Closure::Periodic, true));
    model.tiles.push_back(annularTile("stator", 0.06, 0.08, 10.0, 6,
                                      femm::tiled::Closure::Periodic, false));
    model.couplings.push_back({"rotor", "stator", "gap", 0.0, 0.0, 0.05, 0.06});
    return model;
}

// Compare the exact stencil from compact stored rings with the virtual
// 360-degree rings used by conventional meshing. Native/materialized parity
// alone would miss a bug shared by both tiled solver paths.
int checkCompactRingPositioning()
{
    for (const int format : {0, 1}) {
        const auto makeGap = [format](int copies) {
            femmsolver::CAirGapElement gap;
            gap.BdryFormat = format;
            gap.totalArcLength = 60.;
            gap.totalArcElements = 4;
            for (int copy = 0; copy < copies; ++copy) {
                for (int i = 0; i < gap.totalArcElements; ++i) {
                    femm::CQuadPoint point;
                    point.n0 = i;
                    point.w0 = copy * gap.totalArcElements + i;
                    point.w1 = format == 1 && copy % 2 ? -1. : 1.;
                    gap.innerRingTopology.push_back(point);
                    point.n0 += gap.totalArcElements;
                    gap.outerRingTopology.push_back(point);
                }
            }
            return gap;
        };
        auto compact = makeGap(1);
        auto full = makeGap(6);
        for (const double angle : {5., 15., -5., -15., 60., 65., 365., 0.}) {
            if (!compact.positionRings(angle, -2.5) ||
                !full.positionRings(angle, -2.5))
                return fail("expected rotated AGE quadrature");
            if (std::abs(compact.InnerShift - full.InnerShift) > 1e-12 ||
                std::abs(compact.OuterShift - full.OuterShift) > 1e-12 ||
                compact.InnerShift < 0. || compact.InnerShift >= 1. ||
                compact.OuterShift < 0. || compact.OuterShift >= 1.)
                return fail("compact sector loses the fractional AGE shift");
            for (std::size_t i = 0; i < compact.quadNode.size(); ++i) {
                const auto &a = compact.quadNode[i];
                const auto &b = full.quadNode[i];
                if (a.n0 != b.n0 || a.n1 != b.n1 || a.n2 != b.n2 || a.n3 != b.n3 ||
                    a.w0 != b.w0 || a.w1 != b.w1 || a.w2 != b.w2 || a.w3 != b.w3)
                    return fail("compact sector AGE stencil differs from the virtual full ring");
            }
        }
    }
    return 0;
}

int runPipelineChecks(femm::mesh::InstancedMesh &instanced)
{
    if (instanced.templates.size() != 2)
        return fail("expected two templates");
    if (instanced.instances.size() != 8)
        return fail("expected eight instances (2 rotor + 6 stator)");
    if (instanced.airGapCouplings.size() != 1)
        return fail("expected one air-gap coupling");
    if (instanced.periodicClosures.size() != 2)
        return fail("expected one periodic closure per open tile");

    const auto materialized = instanced.materialize();
    if (!materialized.succeeded()) {
        for (const auto &diagnostic : materialized.diagnostics)
            std::cerr << "  materialize: " << diagnostic.message << '\n';
        return fail("materialisation failed");
    }
    if (!validateSolverMesh(materialized.mesh).valid())
        return fail("materialised mesh is invalid");
    if (materialized.mesh.airGaps.size() != 1)
        return fail("expected one materialised AGE");
    const auto &age = materialized.mesh.airGaps.front();
    if (age.boundaryName != "gap")
        return fail("AGE has the wrong boundary name");
    if (age.innerRing.empty() || age.innerRing.size() != age.outerRing.size())
        return fail("AGE rings have incompatible cardinality");
    // The two domains are coupled, not welded: no rotor air-gap node is a
    // stator air-gap node.
    for (const auto &inner : age.innerRing)
        for (const auto &outer : age.outerRing)
            if (inner.node == outer.node)
                return fail("AGE rings share a node (domains were welded)");
    return 0;
}

/**
 * G4/G5: the native compressed assembly must reproduce the materialised AGE
 * solve, including after the AGE is repositioned without remeshing.
 */
int compareNative(femm::AnalysisSession &materialized,
                  femm::FSolverAnalysisBackend &referenceSolver,
                  femm::AnalysisSession &native,
                  femm::FSolverAnalysisBackend &nativeSolver,
                  const std::string &label)
{
    xfemm_test::MatrixFieldOptions options;
    options.nodal.absoluteTolerance = options.nodal.relativeTolerance = 1e-6;
    // The legacy PCG and PETSc preconditioners have different stopping
    // conventions: measured true K*x-b residuals at the shifted AGE angle are
    // ~3.2e-4 (legacy) and ~1.04e-3 (PETSc), and agree across both paths.
    // Retain an independent conservative bound AND a much tighter native-
    // versus-materialized residual agreement requirement.
    options.maximumRelativeResidual = 2e-3;
    options.residualAgreementTolerance = 1e-5;
    options.matrixRelativeTolerance = 1e-5;
    options.fieldRelativeTolerance = 1e-4;
    options.hRelativeTolerance = 1e-4;
    // Identical AGE coupling mesh at default and shifted angles: compare its
    // full constrained matrix and field, not redraw-vs-sliding discretizations.
    const auto result = xfemm_test::compareMatrixFieldSessions(
        materialized, referenceSolver, native, nativeSolver, options);
    if (!result.passed)
        return fail(label + ": " + result.message);
    return 0;
}

int checkIndependentExcitation()
{
    using namespace femm;
    auto model = makeTwoTileModel();
    model.tiles.clear();
    model.tiles.push_back(annularTile("rotor", 0.04, 0.05, 60., 6,
                                      tiled::Closure::Closed, true));
    model.tiles.push_back(annularTile("stator", 0.06, 0.08, 60., 6,
                                      tiled::Closure::Closed, false));
    for (auto &tile : model.tiles) {
        for (auto &arc : tile.geometry.arcs) arc.maxSegDegrees = 5.;
        for (auto &label : tile.geometry.labels) label.maxArea = 1e-3;
    }
    model.tiles.at(1).geometry.labels.at(0).circuit = -1;
    auto local = std::make_unique<CMCircuit>();
    local->CircName = "aux";
    local->CircType = 1;
    local->Amps = 0.;
    model.circuitProps.push_back(std::move(local));
    tiled::TileLabelOverride rotor, stator;
    rotor.tile = "rotor";
    rotor.label = "coil";
    rotor.turnScale = {1., -1., 1., -1., 1., -1.};
    stator.tile = "stator";
    stator.label = "coil";
    stator.circuit = {1, -1, -1, 1, -1, -1};
    stator.turnScale = {1., 1., 1., -1., 1., 1.};
    model.overrides = {rotor, stator};

    fmesher::TangleMesherBackend mesher;
    auto mesh = fmesher::meshTiledModel(model, mesher);
    if (!mesh.ok)
        return fail("asymmetric ring meshing failed");
    const auto makeProblem = [&] {
        auto problem = tiled::buildTileProblem(model, 0);
        problem->nodelist.clear();
        problem->linelist.clear();
        problem->arclist.clear();
        problem->labellist.clear();
        return problem;
    };
    auto reference = std::make_shared<FSolverAnalysisBackend>();
    auto native = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession mat(ModelDefinition(makeProblem()), reference);
    AnalysisSession nat(ModelDefinition(makeProblem()), native);
    mat.setInstancedMesh(mesh.instanced);
    nat.setInstancedMesh(std::move(mesh.instanced));
    nat.setNativeInstanced(true);
    mat.synchronize();
    nat.synchronize();
    const auto view = nat.logicalView();
    if (!view || !view->valid() || !view->periodicConstraints().empty() ||
        view->airGaps().size() != 1)
        return fail("asymmetric full ring must have an AGE and no periodic node constraints");

    // Equivalent stator elements still have independent global DOFs outside
    // the explicitly welded adjacent seams.
    const auto labelA = 6u;
    const auto labelB = 8u;
    const auto &statorMesh = nat.instancedMesh()->templates.at(1).localMesh;
    if (statorMesh.nodes.empty())
        return fail("asymmetric ring has no stator DOFs");
    for (std::size_t i = 0; i < statorMesh.nodes.size(); ++i)
        if (view->nodeFor(labelA, i) == view->nodeFor(labelB, i))
            return fail("asymmetric compact ring shares independent slot DOFs");
    if (nat.prepared().labels.at(labelA).InCircuit != 1 ||
        nat.prepared().labels.at(labelB).InCircuit != -1 ||
        nat.prepared().labels.at(9).Turns != -1)
        return fail("asymmetric compact ring has incorrect circuit/turn overrides");

    const auto solve = [&] {
        xfemm_test::MatrixFieldOptions options;
        options.maximumRelativeResidual = 2e-3;
        options.residualAgreementTolerance = 1e-5;
        TrialSolution trial;
        const auto result = xfemm_test::compareMatrixFieldSessions(
            mat, *reference, nat, *native, options, &trial);
        if (!result.passed)
            throw std::runtime_error(result.message);
        FPProc post;
        const auto &geometry = reference->solvedSolver();
        xfemm_test::prepareCircuitPostprocessor(post, mat.model().problem(),
            geometry, geometry, trial.real->nodal.magneticVectorPotential);
        std::array<CComplex, 2> samples;
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const auto &label = mat.prepared().labels.at(i == 0 ? labelA : labelB);
            CMPointVals point;
            if (!post.GetPointValues(label.x, label.y, point))
                throw std::runtime_error("asymmetric ring coil sample not found");
            samples[i] = CComplex(point.B1.re, point.B2.re);
        }
        return samples;
    };
    const auto before = solve();
    for (auto *session : {&mat, &nat})
        session->setCircuitCurrent(session->model().circuit("aux"), CComplex(4., 0.));
    const auto after = solve();
    const auto localDelta = abs(after[0] - before[0]);
    const auto witnessDelta = abs(after[1] - before[1]);
    std::cout << "asymmetric ring local_delta_B_T=" << localDelta
              << " witness_delta_B_T=" << witnessDelta << '\n';
    if (!std::isfinite(localDelta) || !std::isfinite(witnessDelta) ||
        localDelta <= 1e-5 || localDelta <= 1.2 * witnessDelta)
        return fail("independent current did not produce a measurable local field response");
    if (nat.materializationCount() || nat.viewGenerationCount() != 1 ||
        native->nativeOrderingBuildCount() != 1 ||
        mat.materializationCount() != 1 || reference->orderingCount() != 1)
        return fail("current change rebuilt asymmetric mesh or ordering");
    return 0;
}

} // namespace

int main(int argc, char **argv)
{
    if (argc == 2 && std::string(argv[1]) == "--asymmetry") {
        try { return checkIndependentExcitation(); }
        catch (const std::exception &e) { return fail(e.what()); }
    }
    if (argc != 1) return fail("usage: tiled_model_airgap_test [--asymmetry]");
    if (const int status = checkCompactRingPositioning())
        return status;
    femm::tiled::TiledModel model = makeTwoTileModel();
    fmesher::TangleMesherBackend backend;
    fmesher::TiledMeshResult meshed = fmesher::meshTiledModel(model, backend);
    if (!meshed.ok) {
        for (const auto &diagnostic : meshed.diagnostics)
            std::cerr << "  mesh: " << diagnostic.message << '\n';
        return fail("meshTiledModel failed");
    }
    if (const int status = runPipelineChecks(meshed.instanced))
        return status;

    // The session accepts the multi-tile instanced mesh, materialises it, and
    // reuses topology across AGE positions.
    std::unique_ptr<femm::FemmProblem> sessionModel = femm::tiled::buildTileProblem(model, 0);
    sessionModel->nodelist.clear();
    sessionModel->linelist.clear();
    sessionModel->arclist.clear();
    sessionModel->labellist.clear();
    sessionModel->pathName.clear();

    // Keep a copy for the session-native AGE-angle check below; the original is
    // moved into the materialised session.
    femm::mesh::InstancedMesh nativeInstanced = meshed.instanced;

    auto solver = std::make_shared<femm::FSolverAnalysisBackend>();
    femm::AnalysisSession session(femm::ModelDefinition(std::move(sessionModel)), solver);
    session.setInstancedMesh(std::move(meshed.instanced));

    // An independent native session exercises the full native solve path,
    // rather than reconfiguring the materialized solver after a reference run.
    std::unique_ptr<femm::FemmProblem> nativeModel = femm::tiled::buildTileProblem(model, 0);
    nativeModel->nodelist.clear();
    nativeModel->linelist.clear();
    nativeModel->arclist.clear();
    nativeModel->labellist.clear();
    nativeModel->pathName.clear();
    auto nativeSolver = std::make_shared<femm::FSolverAnalysisBackend>();
    femm::AnalysisSession nativeSession(femm::ModelDefinition(std::move(nativeModel)),
                                        nativeSolver);
    nativeSession.setInstancedMesh(std::move(nativeInstanced));
    nativeSession.setNativeInstanced(true);

    session.synchronize();
    const auto mesh = session.mesh();
    if (!mesh || mesh->airGaps.size() != 1)
        return fail("session did not materialise the coupled AGE");
    if (session.prepared().labels.size() != 8)
        return fail("session did not build one label set per instance");
    const std::size_t materializations = session.materializationCount();

    if (const int status = compareNative(session, *solver, nativeSession, *nativeSolver, "native-default"))
        return status;
    if (nativeSolver->nativeOrderingBuildCount() != 1)
        return fail("native ordering was not built exactly once");

    // A relative rotor position updates AGE coupling without remeshing either
    // stored template or rebuilding native adjacency/order.
    session.setAirGapAngle(session.model().airGap("gap"), 15.0, 0.0);
    nativeSession.setAirGapAngle(nativeSession.model().airGap("gap"), 15.0, 0.0);
    if (const int status = compareNative(session, *solver, nativeSession, *nativeSolver, "native-angle"))
        return status;
    if (session.materializationCount() != materializations)
        return fail("changing the AGE angle rematerialised the mesh");
    if (nativeSolver->nativeOrderingBuildCount() != 1)
        return fail("AGE angle change rebuilt the native ordering");
    if (nativeSession.viewGenerationCount() != 1)
        return fail("AGE angle change rebuilt the native view");

    for (double angle : {15.0, 30.0}) {
        session.setAirGapAngle(session.model().airGap("gap"), angle, 0.0);
        session.ensureMesh();
    }
    if (session.materializationCount() != materializations)
        return fail("changing the AGE angle rematerialised the mesh");

    std::cout << "tiled model air-gap coupling tests passed\n";
    return 0;
}
