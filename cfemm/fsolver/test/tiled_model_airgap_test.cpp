#include "AnalysisSession.h"
#include "CAirGapElement.h"
#include "FSolverAnalysisBackend.h"
#include "NativeEquivalence.h"
#include "NativeMachineOutputs.h"
#include "NativeMatrixFieldEquivalence.h"
#include "NativeForceTorqueEquivalence.h"
#include "fpproc.h"

#include "TangleMesherBackend.h"
#include "TiledModel.h"
#include "TiledModelMesher.h"

#include "mesh/LogicalMeshView.h"
#include "mesh/SolverMeshValidator.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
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
        // Both arcs are counterclockwise about the same centre.
        {0, 2, sectorDegrees, 2.0, innerArcBoundary, false, 0},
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

int checkSectorOutputs(const femm::tiled::TiledModel &model, const InstancedMesh &mesh,
                       bool antiperiodic, bool reject = false)
{
    using namespace femm;
    auto problem = tiled::buildTileProblem(model, 0);
    problem->nodelist.clear();
    problem->linelist.clear();
    problem->arclist.clear();
    problem->labellist.clear();
    problem->pathName.clear();
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(std::move(problem)), backend);
    session.setInstancedMesh(mesh);
    session.setNativeInstanced(true);
    for (double angle : {5.25, 65.25, -0.75}) {
        session.setAirGapAngle(session.model().airGap("gap"), angle, 0.);
        session.solve();
        const auto count = backend->nativeOutputExpansions();
        const auto winding = NativeMachineOutputs::evaluate(*backend);
        if (winding.gapCopies || winding.antiperiodic || winding.circuits.size() != 1)
            return fail("unexpected circuit-only sector output");
        if (reject) {
            try {
                NativeMachineOutputs::evaluate(*backend, "gap");
                return fail("accepted a sector that cannot repeat around the ring");
            } catch (const std::invalid_argument &) {
                return 0;
            }
        }
        const auto output = NativeMachineOutputs::evaluate(*backend, "gap", false, true);
        if (backend->nativeOutputExpansions() != count || session.materializationCount() ||
            output.gapCopies != 6 || output.antiperiodic != antiperiodic ||
            output.fx || output.fy || output.circuits.size() != 1)
            return fail("incorrect native sector scope or expansion");
        FPProc reference;
        double torque;
        CComplex fx, fy;
        if (!reference.OpenNativeDocument(session.model().problem(), *backend) ||
            reference.gapDCTorqueIntegral("gap", torque) != FPProcError::NoError ||
            reference.gapDCForceIntegral("gap", fx, fy) != FPProcError::NoError ||
            torque != output.torque || fx.re != output.fx || fy.re != output.fy)
            return fail("native and expanded sector loads differ");
        for (auto &label : reference.blocklist)
            label.IsSelected = label.InCircuit >= 0;
        if (std::abs(output.windingFx-reference.BlockIntegral(11).re) > 1.e-10 ||
            std::abs(output.windingFy-reference.BlockIntegral(12).re) > 1.e-10)
            return fail("native and expanded winding forces differ");
        const auto &phase = output.circuits.front();
        if (phase.current != 1. || phase.linkage != winding.circuits.front().linkage ||
            std::abs(phase.linkage-reference.GetFluxLinkage(0).re) > 1.e-11 ||
            std::abs(phase.voltage-reference.GetVoltageDrop(0).re) > 1.e-10)
            return fail("native and expanded sector windings differ");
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

int checkIndependentExcitation(bool templateOrder = false, bool checkAllocation = false)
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
    native->setTemplateOrdering(templateOrder);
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
        // This closed ring has no periodic row unions after finalisation.
        // Check the actual matrix after both solves, independent of CPU speed.
        if (checkAllocation) {
            const auto stats = native->nativeSystem().assemblyStatistics();
            if (!stats.count || stats.reallocations)
                throw std::runtime_error("unexpected PETSc ring reallocations: " +
                                         std::to_string(stats.reallocations));
        }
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

int checkRelativeAngleInvariance()
{
    using namespace femm;
    for (const bool full : {false, true}) {
        auto model = makeTwoTileModel();
        for (auto &tile : model.tiles) {
            if (full) {
                tile.repeat.count *= 6;
                tile.repeat.closure = tiled::Closure::Closed;
            }
        }
        // Deliberately break axisymmetry in both rings. A rotation test
        // without a nonzero gap torque can pass on an uncoupled solution.
        tiled::TileLabelOverride rotor, stator;
        rotor.tile = "rotor";
        stator.tile = "stator";
        rotor.label = stator.label = "coil";
        for (const auto &tile : model.tiles) {
            auto &override = tile.name == "rotor" ? rotor : stator;
            override.turnScale.assign(tile.repeat.count, -1.);
            override.turnScale.at(tile.name == "rotor" ? 0 : 2) = 10.;
        }
        model.overrides = {rotor, stator};
        fmesher::TangleMesherBackend mesher;
        auto mesh = fmesher::meshTiledModel(model, mesher);
        if (!mesh.ok)
            return fail("relative-angle test could not mesh the two rings");
        const auto makeProblem = [&] {
            auto p = tiled::buildTileProblem(model, 0);
            p->nodelist.clear(); p->linelist.clear(); p->arclist.clear(); p->labellist.clear();
            p->Precision = 1e-10;
            return p;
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
        if (!view || view->airGaps().size() != 1 ||
            std::abs(view->airGaps().front().totalArcLengthDegrees - (full ? 360. : 60.)) > 1e-9 ||
            view->periodicConstraints().empty() != full)
            return fail("relative-angle test has the wrong ring topology");

        const auto solve = [&](double inner, double outer,
                               TrialSolution &outA, TrialSolution &outB) {
            mat.setAirGapAngle(mat.model().airGap("gap"), inner, outer);
            nat.setAirGapAngle(nat.model().airGap("gap"), inner, outer);
            xfemm_test::ForceTorqueOptions options;
            options.airGapBoundary = "gap";
            options.baseline.field.maximumRelativeResidual = 2e-3;
            options.requireNonzeroAirGapTorque = true;
            const auto result = xfemm_test::compareForceTorqueSessions(
                mat, *reference, nat, *native, options, &outA, &outB);
            if (!result.passed) throw std::runtime_error(result.message);
            return result;
        };

        // 3.7 degrees is not an integer shift on either ring. Coordinates
        // on each drawn mesh stay fixed, so their vector potential can be
        // compared after only aligning the additive gauge. Integrated
        // energy and torque do not require rotation of vector components.
        constexpr double delta = 3.7;
        TrialSolution ref0, nat0;
        const auto baseline = solve(delta, 0., ref0, nat0);
        if (std::abs(baseline.reference.airGapTorque) < 1e-6)
            return fail("relative-angle test did not generate a useful AGE torque");
        const std::array<std::pair<double, double>, 3> angles{{
            {2 * delta, delta}, {0., -delta}, {delta + 360., 0.}}};
        for (std::size_t i = 0; i < angles.size(); ++i) {
            TrialSolution ref, natTrial;
            const auto &angle = angles[i];
            const auto result = solve(angle.first, angle.second, ref, natTrial);
            xfemm_test::EquivalenceOptions options;
            options.removeGaugeOffset = true;
            // Fractional common rotation moves both rings relative to the
            // discrete AGE grid. Do not demand algebraic equality between
            // different fractional stencils. A full wrap does not change
            // the grid, and is checked against a stricter roundoff bound.
            const bool wrap = i == angles.size() - 1;
            options.absoluteTolerance = wrap ? 1e-11 : 1e-10;
            options.relativeTolerance = wrap ? 1e-9 : 1e-5;
            const auto a = xfemm_test::compareNodalSolutions(ref0, ref, options);
            const auto b = xfemm_test::compareNodalSolutions(nat0, natTrial, options);
            if (!a.passed || !b.passed)
                return fail("relative-angle nodal field changed: " + a.message + " / " + b.message);

            const auto comparable = [wrap](double expected, double actual, double rel) {
                return std::isfinite(expected) && std::isfinite(actual) &&
                       std::abs(expected - actual) <= 1e-11 +
                           (wrap ? 1e-7 : rel) * std::max(std::abs(expected), std::abs(actual));
            };
            std::cout << "relative-angle full=" << full << " inner=" << angle.first
                      << " outer=" << angle.second << " A_max_error=" << a.maxAbsoluteError
                      << " native_A_max_error=" << b.maxAbsoluteError
                      << " AGE_torque_baseline=" << baseline.reference.airGapTorque
                      << " AGE_torque_shifted=" << result.reference.airGapTorque << std::endl;
            if (!comparable(baseline.reference.airGapTorque, result.reference.airGapTorque, 0.01) ||
                !comparable(baseline.native.airGapTorque, result.native.airGapTorque, 0.01) ||
                !comparable(baseline.baseline.reference.energy, result.baseline.reference.energy, 1e-5) ||
                !comparable(baseline.baseline.native.energy, result.baseline.native.energy, 1e-5) ||
                !comparable(baseline.baseline.reference.coenergy, result.baseline.reference.coenergy, 1e-5) ||
                !comparable(baseline.baseline.native.coenergy, result.baseline.native.coenergy, 1e-5))
                return fail("relative-angle energy/coenergy or AGE torque changed");
        }
        if (nat.materializationCount() || nat.viewGenerationCount() != 1 ||
            native->nativeOrderingBuildCount() != 1 ||
            mat.materializationCount() != 1 || reference->orderingCount() != 1)
            return fail("relative-angle test rebuilt mesh or ordering");
    }
    return 0;
}

int checkTemplateCache()
{
    using namespace femm;
    auto model = makeTwoTileModel();
    fmesher::TangleMesherBackend backend;
    const auto path = "h3-" + std::to_string(
        std::chrono::steady_clock::now().time_since_epoch().count()) + ".mesh";
    auto saved = fmesher::meshTiledModelCached(model, backend, path);
    if (!saved.ok || saved.templatesLoaded)
        return fail("could not create template cache");
    struct Cleanup {
        std::string path;
        ~Cleanup() { std::remove(path.c_str()); }
    } cleanup{path};

    // Reuse the same meshes for a different sector and winding.
    for (auto &tile : model.tiles)
        tile.repeat.count /= 2;
    model.tiles[1].geometry.labels[0].turns = -3;
    auto loaded = fmesher::meshTiledModelCached(model, backend, path);
    auto fresh = fmesher::meshTiledModel(model, backend);
    if (!loaded.ok || !loaded.templatesLoaded || !fresh.ok ||
        templateTopologyIdentity(loaded.instanced) != templateTopologyIdentity(fresh.instanced) ||
        instanceLayoutIdentity(loaded.instanced) != instanceLayoutIdentity(fresh.instanced) ||
        loaded.instanced.templateLabels[1][0].Turns != -3)
        return fail("H3 changed topology or retained old physics");

    const auto solve = [&](InstancedMesh mesh) {
        auto problem = tiled::buildTileProblem(model, 0);
        problem->nodelist.clear();
        problem->linelist.clear();
        problem->arclist.clear();
        problem->labellist.clear();
        AnalysisSession session(ModelDefinition(std::move(problem)),
                                std::make_shared<FSolverAnalysisBackend>());
        session.setInstancedMesh(std::move(mesh));
        session.setNativeInstanced(true);
        return session.solve();
    };
    if (!xfemm_test::compareNodalSolutions(solve(std::move(fresh.instanced)),
                                            solve(std::move(loaded.instanced))).passed)
        return fail("H3 changed native solution");

    // A pre-upgrade file must fail on its version before the key or checksum.
    // Also reject a different writer with an otherwise identical v2 recipe.
    const auto mutate = [&](std::streamoff offset, char value, const char *reason) {
        std::fstream file(path, std::ios::in | std::ios::out | std::ios::binary);
        file.seekg(offset);
        const int original = file.get();
        file.seekp(offset);
        file.put(value).flush();
        const auto result = fmesher::meshTiledModelCached(model, backend, path);
        file.seekg(offset);
        const bool unchanged = file.get() == value;
        file.seekp(offset);
        file.put(static_cast<char>(original));
        return file && unchanged && original != value && !result.ok &&
            result.diagnostics.size() == 1 &&
            result.diagnostics.front().message.find(reason) != std::string::npos;
    };
    if (!mutate(sizeof("XFEMM-TEMPLATE ") - 1, '1', "unsupported template cache version") ||
        !mutate(sizeof("XFEMM-TEMPLATE 2\n") - 1 + 4, 'x', "template cache inputs changed"))
        return fail("incompatible template cache accepted or overwritten");

    MeshingOptions sizing;
    sizing.defaultElementSize = 1.e-4;
    if (fmesher::meshTiledModelCached(model, backend, path, sizing).ok)
        return fail("stale mesh sizing accepted");
    model.tiles[0].geometry.labels[0].maxArea *= 2;
    if (fmesher::meshTiledModelCached(model, backend, path).ok)
        return fail("stale geometry accepted");
    model.tiles[0].geometry.labels[0].maxArea /= 2;
    std::ofstream(path, std::ios::binary | std::ios::app).put('x');
    if (fmesher::meshTiledModelCached(model, backend, path).ok)
        return fail("trailing data accepted");
    for (auto header : {"XFEMM-TEMPLATE 3", "XFEMM-TEMPLATE 2"}) {
        std::ofstream(path, std::ios::binary) << header << '\n';
        if (fmesher::meshTiledModelCached(model, backend, path).ok)
            return fail("unknown or truncated cache accepted");
    }
    return 0;
}

} // namespace

int main(int argc, char **argv)
{
    if (argc == 2 && std::string(argv[1]) == "--template-cache")
        return checkTemplateCache();
    if (argc == 2 && std::string(argv[1]) == "--relative-angles") {
        try { return checkRelativeAngleInvariance(); }
        catch (const std::exception &e) { return fail(e.what()); }
    }
    if (argc == 2 && std::string(argv[1]) == "--petsc-allocation") {
        try {
            if (const int status = checkIndependentExcitation(false, true))
                return status;
            return checkIndependentExcitation(true, true);
        } catch (const std::exception &e) { return fail(e.what()); }
    }
    if (argc == 2 && std::string(argv[1]) == "--asymmetry") {
        try { return checkIndependentExcitation(); }
        catch (const std::exception &e) { return fail(e.what()); }
    }
    if (argc != 1) return fail("usage: tiled_model_airgap_test [--asymmetry|--relative-angles|--template-cache|--petsc-allocation]");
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

    if (const int status = checkSectorOutputs(model, meshed.instanced, false))
        return status;

    {
        // A valid open mesh need not tile a full circumference.
        auto partial = makeTwoTileModel();
        partial.tiles[0].repeat.count = 5;
        partial.tiles[1].repeat.count = 15;
        auto incomplete = fmesher::meshTiledModel(partial, backend);
        if (!incomplete.ok)
            return fail("could not mesh 150 degree negative control");
        if (const int status = checkSectorOutputs(partial, incomplete.instanced, false, true))
            return status;
    }

    {
        auto signedModel = makeTwoTileModel();
        signedModel.boundaryProps[0]->BdryFormat = 5;
        signedModel.boundaryProps[2]->BdryFormat = 7;
        for (auto &tile : signedModel.tiles)
            tile.repeat.closure = femm::tiled::Closure::Antiperiodic;
        auto signedMesh = fmesher::meshTiledModel(signedModel, backend);
        if (!signedMesh.ok || signedMesh.instanced.airGapCouplings.size() != 1 ||
            signedMesh.instanced.airGapCouplings.front().periodicity !=
                SolverMesh::Periodicity::Antiperiodic)
            return fail("tiled AGE lost the antiperiodic boundary sign");
        if (const int status = runPipelineChecks(signedMesh.instanced))
            return status;
        if (const int status = checkSectorOutputs(signedModel, signedMesh.instanced, true))
            return status;
        // An odd number of sign flips cannot close the circle.
        for (auto &tile : signedModel.tiles)
            tile.repeat.count *= 2;
        auto odd = fmesher::meshTiledModel(signedModel, backend);
        if (!odd.ok)
            return fail("could not mesh 120 degree negative control");
        if (const int status = checkSectorOutputs(signedModel, odd.instanced, true, true))
            return status;
    }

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
