#include "AnalysisSession.h"
#include "linsolve/backend_factory.h"
#include "fpproc.h"
#include <chrono>
#include "FSolverAnalysisBackend.h"
#include "NativeEquivalence.h"
#include "NativeTangentCheck.h"
#include "TraceArchive.h"
#include "NativeMachineOutputs.h"
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
#include <cholmod.h>
#endif
#include <sstream>
#include "NativeMatrixFieldEquivalence.h"

#include "CBlockLabel.h"
#include "CBoundaryProp.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "CPointProp.h"
#include "mesh/LogicalMeshView.h"
#include "mesh/ElementPartition.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace femm;
using namespace femm::mesh;

constexpr double Pi = 3.141592653589793238462643383279502884;

#define REQUIRE(condition)                                                          \
    do {                                                                            \
        if (!(condition)) {                                                         \
            std::cerr << __FILE__ << ':' << __LINE__ << ": " << #condition << '\n'; \
            return false;                                                           \
        }                                                                           \
    } while (false)

std::unique_ptr<FemmProblem> makeProblem()
{
    auto problem = std::make_unique<FemmProblem>(FileType::MagneticsFile);

    auto point = std::make_unique<CMPointProp>();
    point->PointName = "fixed";
    point->A = 0;
    point->J = 0;
    problem->nodeproplist.push_back(std::move(point));

    auto material = std::make_unique<CMMaterialProp>();
    material->BlockName = "steel";
    material->mu_x = material->mu_y = 1000;
    material->H_c = 0;
    material->Cduct = 0;
    material->LamType = 0;
    material->LamFill = 1;
    problem->blockproplist.push_back(std::move(material));

    auto circuit = std::make_unique<CMCircuit>();
    circuit->CircName = "phase";
    circuit->CircType = 1;
    circuit->Amps = 1;
    problem->circproplist.push_back(std::move(circuit));

    auto label = std::make_unique<CMBlockLabel>();
    label->BlockType = 0;
    label->BlockTypeName = "steel";
    label->InCircuit = 0;
    label->Turns = 1;
    problem->labellist.push_back(std::move(label));
    return problem;
}

MeshTemplate makeWedgeTemplate(double innerRadius, double outerRadius, double angleDegrees)
{
    const double radians = angleDegrees * Pi / 180.0;
    const double cosine = std::cos(radians);
    const double sine = std::sin(radians);
    SolverMesh mesh;
    // Node 0 carries point marker 2, which pins A = 0 and fixes the gauge.
    mesh.nodes = {
        {innerRadius, 0.0, 2},
        {outerRadius, 0.0, 0},
        {innerRadius * cosine, innerRadius * sine, 0},
        {outerRadius * cosine, outerRadius * sine, 0},
    };
    mesh.elements.push_back({{{0, 1, 3}}, 1});
    mesh.elements.push_back({{{0, 3, 2}}, 1});
    mesh.edges = {{0, 1, 0}, {1, 3, 0}, {2, 3, 0}, {0, 2, 0}, {0, 3, 0}};
    MeshTemplate meshTemplate;
    meshTemplate.localMesh = mesh;
    meshTemplate.seams = {{"left", {0, 1}}, {"right", {2, 3}}};
    return meshTemplate;
}

InstancedMesh makeRing(std::size_t count)
{
    const double angleStep = 360.0 / static_cast<double>(count);
    InstancedMesh instanced;
    instanced.templates.push_back(makeWedgeTemplate(1.0, 2.0, angleStep));
    for (std::size_t k = 0; k < count; ++k) {
        MeshInstance instance;
        instance.templateIndex = 0;
        instance.transform.rotationDegrees = static_cast<double>(k) * angleStep;
        SeamConnection connection;
        connection.seam = 1;
        connection.otherInstance = (k + 1) % count;
        connection.otherSeam = 0;
        instance.seamConnections.push_back(connection);
        instanced.instances.push_back(instance);
    }
    return instanced;
}

// G3/G5: the independent native and materialized session pipelines must
// reproduce the same physical field, regardless of their solver node ordering.
bool compareRingOrdering(bool templateOrder)
{
    auto referenceSolver = std::make_shared<FSolverAnalysisBackend>();
    auto nativeSolver = std::make_shared<FSolverAnalysisBackend>();
    nativeSolver->setTemplateOrdering(templateOrder);
    AnalysisSession reference(ModelDefinition(makeProblem()), referenceSolver);
    AnalysisSession native(ModelDefinition(makeProblem()), nativeSolver);
    auto instanced = makeRing(6);
    reference.setInstancedMesh(instanced);
    native.setInstancedMesh(std::move(instanced));
    native.setNativeInstanced(true);

    xfemm_test::EquivalenceOptions options;
    options.absoluteTolerance = options.relativeTolerance = 1e-7;
    xfemm_test::MatrixFieldOptions diagnostics;
    diagnostics.nodal = options;
    diagnostics.maximumRelativeResidual = 1e-4;
    const auto comparison = xfemm_test::compareMatrixFieldSessions(
        reference, *referenceSolver, native, *nativeSolver, diagnostics);
    if (!comparison.passed)
        std::cerr << "linear ring G5.2: " << comparison.message << '\n';
    REQUIRE(comparison.passed);
    REQUIRE(referenceSolver->solveCount() == 1);
    REQUIRE(nativeSolver->nativeSolveCount() == 1);
    REQUIRE(referenceSolver->topologyImportCount() == 1);
    return true;
}

bool testRingEquivalence() { return compareRingOrdering(false); }

std::unique_ptr<FemmProblem> makeNonlinearProblem()
{
    auto problem = makeProblem();
    auto *material = dynamic_cast<CMMaterialProp *>(problem->blockproplist[0].get());
    material->Bdata = {0.0, 0.5, 1.0, 1.5, 2.0};
    material->Hdata = {0.0, 100.0, 500.0, 2000.0, 10000.0};
    material->BHpoints = 5;
    auto *circuit = dynamic_cast<CMCircuit *>(problem->circproplist[0].get());
    circuit->Amps = 50;
    return problem;
}

bool testCircuitOptions()
{
    auto ring = makeRing(12);
    ring.templates[0].localMesh.nodes[2].boundaryMarker = 2;
    // Independent slot followed by a reversed coil, a doubled coil and
    // an inactive coil. Keep the other slots on the main phase.
    for (int i = 0; i < 4; ++i) {
        InstanceRegionOverride change;
        change.sourceBlockLabel = 0;
        if (i == 0) change.circuit = 1;
        else change.currentScale = i == 1 ? -1. : i == 2 ? 2. : 0.;
        ring.instances[i].regionOverrides.push_back(change);
    }
    const auto model = [] {
        auto problem = makeNonlinearProblem();
        dynamic_cast<CMMaterialProp &>(*problem->blockproplist[0]).Cduct = 58.;
        auto slot = std::make_unique<CMCircuit>();
        slot->CircName = "slot";
        slot->CircType = 1;
        problem->circproplist.push_back(std::move(slot));
        return problem;
    };
    auto flat = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference(ModelDefinition(model()), flat);
    reference.setInstancedMesh(ring);
    for (bool reflected : {false, true}) {
        auto placed = ring;
        if (reflected)
            for (auto &instance : placed.instances) {
                instance.transform.reflectY = true;
                instance.transform.rotationDegrees *= -1.;
            }
        for (int mode = 0; mode <= 4; ++mode) {
            if (mode == 4 && default_backend_kind() != BackendKind::Petsc) continue;
            auto solver = std::make_shared<FSolverAnalysisBackend>();
            solver->setNativeStiffnessCache(mode == 1 || mode >= 3);
            solver->setNativeVolumeBatching(mode >= 2);
            solver->setTemplateOrdering(mode >= 3);
            solver->setNativeMultigrid(mode == 4);
            AnalysisSession session(ModelDefinition(model()), solver);
            session.setInstancedMesh(placed);
            session.setNativeInstanced(true);
            session.setNativeWarmStart(true);
            bool first = true;
            for (double drive : {0., 7., -3.}) {
                for (auto *s : {&reference, &session}) {
                    s->setCircuitCurrent(s->model().circuit("slot"), drive);
                    s->solve();
                }
                const auto count = solver->nativeOutputExpansions();
                const auto outputs = NativeMachineOutputs::evaluate(*solver, {}, true);
                REQUIRE(solver->nativeOutputExpansions() == count);
                REQUIRE(outputs.circuits.size() == 2 && outputs.peakSteel > 0.);
                try {
                    NativeMachineOutputs::evaluate(*solver, "missing");
                    REQUIRE(false);
                } catch (const std::invalid_argument &) {}
                FPProc expected, actual;
                REQUIRE(expected.OpenDocument(reference.model().problem(), flat->solvedSolver(),
                                              flat->solvedSystem()));
                REQUIRE(actual.OpenNativeDocument(session.model().problem(), *solver));
                REQUIRE(actual.circproplist.size() == 2);
                REQUIRE(actual.blocklist.at(0).InCircuit == 1);
                REQUIRE(actual.blocklist.at(1).Turns == -1);
                REQUIRE(actual.blocklist.at(2).Turns == 2);
                REQUIRE(actual.blocklist.at(3).Turns == 0);
                for (int k = 0; k < 2; ++k) {
                    REQUIRE(actual.circproplist[k].Amps == (k ? drive : 50.));
                    REQUIRE(solver->nativeOutputExpansions() == count + 1);
                    const auto &c = outputs.circuits[k];
                    REQUIRE(c.name == actual.circproplist[k].CircName);
                    REQUIRE(c.current == actual.circproplist[k].Amps.re);
                    REQUIRE(abs(c.linkage - actual.GetFluxLinkage(k)) < 1.e-10);
                    REQUIRE(abs(c.voltage - actual.GetVoltageDrop(k)) < 1.e-10);
                    const auto flux = expected.GetFluxLinkage(k);
                    REQUIRE(abs(flux) > 1.e-12);
                    REQUIRE(abs(actual.GetFluxLinkage(k) - flux) < 1.e-6 * abs(flux));
                    if (k == 0) REQUIRE(abs(expected.GetVoltageDrop(k)) > 1.e-12);
                    REQUIRE(abs(actual.GetVoltageDrop(k) - expected.GetVoltageDrop(k)) < 1.e-12);
                }
                REQUIRE(solver->nativeSolveReport().first.seedUsed == !first);
                REQUIRE(session.materializationCount() == 0);
                REQUIRE(session.viewGenerationCount() == 1);
                first = false;
            }
        }
    }
    // Millimetre depth, a stranded wire with nonzero local linkage,
    // and the parallel case outside the scalar query's supported scope.
    for (bool series : {true, false}) {
        auto problem = makeProblem();
        problem->LengthUnits = LengthMillimeters;
        problem->Depth = 40.;
        auto &wire = dynamic_cast<CMMaterialProp &>(*problem->blockproplist[0]);
        wire.Cduct = 58.;
        wire.LamType = series ? 3 : 0;
        wire.WireD = 1.;
        wire.NStrands = 1;
        dynamic_cast<CMBlockLabel &>(*problem->labellist[0]).Turns = series ? -20 : 1;
        dynamic_cast<CMCircuit &>(*problem->circproplist[0]).CircType = series ? 1 : 0;
        auto solver = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession session(ModelDefinition(std::move(problem)), solver);
        session.setInstancedMesh(makeRing(6));
        session.setNativeInstanced(true);
        session.solve();
        if (!series) {
            try {
                NativeMachineOutputs::evaluate(*solver);
                REQUIRE(false);
            } catch (const std::invalid_argument &) {}
            REQUIRE(!solver->nativeOutputExpansions());
            continue;
        }
        const auto c = NativeMachineOutputs::evaluate(*solver).circuits.at(0);
        FPProc post;
        REQUIRE(post.OpenNativeDocument(session.model().problem(), *solver));
        REQUIRE(post.blocklist.at(0).o.im != 0. && c.voltage != 0.);
        REQUIRE(abs(c.voltage - post.GetVoltageDrop(0)) < 1.e-10);
        REQUIRE(abs(c.linkage - post.GetFluxLinkage(0)) < 1.e-10);
    }
    return true;
}

bool testH5Reflection()
{
    using Clock = std::chrono::steady_clock;
    auto ring = makeRing(8);
    auto mirror = ring;
    for (auto &instance : mirror.instances) {
        instance.transform.reflectY = true;
        instance.transform.rotationDegrees *= -1.;
    }
    REQUIRE(templateTopologyIdentity(ring) == templateTopologyIdentity(mirror));
    REQUIRE(instanceLayoutIdentity(ring) != instanceLayoutIdentity(mirror));
    REQUIRE(mirror.materialize().succeeded());
    const auto problem = [] {
        auto model = makeProblem();
        dynamic_cast<CMMaterialProp &>(*model->blockproplist[0]).H_c = 30.;
        dynamic_cast<CMBlockLabel &>(*model->labellist[0]).MagDir = 23.;
        return model;
    };
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(problem()), backend);
    session.setNativeInstanced(true);
    session.setInstancedMesh(ring);
    const auto original = session.solve();
    session.setInstancedMesh(mirror);
    session.synchronize();
    const auto start = Clock::now();
    const auto mirrored = session.solve();
    const auto split = Clock::now();
    const auto &a = original.real->nodal;
    const auto &b = mirrored.real->nodal;
    REQUIRE(a.x.size() == b.x.size());
    double scale = 0., error = 0.;
    for (std::size_t i = 0; i < a.x.size(); ++i) {
        REQUIRE(std::abs(a.x[i] - b.x[i]) < 1.e-12);
        REQUIRE(std::abs(a.y[i] + b.y[i]) < 1.e-12);
        scale = std::max(scale, std::abs(a.magneticVectorPotential[i]));
        error = std::max(error, std::abs(a.magneticVectorPotential[i] - b.magneticVectorPotential[i]));
    }
    REQUIRE(scale > 0. && error < 1.e-6 * scale);
    REQUIRE(session.prepared().labels[0].MagDir == 157.);
    REQUIRE(session.prepared().labels[0].Turns == 1);
    backend->setNativeStiffnessCache(true);
    backend->setNativeVolumeBatching(true);
    const auto before = Clock::now();
    const auto optimized = session.solve();
    const auto end = Clock::now();
    REQUIRE(backend->nativeSolveReport().first.stiffnessReuses == 14);
    REQUIRE(xfemm_test::compareNodalSolutions(mirrored, optimized).passed);
    AnalysisSession flat(ModelDefinition(problem()), std::make_shared<FSolverAnalysisBackend>());
    flat.setInstancedMesh(mirror);
    REQUIRE(xfemm_test::compareNodalSolutions(mirrored, flat.solve()).passed);
    std::cout << "H5 native_s=" << std::chrono::duration<double>(split - start).count()
              << " optimized_s=" << std::chrono::duration<double>(end - before).count()
              << " relative_error=" << error / scale << '\n';
    return true;
}

bool testH4TensorRotation()
{
    using Clock = std::chrono::steady_clock;
    const auto problem = [] {
        auto model = makeProblem();
        auto &steel = dynamic_cast<CMMaterialProp &>(*model->blockproplist[0]);
        steel.mu_x = 10.;
        steel.mu_y = 100.;
        return model;
    };
    std::vector<double> unrotated;
    for (double angle : {0., 37., 90.}) {
        auto ring = makeRing(8);
        for (auto &instance : ring.instances)
            instance.transform.rotationDegrees += angle;
        auto reference = std::make_shared<FSolverAnalysisBackend>();
        auto native = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession a(ModelDefinition(problem()), reference);
        AnalysisSession b(ModelDefinition(problem()), native);
        a.setInstancedMesh(ring);
        b.setInstancedMesh(ring);
        b.setNativeInstanced(true);
        b.solve(); // Exclude initial ordering and backend startup from both timings.
        const auto start = Clock::now();
        const auto trial = b.solve();
        const auto split = Clock::now();
        REQUIRE(xfemm_test::compareNodalSolutions(a.solve(), trial).passed);
        const auto &potential = trial.real->nodal.magneticVectorPotential;
        REQUIRE(!potential.empty());
        if (unrotated.empty())
            unrotated = potential;
        double scale = 0., error = 0.;
        for (std::size_t i = 0; i < potential.size(); ++i) {
            scale = std::max(scale, std::abs(unrotated.at(i)));
            error = std::max(error, std::abs(unrotated[i] - potential[i]));
        }
        REQUIRE(scale > 0. && error < 1e-6 * scale);

        FPProc post;
        REQUIRE(post.OpenNativeDocument(b.model().problem(), *native));
        for (std::size_t i = 0; i < post.meshelem.size(); ++i) {
            const auto &element = post.meshelem[i];
            const double phi = (angle + element.lbl * 45.) * Pi / 180.;
            const double c = std::cos(phi), s = std::sin(phi);
            // Apply B along the first principal axis. H must be parallel.
            double hx, hy;
            post.GetH(c, s, hx, hy, i);
            REQUIRE(std::abs(hx * (4.e-6 * Pi) - c) < 1e-10);
            REQUIRE(std::abs(hy * (4.e-6 * Pi) - s) < 1e-10);
            CMPointVals values;
            REQUIRE(post.GetPointValues(element.ctr.re, element.ctr.im, i, values));
            REQUIRE(std::abs(values.mu12.re + 90. * c * s) < 1e-9);
            const double density = 0.5 * (values.H1.re * values.B1.re + values.H2.re * values.B2.re);
            REQUIRE(std::abs(density - values.E) < 1.e-10 * (1. + std::abs(density)));
        }
        native->setNativeStiffnessCache(true);
        native->setNativeVolumeBatching(true);
        const auto before = Clock::now();
        const auto optimized = b.solve();
        const auto after = Clock::now();
        REQUIRE(xfemm_test::compareNodalSolutions(trial, optimized).passed);
        REQUIRE(native->nativeSolveReport().first.stiffnessEntries == 0);
        std::cout << "H4 angle=" << angle << " native_s="
                  << std::chrono::duration<double>(split - start).count()
                  << " batched_s=" << std::chrono::duration<double>(after - before).count()
                  << " relative_error=" << error / scale << '\n';
    }
    auto nonlinear = makeNonlinearProblem();
    dynamic_cast<CMMaterialProp &>(*nonlinear->blockproplist[0]).LamType = 1;
    AnalysisSession unsupported(ModelDefinition(std::move(nonlinear)),
                                std::make_shared<FSolverAnalysisBackend>());
    unsupported.setInstancedMesh(makeRing(8));
    unsupported.setNativeInstanced(true);
    try {
        unsupported.synchronize();
        REQUIRE(false);
    } catch (const std::invalid_argument &error) {
        REQUIRE(std::string(error.what()).find("tensor rotation") != std::string::npos);
    }
    return true;
}

bool compareOptimizedAssembly(bool batch, bool cache)
{
    enum Case { Linear, Nonlinear, Displaced, Laminated, TwoTemplates, Mixed, Magnets };
    for (auto scenario : {Linear, Nonlinear, Displaced, Laminated, TwoTemplates, Mixed, Magnets}) {
        auto baseline = std::make_shared<FSolverAnalysisBackend>();
        auto cached = std::make_shared<FSolverAnalysisBackend>();
        cached->setNativeStiffnessCache(cache);
        cached->setNativeVolumeBatching(batch);
        baseline->setStaticAssemblyCapture(true);
        cached->setStaticAssemblyCapture(true);
        const auto problem = [scenario]() {
            auto model = (scenario == Nonlinear || scenario == Mixed)
                ? makeNonlinearProblem() : makeProblem();
            if (scenario == Mixed) {
                auto air = std::make_unique<CMMaterialProp>();
                air->BlockName = "air";
                air->mu_x = air->mu_y = 1.;
                model->blockproplist.push_back(std::move(air));
                auto label = std::make_unique<CMBlockLabel>();
                label->BlockType = 1;
                label->BlockTypeName = "air";
                label->InCircuit = -1;
                model->labellist.push_back(std::move(label));
            }
            if (scenario == Laminated) {
                auto &material = dynamic_cast<CMMaterialProp &>(*model->blockproplist[0]);
                material.LamType = 1;
                material.LamFill = 0.9;
            }
            if (scenario == Magnets) {
                dynamic_cast<CMMaterialProp &>(*model->blockproplist[0]).H_c = 100.;
                dynamic_cast<CMBlockLabel &>(*model->labellist[0]).InCircuit = -1;
            }
            return model;
        };
        AnalysisSession a(ModelDefinition(problem()), baseline);
        AnalysisSession b(ModelDefinition(problem()), cached);
        auto ring = makeRing(12);
        if (scenario == Mixed)
            ring.templates[0].localMesh.elements[1].regionAttribute = 2;
        // Within the weld tolerance, but large enough to change stiffness.
        if (scenario == Displaced)
            ring.instances[5].transform.rotationDegrees += 1e-6;
        if (scenario == TwoTemplates) {
            ring.templates.push_back(makeWedgeTemplate(1., 2., 30.));
            ring.instances[4].templateIndex = 1;
        }
        for (std::size_t i = 0; i < ring.instances.size(); ++i) {
            InstanceRegionOverride source;
            if (scenario == Magnets)
                source.magnetisationRotationDegrees =
                    (i % 2 ? 45. : 90.) - ring.instances[i].transform.rotationDegrees;
            else
                // With the full inner rim pinned, alternating every single
                // sector would cancel the load on every free outer node.
                source.currentScale = (i / 2) % 2 ? -1. : 1.;
            ring.instances[i].regionOverrides.push_back(source);
        }
        a.setInstancedMesh(ring);
        b.setInstancedMesh(ring);
        a.setNativeInstanced(true);
        b.setNativeInstanced(true);
        const auto reference = a.solve();
        const auto result = b.solve();
        REQUIRE(xfemm_test::compareNodalSolutions(reference, result).passed);
        REQUIRE(baseline->nativeSolveReport().first.stiffnessEntries == 0);
        const auto &report = cached->nativeSolveReport().first;
        REQUIRE(baseline->nativeSolveReport().first.volumeBatches == 0);
        REQUIRE(report.volumeBatches == (batch ? (scenario == Magnets ? 2 : scenario == Mixed ? 13 : 12) : 0));
        const std::size_t entries = !cache || scenario == Laminated ? 0 : scenario == TwoTemplates ? 4 : 2;
        REQUIRE(report.stiffnessEntries == entries);
        REQUIRE(report.assemblies > 0);
        if (scenario == Nonlinear || scenario == Mixed)
            REQUIRE(report.assemblies > 1);
        const auto expected = entries ? 24 * report.assemblies - entries : 0;
        if (cache && scenario == Displaced)
            REQUIRE(report.stiffnessReuses > 0 && report.stiffnessReuses < expected);
        else
            REQUIRE(report.stiffnessReuses == expected);
        REQUIRE(b.materializationCount() == 0);
        const auto &left = baseline->staticAssemblySnapshot();
        const auto &right = cached->staticAssemblySnapshot();
        REQUIRE(!left.rhs.empty() && left.rhs.size() == right.rhs.size());
        REQUIRE(!left.upperTriangle.empty() && left.upperTriangle.size() == right.upperTriangle.size());
        const auto close = [](double x, double y) {
            return std::abs(x - y) <= 1e-12 + 1e-9 * std::max(std::abs(x), std::abs(y));
        };
        for (std::size_t i = 0; i < left.rhs.size(); ++i)
            REQUIRE(close(left.rhs[i], right.rhs[i]));
        for (std::size_t i = 0; i < left.upperTriangle.size(); ++i) {
            const auto &x = left.upperTriangle[i];
            const auto &y = right.upperTriangle[i];
            REQUIRE(x.row == y.row && x.column == y.column && close(x.value, y.value));
        }
    }
    return true;
}

// G3/G5: the native Newton iteration reproduces the materialized solution.
bool testNonlinearEquivalence()
{
    auto referenceSolver = std::make_shared<FSolverAnalysisBackend>();
    auto nativeSolver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference(ModelDefinition(makeNonlinearProblem()), referenceSolver);
    AnalysisSession native(ModelDefinition(makeNonlinearProblem()), nativeSolver);
    auto instanced = makeRing(6);
    reference.setInstancedMesh(instanced);
    native.setInstancedMesh(std::move(instanced));
    native.setNativeInstanced(true);

    xfemm_test::EquivalenceOptions options;
    options.absoluteTolerance = options.relativeTolerance = 1e-4;
    xfemm_test::MatrixFieldOptions diagnostics;
    diagnostics.nodal = options;
    diagnostics.matrixRelativeTolerance = 1e-3;
    diagnostics.rhsRelativeTolerance = 1e-3;
    diagnostics.maximumRelativeResidual = 1e-2;
    diagnostics.fieldRelativeTolerance = 1e-4;
    diagnostics.hRelativeTolerance = 1e-3;
    const auto comparison = xfemm_test::compareMatrixFieldSessions(
        reference, *referenceSolver, native, *nativeSolver, diagnostics);
    if (!comparison.passed)
        std::cerr << "nonlinear ring G5.2: " << comparison.message << '\n';
    REQUIRE(comparison.passed);
    REQUIRE(referenceSolver->solveCount() == 1);
    REQUIRE(nativeSolver->nativeSolveCount() == 1);
    return true;
}

/** Two triangles with ordinary PBC, independent of an air-gap coupling.
 * This checks the constrained matrix and RHS for both sign conventions.
 */
InstancedMesh makePeriodicSquare(bool antiperiodic)
{
    SolverMesh mesh;
    mesh.nodes = {{0., 0., 2}, {1., 0., 0}, {1., 1., 0}, {0., 1., 0}};
    mesh.elements = {{{{0, 1, 2}}, 1}, {{{0, 2, 3}}, 1}};
    mesh.edges = {{0, 1, 0}, {1, 2, 0}, {2, 3, 0}, {3, 0, 0}, {0, 2, 0}};
    mesh.periodicConstraints.push_back({
        1, 3, antiperiodic ? SolverMesh::Periodicity::Antiperiodic
                          : SolverMesh::Periodicity::Periodic
    });
    MeshTemplate square;
    square.localMesh = std::move(mesh);
    InstancedMesh instanced;
    instanced.templates.push_back(std::move(square));
    instanced.instances.push_back({});
    return instanced;
}

// Translated copies give exactly equal operators. A distinct material
// record on the third occurrence lets us perturb one tile in isolation.
bool testNumericReuse()
{
    const auto problem = [] {
        auto p = makeProblem();
        p->Precision = 1.e-12;
        auto &first = dynamic_cast<CMMaterialProp &>(*p->blockproplist.front());
        first.H_c = 10.;
        auto second = std::make_unique<CMMaterialProp>(first);
        second->BlockName = "other";
        p->blockproplist.push_back(std::move(second));
        auto boundary = std::make_unique<CMBoundaryProp>();
        boundary->BdryFormat = 2;
        boundary->c0 = 20.;
        p->lineproplist.push_back(std::move(boundary));
        return p;
    };
    auto mesh = makePeriodicSquare(false);
    auto &square = mesh.templates.front().localMesh;
    square.periodicConstraints.clear();
    square.nodes[3].boundaryMarker = 2;
    mesh.templates.push_back(mesh.templates.front());
    CMBlockLabel label;
    label.BlockType = 1;
    label.BlockTypeName = "other";
    label.InCircuit = 0;
    label.Turns = 1;
    mesh.templateLabels = {{}, {label}};
    mesh.instances.resize(3);
    mesh.instances[1].transform.translationXMetres = 2.;
    mesh.instances[2].transform.translationXMetres = 4.;
    mesh.instances[2].templateIndex = 1;
    InstanceRegionOverride reversed;
    reversed.currentScale = -1.;
    mesh.instances[1].regionOverrides.push_back(reversed);

    auto direct = std::make_shared<FSolverAnalysisBackend>();
    auto cached = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession a(ModelDefinition(problem()), direct);
    AnalysisSession b(ModelDefinition(problem()), cached);
    const auto install = [&]() {
        for (auto *session : {&a, &b}) {
            session->setNativeInstanced(true);
            session->setInstancedMesh(mesh);
            session->prepareMesh();
        }
        auto plan = std::make_shared<ElementPartition>(
            ElementPartition::byInstance(*b.logicalView(), {0, 1, 2}));
        direct->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors);
        cached->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors, true);
    };
    install();
    const auto compare = [&](std::size_t builds, std::size_t shared) {
        const auto x = a.solve(), y = b.solve();
        REQUIRE(xfemm_test::compareNodalSolutions(x, y).passed);
        const auto &z = cached->nativeSolveReport().first.retained;
        REQUIRE(z.recovered && z.fullResidual < 1.e-8);
        const auto &r = z.reuse;
        REQUIRE(r.loadBuilds == 3 && r.schurBuilds == builds && r.schurHits == 3 - builds);
        REQUIRE(r.withinSolveHits == shared);
        REQUIRE(direct->nativeSolveReport().first.retained.reuse.schurBuilds == 3);
        return true;
    };
    REQUIRE(compare(1, 2));
    for (auto *session : {&a, &b})
        session->setCircuitCurrent(CircuitId{0}, -3.);
    REQUIRE(compare(0, 2));
    for (auto *session : {&a, &b}) {
        InstanceRegionOverride source;
        source.magnetisationRotationDegrees = 37.;
        session->addInstanceRegionOverride(0, source);
    }
    REQUIRE(compare(0, 2));
    for (auto *session : {&a, &b})
        session->setMaterialProperty(MaterialId{1}, MaterialProperty::RelativePermeabilityX, 20.);
    REQUIRE(compare(1, 1));
    REQUIRE(compare(0, 1));

    // The third square has a distinct material. Move its actual nodes by
    // exactly representable amounts, then strain every square differently.
    // Unlike a rotated AGE, this exercises cache hits on changed geometry.
    using Source = NativeReuseStatistics::Source;
    Displacement2D translation;
    translation.dx[0] = .125;
    translation.dy[0] = .25;
    for (auto *session : {&a, &b})
        session->setDisplacements({{2, translation}});
    REQUIRE(compare(0, 1));
    const auto &hit = cached->nativeSolveReport().first.retained.reuse.decisions.at(2);
    REQUIRE(hit.factor == Source::SameOwner && hit.schur == Source::SameOwner);
    Displacements stretch;
    for (std::size_t i = 0; i < 3; ++i)
        stretch[i].dx[1] = .125*(i+1);
    for (auto *session : {&a, &b})
        session->setDisplacements(stretch);
    REQUIRE(compare(3, 0));
    REQUIRE(cached->nativeSolveReport().first.retained.reuse.factorBuilds == 3);
    for (auto *session : {&a, &b})
        session->setDisplacements({});
    REQUIRE(compare(2, 1)); // only the preceding generation is eligible
    for (auto *session : {&a, &b})
        session->setMaterialProperty(MaterialId{1}, MaterialProperty::RelativePermeabilityX, 1000.);
    REQUIRE(compare(0, 2));
    REQUIRE(cached->nativeOrderingBuildCount() == 1);

    // An edge-marker edit changes reference identity. The old partition
    // must fail before either cache can be used. Reinstall to start cold.
    mesh.templates[1].localMesh.edges[1].boundaryMarker = -2;
    b.setInstancedMesh(mesh);
    try {
        b.solve();
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    install();
    REQUIRE(compare(2, 1));
    REQUIRE(compare(0, 1));
    return true;
}

bool testWeldedReuse()
{
    const auto problem = [] {
        auto p = makeProblem();
        p->Precision = 1.e-12;
        dynamic_cast<CMMaterialProp &>(*p->blockproplist[0]).mu_x = 20.;
        return p;
    };
    auto ring = makeRing(8);
    auto direct = std::make_shared<FSolverAnalysisBackend>();
    auto cached = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession a(ModelDefinition(problem()), direct);
    AnalysisSession b(ModelDefinition(problem()), cached);
    for (auto *session : {&a, &b}) {
        session->setNativeInstanced(true);
        session->setInstancedMesh(ring);
        session->prepareMesh();
    }
    auto plan = std::make_shared<ElementPartition>(ElementPartition::byInstance(
        *b.logicalView(), {0, 0, 0, 0, 1, 1, 1, 1}));
    direct->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors);
    cached->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors, true);
    cached->setNativePartitionTracing(true);
    const auto compare = [&](std::size_t misses) {
        const auto x = a.solve(), y = b.solve();
        REQUIRE(xfemm_test::compareNodalSolutions(x, y).passed);
        const auto &r = cached->nativeSolveReport().first.retained.reuse;
        const auto &changes = cached->nativePartitionChanges();
        std::size_t factors = 0, schurs = 0;
        for (const auto &d : changes.domains) {
            factors += d.second.factorInvalid();
            schurs += d.second.schurInvalid();
            REQUIRE(changes.cold || !d.second.interiorPattern);
        }
        REQUIRE(factors == r.factorBuilds && schurs == r.schurBuilds);
        REQUIRE(r.schurBuilds == misses && r.schurHits == 2 - misses);
        REQUIRE(r.factorBuilds == misses && r.factorHits == 2 - misses);
        return true;
    };
    REQUIRE(compare(2));
    REQUIRE(compare(0));
    // All corners of occurrence 7 are represented by earlier occurrences.
    // A small rotation within the weld tolerance changes only its tensor.
    std::vector<double> x, y, movedX, movedY;
    b.logicalView()->allNodeCoordinates(x, y);
    auto frame = ring.instances[7].transform;
    frame.rotationDegrees += 1.e-6;
    for (auto *session : {&a, &b})
        session->setInstanceTransform(7, frame);
    REQUIRE(compare(1));
    b.logicalView()->allNodeCoordinates(movedX, movedY);
    const auto &tensor = cached->nativePartitionChanges();
    REQUIRE(!tensor.movedNodes && !tensor.domains.at(0).ii && tensor.domains.at(1).ii);
    REQUIRE(x == movedX && y == movedY);
    REQUIRE(compare(0));

    // Moving a canonical weld representative inside the other domain
    // changes its assembled geometry without changing ownership.
    auto shifted = ring.instances[1].transform;
    shifted.translationYMetres = 1.e-7;
    for (auto *session : {&a, &b})
        session->setInstanceTransform(1, shifted);
    REQUIRE(compare(1));
    b.logicalView()->allNodeCoordinates(movedX, movedY);
    const auto &geometry = cached->nativePartitionChanges();
    REQUIRE(geometry.movedNodes && geometry.domains.at(0).ii && !geometry.domains.at(1).ii);
    REQUIRE(y != movedY);
    REQUIRE(compare(0));
    REQUIRE(cached->nativeOrderingBuildCount() == 1);
    return true;
}

bool retainedMatches(const FSolverAnalysisBackend &backend)
{
    const auto &report = backend.nativeSolveReport().first;
    const auto &result = report.retained;
    const auto &x = backend.solvedSystem().solution();
    REQUIRE(result.fullRows.size() == report.retainedDofs && report.retainedDofs);
    REQUIRE(result.values.size() == report.retainedDofs && result.residual < 1.e-5);
    REQUIRE(result.upperEntries && x.size() >= report.retainedDofs);
    for (std::size_t i = 0; i < result.values.size(); ++i) {
        const double ref = x[result.fullRows[i]];
        REQUIRE(std::abs(result.values[i] - ref) <= 1.e-7 * (1. + std::abs(ref)));
    }
    return true;
}

// An open 180 degree sector with a signed cut. Each group of three
// wedges has private outer nodes. A source on just one side breaks symmetry.
bool testRetainedSector()
{
    for (bool anti : {false, true}) {
        auto sector = makeRing(12);
        sector.instances.resize(6);
        sector.instances.back().seamConnections.clear();
        sector.periodicClosures.push_back({5, 1, 0, 0});
        if (anti)
            sector.periodicClosures[0].periodicity = SolverMesh::Periodicity::Antiperiodic;
        sector.templates[0].localMesh.nodes[2].boundaryMarker = 2;
        auto source = sector.templates[0];
        source.localMesh.nodes[1].boundaryMarker = 3;
        sector.templates.push_back(source);
        sector.instances[0].templateIndex = 1;
        auto model = makeProblem();
        auto point = std::make_unique<CMPointProp>();
        point->PointName = "cut";
        point->J = .7;
        model->nodeproplist.push_back(std::move(point));
        model->Precision = 1.e-12;
        auto backend = std::make_shared<FSolverAnalysisBackend>();
        backend->setTemplateOrdering(true);
        AnalysisSession session(ModelDefinition(std::move(model)), backend);
        session.setInstancedMesh(sector);
        session.setNativeInstanced(true);
        session.prepareMesh();
        auto plan = std::make_shared<ElementPartition>(ElementPartition::byInstance(
            *session.logicalView(), {4, 4, 4, 8, 8, 8}));
        backend->setNativeAssemblyPartition(plan, {}, true);
        session.solve();
        REQUIRE(retainedMatches(*backend));
        const auto &report = backend->nativeSolveReport().first;
        REQUIRE(report.iiEntries && report.ibEntries && report.retainedDofs == 10);
        REQUIRE(backend->solvedSystem().dimension() == 14);
        REQUIRE(!report.retained.recovered);
        const auto full = backend->solvedSystem().solution();
        const std::vector<double> expected(full.begin(), full.end());
        for (auto policy : {NativeRecovery::KeepFactors, NativeRecovery::Refactor, NativeRecovery::Implicit}) {
            backend->setNativeAssemblyPartition(plan, {}, true, policy);
            session.solve();
            REQUIRE(retainedMatches(*backend));
            const auto &z = backend->nativeSolveReport().first.retained;
            REQUIRE(z.recovered && z.fullResidual < 1.e-9 && z.interiorResidual < 1.e-10);
            const auto x = backend->solvedSystem().solution();
            for (std::size_t i = 0; i < expected.size(); ++i)
                REQUIRE(std::abs(x[i] - expected[i]) < 1.e-8);
        }
        // Ordinary linear solves do not seed unless both switches are on.
        backend->setNativeAssemblyPartition(nullptr);
        session.setNativeWarmStart(true);
        session.solve();
        session.solve();
        REQUIRE(!backend->nativeSolveReport().first.seedUsed);
        backend->setNativeLinearQualification(true);
        for (auto policy : {NativeRecovery::None, NativeRecovery::KeepFactors, NativeRecovery::Implicit}) {
            if (policy != NativeRecovery::None)
                backend->setNativeAssemblyPartition(plan, {}, true, policy, true);
            const auto cold = session.solve();
            REQUIRE(!backend->nativeSolveReport().first.seedUsed);
            const auto warm = session.solve();
            const auto &attempt = backend->nativeSolveReport();
            REQUIRE(attempt.first.seedUsed && attempt.first.linearResidual < 1.e-9);
            REQUIRE(attempt.coldRetry.status == NativeStaticSolveReport::Status::NotRun);
            REQUIRE(attempt.first.linearIterations == 0);
            REQUIRE(xfemm_test::compareNodalSolutions(cold, warm).passed);
            session.setCircuitCurrent(session.model().circuit("phase"), -3.);
            const auto changed = session.solve();
            REQUIRE(attempt.first.seedUsed && attempt.first.linearIterations > 0);
            REQUIRE(attempt.coldRetry.status == NativeStaticSolveReport::Status::NotRun);
            session.setInitialState(nullptr);
            const auto fresh = session.solve();
            REQUIRE(!attempt.first.seedUsed);
            REQUIRE(xfemm_test::compareNodalSolutions(changed, fresh).passed);
            session.setCircuitCurrent(session.model().circuit("phase"), 1.);
        }
        backend->setNativeLinearQualification(false);
        try {
            backend->setNativeAssemblyPartition(plan, {}, false, NativeRecovery::Refactor);
            REQUIRE(false);
        } catch (const std::invalid_argument &) {}
        backend->setNativeAssemblyPartition(nullptr);
        session.solve();
        REQUIRE(backend->nativeSolveReport().first.retained.values.empty());
    }
    return true;
}

// Compare against independent materialised assembly under both signed
// constraints. Include a mixed edge term, a point current and a fixed value
// so omitted or double-scattered loads cannot hide behind a zero solution.
bool testElementContributions(bool partitioned)
{
    const auto problem = [partitioned] {
        auto model = makeProblem();
        if (partitioned)
            dynamic_cast<CMPointProp &>(*model->nodeproplist[0]).A = .0001;
        auto mixed = std::make_unique<CMBoundaryProp>();
        mixed->BdryFormat = 2;
        mixed->c0 = 20.;
        mixed->c1 = 3.;
        model->lineproplist.push_back(std::move(mixed));
        auto point = std::make_unique<CMPointProp>();
        point->PointName = "source";
        point->J = .3;
        model->nodeproplist.push_back(std::move(point));
        return model;
    };
    for (bool anti : {false, true}) {
        auto input = makePeriodicSquare(anti);
        auto &square = input.templates.front().localMesh;
        square.edges[1].boundaryMarker = -2;
        square.nodes[2].boundaryMarker = 3;
        for (bool cache : {false, true}) {
            for (bool batch : {false, true}) {
                auto flat = std::make_shared<FSolverAnalysisBackend>();
                auto compressed = std::make_shared<FSolverAnalysisBackend>();
                compressed->setTemplateOrdering(true);
                compressed->setNativeStiffnessCache(cache);
                compressed->setNativeVolumeBatching(batch);
                AnalysisSession oracle(ModelDefinition(problem()), flat);
                AnalysisSession candidate(ModelDefinition(problem()), compressed);
                oracle.setInstancedMesh(input);
                candidate.setInstancedMesh(input);
                candidate.setNativeInstanced(true);
                if (partitioned) {
                    candidate.prepareMesh();
                    compressed->setNativeAssemblyPartition(std::make_shared<ElementPartition>(
                        *candidate.logicalView(), std::vector<ElementPartition::Range>{
                            {0, 1, 42}, {1, 2, ElementPartition::Global}}), {}, true,
                        NativeRecovery::Refactor);
                }
                const auto comparison = xfemm_test::compareMatrixFieldSessions(
                    oracle, *flat, candidate, *compressed);
                if (!comparison.passed)
                    std::cerr << comparison.message << '\n';
                REQUIRE(comparison.passed && comparison.comparedElements == 2);
                REQUIRE(comparison.referenceBScale > 0.);
                const auto &report = compressed->nativeSolveReport().first;
                REQUIRE(report.stiffnessEntries == (cache ? 2u : 0u));
                REQUIRE(report.volumeBatches == (batch ? 1u : 0u));
                REQUIRE(report.domains == (partitioned ? 1u : 0u));
                REQUIRE(report.globalElements == (partitioned ? 1u : 0u));
                REQUIRE(!report.iiEntries && !report.ibEntries);
                REQUIRE(report.bbEntries == (partitioned ? 6u : 0u));
                if (partitioned)
                    REQUIRE(retainedMatches(*compressed));
                REQUIRE(candidate.materializationCount() == 0);
            }
        }
    }
    return true;
}

// Two incident tiles mark the same outer node. All other loads vanish.
// A local source inserted once per tile would double the measured RHS.
bool testWeldedBlockLoad()
{
    const auto model = [] {
        auto p = makeProblem();
        dynamic_cast<CMCircuit &>(*p->circproplist[0]).Amps = 0.;
        auto source = std::make_unique<CMPointProp>();
        source->PointName = "weld";
        source->J = 3.;
        p->nodeproplist.push_back(std::move(source));
        return p;
    };
    auto input = makeRing(6);
    input.templates.push_back(makeWedgeTemplate(1., 2., 60.));
    input.templates.push_back(makeWedgeTemplate(1., 2., 60.));
    input.instances[0].templateIndex = 1;
    input.instances[5].templateIndex = 2;
    input.templates[1].localMesh.nodes[1].boundaryMarker = 3;
    input.templates[2].localMesh.nodes[3].boundaryMarker = 3;
    auto flat = std::make_shared<FSolverAnalysisBackend>();
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession oracle(ModelDefinition(model()), flat);
    AnalysisSession local(ModelDefinition(model()), backend);
    oracle.setInstancedMesh(input);
    local.setNativeInstanced(true);
    local.setInstancedMesh(input);
    local.prepareMesh();
    auto plan = std::make_shared<ElementPartition>(ElementPartition::byInstance(
        *local.logicalView(), {3, 3, ElementPartition::Global, 7, 7, 7}));
    backend->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors, true);
    const auto comparison = xfemm_test::compareMatrixFieldSessions(oracle, *flat, local, *backend);
    if (!comparison.passed)
        std::cerr << comparison.message << '\n';
    REQUIRE(comparison.passed && comparison.comparedElements == 12);
    const auto &rhs = backend->staticAssemblySnapshot().rhs;
    REQUIRE(std::abs(std::accumulate(rhs.begin(), rhs.end(), 0.) - .03) < 1.e-14);
    const auto &report = backend->nativeSolveReport().first;
    REQUIRE(report.domains == 2 && report.retainedDofs == 9);
    REQUIRE(report.retained.recovered);
    REQUIRE(retainedMatches(*backend));
    REQUIRE(report.localElements == 10 && report.globalElements == 2);
    REQUIRE(report.iiEntries && report.ibEntries && report.bbEntries);
    REQUIRE(local.materializationCount() == 0);

    local.solve();
    REQUIRE(backend->nativeSolveReport().first.retained.reuse.schurHits == 2);
    backend->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::Implicit, true);
    const auto implicit = xfemm_test::compareMatrixFieldSessions(oracle, *flat, local, *backend);
    REQUIRE(implicit.passed && implicit.comparedElements == 12);
    REQUIRE(retainedMatches(*backend));
    local.solve();
    const auto &z = backend->nativeSolveReport().first.retained;
    REQUIRE(z.reuse.factorHits == 2 && !z.reuse.schurBytes && z.implicit.localSolves);
    backend->setNativeMultigrid(true);
    try {
        local.solve();
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    backend->setNativeMultigrid(false);
    backend->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors, true);
    // A stale plan, nonlinear physics or expanded path must fail explicitly.
    input.instances.back().seamConnections.clear();
    local.setInstancedMesh(input);
    try {
        local.solve();
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    try {
        backend->solvedSystem();
        REQUIRE(false);
    } catch (const std::logic_error &) {}
    flat->setNativeAssemblyPartition(plan);
    try {
        oracle.solve();
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    auto nonlinear = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession steel(ModelDefinition(makeNonlinearProblem()), nonlinear);
    steel.setNativeInstanced(true);
    steel.setInstancedMesh(makeRing(6));
    steel.prepareMesh();
    nonlinear->setNativeAssemblyPartition(std::make_shared<ElementPartition>(
        ElementPartition::byInstance(*steel.logicalView(), {0, 1, 2, 3, 4, 5})), {},
        true, NativeRecovery::KeepFactors);
    try {
        steel.solve();
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    REQUIRE(nonlinear->nativeSolveCount() == 0);
    return true;
}

bool testOrdinaryPeriodicEquivalence(bool antiperiodic)
{
    auto referenceSolver = std::make_shared<FSolverAnalysisBackend>();
    auto nativeSolver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference(ModelDefinition(makeProblem()), referenceSolver);
    AnalysisSession native(ModelDefinition(makeProblem()), nativeSolver);
    const auto instanced = makePeriodicSquare(antiperiodic);
    reference.setInstancedMesh(instanced);
    native.setInstancedMesh(instanced);
    native.setNativeInstanced(true);
    xfemm_test::MatrixFieldOptions options;
    options.nodal.absoluteTolerance = options.nodal.relativeTolerance = 1e-7;
    options.maximumRelativeResidual = 1e-4;
    const auto comparison = xfemm_test::compareMatrixFieldSessions(
        reference, *referenceSolver, native, *nativeSolver, options);
    if (!comparison.passed)
        std::cerr << (antiperiodic ? "antiperiodic" : "periodic")
                  << " PBC G5.2: " << comparison.message << '\n';
    REQUIRE(comparison.passed);
    REQUIRE(reference.mesh()->periodicConstraints.size() == 1);
    REQUIRE(native.logicalView()->periodicConstraints().size() == 1);
    REQUIRE(comparison.matrix.numericNonzeros > 0);
    return true;
}

bool testPeriodicEquivalence()
{
    return testOrdinaryPeriodicEquivalence(false);
}

bool testAntiperiodicEquivalence()
{
    return testOrdinaryPeriodicEquivalence(true);
}

// G3/E: a session-native solve must not materialize, and physics changes must
// reuse topology-derived ordering until the instance layout changes.
bool testSessionNativeMode()
{
    auto referenceSolver = std::make_shared<FSolverAnalysisBackend>();
    auto nativeSolver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference(ModelDefinition(makeProblem()), referenceSolver);
    AnalysisSession native(ModelDefinition(makeProblem()), nativeSolver);
    auto instanced = makeRing(6);
    reference.setInstancedMesh(instanced);
    native.setInstancedMesh(std::move(instanced));
    native.setNativeInstanced(true);

    const auto comparison = xfemm_test::compareSessionSolutions(reference, native);
    if (!comparison.passed)
        std::cerr << "native-session: " << comparison.message << '\n';
    REQUIRE(comparison.passed);
    REQUIRE(referenceSolver->topologyImportCount() == 1);
    REQUIRE(nativeSolver->nativeSolveCount() == 1);
    REQUIRE(native.materializationCount() == 0);
    REQUIRE(native.viewGenerationCount() == 1);
    REQUIRE(nativeSolver->nativeOrderingBuildCount() == 1);

    native.setCircuitCurrent(native.model().circuit("phase"), CComplex(2, 0));
    native.solve();
    REQUIRE(native.viewGenerationCount() == 1);
    REQUIRE(nativeSolver->nativeOrderingBuildCount() == 1);
    for (std::size_t i = 0; i < native.instancedMesh()->instances.size(); ++i) {
        RigidTransform2D moved = native.instancedMesh()->instances[i].transform;
        moved.translationXMetres += 0.01;
        native.setInstanceTransform(i, moved);
    }
    native.solve();
    REQUIRE(native.viewGenerationCount() == 2);
    REQUIRE(nativeSolver->nativeOrderingBuildCount() == 1);
    return true;
}

// I2: a moved magnet samples its direction in world coordinates. Both
// adapters must agree with a fresh solve, even after preparing before solve.
bool testGeometryRefresh(bool native)
{
    const auto problem = [] {
        auto p = makeProblem();
        static_cast<CMMaterialProp &>(*p->blockproplist[0]).H_c = 10.;
        static_cast<CMBlockLabel &>(*p->labellist[0]).MagDirFctn = "theta";
        return p;
    };
    auto mesh = makePeriodicSquare(false);
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    backend->setNativeStiffnessCache(true);
    backend->setNativeVolumeBatching(true);
    AnalysisSession session(ModelDefinition(problem()), backend);
    session.setInstancedMesh(mesh);
    session.setNativeInstanced(native);
    const auto trial = session.solve();
    const auto originalView = session.logicalView();
    const auto base = session.prepared().identities;
    auto moved = mesh.instances[0].transform;
    moved.translationXMetres = 2.;
    session.setInstanceTransform(0, moved);
    try {
        session.acceptSolution(trial);
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    try {
        backend->solvedSystem();
        REQUIRE(false);
    } catch (const std::logic_error &) {}

    try {
        NativeMachineOutputs::evaluate(*backend);
        REQUIRE(false);
    } catch (const std::logic_error &) {}
    session.prepareMesh();
    const auto result = session.solve();
    const auto work = session.diagnostics().sync.work;
    REQUIRE(work.coordinateRefreshes == (native ? 0u : 1u));
    REQUIRE(!work.imports && !work.orderings);
    const auto translated = session.prepared().identities;
    REQUIRE(translated.geometry != base.geometry);
    REQUIRE(translated.reference == base.reference);
    REQUIRE(translated.frames == base.frames);
    REQUIRE(translated.coefficients == base.coefficients);
    REQUIRE(translated.system != base.system);
    REQUIRE(translated.load != base.load);
    try {
        session.acceptSolution(trial);
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    mesh.instances[0].transform = moved;
    auto freshBackend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession fresh(ModelDefinition(problem()), freshBackend);
    fresh.setInstancedMesh(mesh);
    const auto expected = fresh.solve();
    REQUIRE(xfemm_test::compareNodalSolutions(expected, result).passed);
    REQUIRE(result.real->nodal.magneticVectorPotential != trial.real->nodal.magneticVectorPotential);
    REQUIRE(backend->orderingCount() + backend->nativeOrderingBuildCount() == 1);
    if (native) {
        const auto expanded = backend->expandNativePostprocessingGeometry();
        for (std::size_t i = 0; i < expanded->meshnode.size(); ++i)
            REQUIRE(expanded->meshnode[i].x == result.real->nodal.x[i] * 100.);
        REQUIRE(session.materializationCount() == 0);
    } else {
        REQUIRE(backend->topologyImportCount() == 1);
    }

    const auto checkCoordinates = [&](const TrialSolution &solution) {
        FPProc post;
        if (native)
            REQUIRE(post.OpenNativeDocument(session.model().problem(), *backend));
        else
            REQUIRE(post.OpenDocument(session.model().problem(), backend->solvedSolver(),
                                      backend->solvedSystem()));
        const auto &field = solution.real.value().nodal;
        REQUIRE(post.meshnode.size() == field.x.size());
        const auto scale = post.LengthConv[post.LengthUnits];
        for (std::size_t i = 0; i < field.x.size(); ++i) {
            REQUIRE(std::abs(post.meshnode[i].x * scale - field.x[i]) < 1.e-12);
            REQUIRE(std::abs(post.meshnode[i].y * scale - field.y[i]) < 1.e-12);
        }
        return true;
    };
    REQUIRE(checkCoordinates(result));
    const auto movedView = session.logicalView();
    session.setInstanceTransform(0, {});
    const auto reset = session.solve();
    REQUIRE(session.prepared().identities.geometry == base.geometry);
    REQUIRE(xfemm_test::compareNodalSolutions(trial, reset).passed);
    REQUIRE(checkCoordinates(reset));
    if (native) {
        for (const auto &v : {originalView, movedView, session.logicalView()}) {
            const auto &coordinates = v->coordinates();
            std::vector<double> x, y;
            coordinates.allNodeCoordinates(x, y);
            const auto expectedMesh = v == movedView ? mesh.materialize()
                                                     : makePeriodicSquare(false).materialize();
            REQUIRE(expectedMesh.succeeded());
            for (std::size_t i = 0; i < x.size(); ++i) {
                double a, b;
                coordinates.nodeCoordinates(i, a, b);
                REQUIRE(a == x[i] && b == y[i]);
                REQUIRE(a == expectedMesh.mesh.nodes[i].x && b == expectedMesh.mesh.nodes[i].y);
            }
        }
    }

    // Change area at fixed connectivity. A fresh import must see the same
    // circuit normalization and centroid-dependent source as the reused path.
    mesh.templates[0].localMesh.nodes[2].y = 1.5;
    session.setInstancedMesh(mesh);
    AnalysisSession resized(ModelDefinition(problem()), std::make_shared<FSolverAnalysisBackend>());
    resized.setInstancedMesh(mesh);
    REQUIRE(xfemm_test::compareNodalSolutions(resized.solve(), session.solve()).passed);
    REQUIRE(backend->orderingCount() + backend->nativeOrderingBuildCount() == 1);
    return true;
}

bool testWeldAndClosure(bool native)
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    backend->setTemplateOrdering(true);
    AnalysisSession session(ModelDefinition(makeProblem()), backend);
    session.setNativeInstanced(native);
    auto ring = makeRing(6);
    session.setInstancedMesh(ring);
    session.synchronize();
    const auto welded = session.prepared().identities;
    ring.instances.back().seamConnections.clear();
    session.setInstancedMesh(ring);
    session.synchronize();
    const auto open = session.prepared().identities;
    REQUIRE(open.reference == welded.reference);
    REQUIRE(open.layout != welded.layout);
    REQUIRE(backend->orderingCount() + backend->nativeOrderingBuildCount() == 2);
    ring.periodicClosures.push_back({5, 1, 0, 0});
    session.setInstancedMesh(ring);
    session.synchronize();
    const auto update = session.diagnostics().sync;
    REQUIRE(update.interfaceTopology && update.coupling && !update.layout);
    REQUIRE(!update.work.orderings && update.work.imports == (native ? 0u : 1u));
    const auto closed = session.prepared().identities;
    REQUIRE(closed.layout == open.layout);
    REQUIRE(closed.interfaceTopology != open.interfaceTopology);
    ring.periodicClosures[0].periodicity = SolverMesh::Periodicity::Antiperiodic;
    session.setInstancedMesh(ring);
    session.synchronize();
    const auto signedClosure = session.prepared().identities;
    REQUIRE(signedClosure.layout == closed.layout);
    REQUIRE(signedClosure.geometry == closed.geometry);
    REQUIRE(signedClosure.interfaceTopology != closed.interfaceTopology);
    REQUIRE(signedClosure.system != closed.system);
    REQUIRE(backend->orderingCount() + backend->nativeOrderingBuildCount() == 2);
    const auto &links = native ? session.logicalView()->periodicConstraints()
                               : session.mesh()->periodicConstraints;
    REQUIRE(links.size() == 2);
    REQUIRE(links.front().periodicity == SolverMesh::Periodicity::Antiperiodic);
    // Both sides of this 360-degree cut have coincident coordinates.
    // Compare in the same deterministic solver order to distinguish them.
    auto coldBackend = std::make_shared<FSolverAnalysisBackend>();
    coldBackend->setTemplateOrdering(true);
    AnalysisSession fresh(ModelDefinition(makeProblem()), coldBackend);
    fresh.setNativeInstanced(native);
    fresh.setInstancedMesh(ring);
    const auto expected = fresh.solve().real.value().nodal;
    const auto actual = session.solve().real.value().nodal;
    REQUIRE(actual.x == expected.x && actual.y == expected.y);
    REQUIRE(actual.magneticVectorPotential == expected.magneticVectorPotential);
    return true;
}

bool testRejectedMove()
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeProblem()), backend);
    session.setNativeInstanced(true);
    session.setInstancedMesh(makeRing(6));
    const auto trial = session.solve();
    const auto view = session.logicalView();
    auto bad = session.instancedMesh()->instances.front().transform;
    bad.translationYMetres += .01; // tears a welded seam
    session.setInstanceTransform(0, bad);
    REQUIRE(!backend->hasNativeSessionResult());
    try {
        session.synchronize();
        REQUIRE(false);
    } catch (const std::runtime_error &) {}
    REQUIRE(session.logicalView() == view);
    auto broken = *session.instancedMesh();
    broken.instances[0].seamConnections.front().otherInstance = 99;
    try {
        session.setInstancedMesh(std::move(broken));
        REQUIRE(false);
    } catch (const std::runtime_error &) {}
    REQUIRE(session.logicalView() == view);
    REQUIRE(session.instancedMesh()->instances.front().transform.translationYMetres == 0.);
    REQUIRE(backend->hasNativeSessionResult());
    REQUIRE(session.acceptSolution(trial));
    return true;
}

InstancedMesh makeDrivenWedges()
{
    auto mesh = makeRing(12);
    mesh.templates[0] = makeWedgeTemplate(.001, .002, 30.);
    mesh.templates[0].localMesh.nodes[2].boundaryMarker = 2;
    for (std::size_t i = 0; i < 12; ++i) {
        InstanceRegionOverride drive;
        drive.sourceBlockLabel = 0;
        drive.currentScale = i == 4 ? 1. : 0.;
        mesh.instances[i].regionOverrides.push_back(drive);
    }
    return mesh;
}

bool testOccurrenceTangents()
{
    const auto mesh = makeDrivenWedges();
    auto solver = std::make_shared<FSolverAnalysisBackend>();
    solver->setTemplateOrdering(true);
    solver->setNativeVolumeBatching(true);
    solver->setNativeStiffnessCache(true);
    AnalysisSession session(ModelDefinition(makeNonlinearProblem()), solver);
    session.setInstancedMesh(mesh);
    session.setNativeInstanced(true);
    session.prepareMesh();
    const auto view = session.logicalView();
    auto plan = std::make_shared<ElementPartition>(ElementPartition::byInstance(
        *view, {0,0,0, 1,1,1, 2,2,2, 3,3,3}));
    // Reverse the drive change in the same session. The last solve must
    // reproduce the first one even after crossing the knee of the B-H law.
    std::vector<double> first;
    double saturated[6] = {};
    for (int pass = 0; pass < 3; ++pass) {
        const double current = pass == 1 ? 20. : 1.;
        std::vector<int> counts(view->elementCount());
        std::vector<double> B(counts.size()), mu(counts.size());
        double worst = 0., stale = 0., shared = 0.;
        solver->setNativeNewtonPartition(plan, true, [&](const NativeTangentSample &s) {
            const auto p = view->elementProvenance(s.element);
            // One turn on wedge 4. The two triangle areas are in ratio
            // 2:1 and each corner receives a third of its triangle load.
            const double source = p.instanceIndex == 4 ? current*.01*(p.localElement ? 1. : 2.)/9. : 0.;
            const auto &law = session.prepared().materials.at(0);
            const auto check = xfemm_test::checkTangent(*view, s, law, source);
            if (++counts.at(s.element) != s.iteration)
                throw std::runtime_error("missing or replayed nonlinear evaluation");
            B[s.element] = check.fluxDensity;
            mu[s.element] = check.incrementalMu;
            worst = std::max({worst, check.matrixError, check.muError, check.loadError});
            if (p.instanceIndex == 4 && p.localElement == 0) {
                if (pass == 1) {
                    std::copy_n(s.upper, 6, saturated);
                    // Same template triangle, different occurrence at this
                    // exact iterate. Replaying its neighbour must be detectable.
                    const NativeTangentSample wrong{s.iteration, view->elementFor(3, 0), s.field,
                        s.permutation, s.relativeMu, s.upper, s.rhs};
                    shared = xfemm_test::checkTangent(*view, wrong, law).matrixError;
                }
                if (pass == 2) {
                    // Negative control: substitute the previous high-load
                    // tangent while keeping this iterate and its load.
                    const NativeTangentSample wrong{s.iteration, s.element, s.field,
                        s.permutation, s.relativeMu, saturated, s.rhs};
                    stale = xfemm_test::checkTangent(*view, wrong, law, source).matrixError;
                }
            }
        });
        session.setCircuitCurrent(session.model().circuit("phase"), current);
        session.solve();
        const auto &r = solver->nativeSolveReport().first;
        REQUIRE(r.assemblies > 2 && !r.newtonSteps.empty() && r.newtonSteps.back().correction);
        REQUIRE(worst < 1.e-10);
        for (int count : counts)
            REQUIRE(count + 1 == static_cast<int>(r.assemblies));
        const auto driven = view->elementFor(4, 0);
        if (pass == 0) {
            first = B;
            REQUIRE(mu[driven] > 1000.);
        } else if (pass == 1) {
            REQUIRE(shared > 1.e-4);
            REQUIRE(B[driven] > 1.6 && mu[driven] < 80.);
            REQUIRE(mu[view->elementFor(3, 0)] > 100. && mu[view->elementFor(5, 1)] > 200.);
        } else {
            REQUIRE(stale > 1.e-4);
            for (std::size_t e = 0; e < B.size(); ++e)
                REQUIRE(std::abs(first[e] - B[e]) < 1.e-10);
        }
    }
    solver->setNativeNewtonPartition(nullptr);
    REQUIRE(!session.materializationCount() && solver->nativeOrderingBuildCount() == 1);
    return true;
}

// Keep domain zero unchanged while merging two other subdomains. A stale
// cache would report a hit on the first step after either partition switch.
bool testSymbolicNewton(bool paired)
{
    const auto mesh = makeDrivenWedges();
    auto fresh = std::make_shared<FSolverAnalysisBackend>();
    auto cached = std::make_shared<FSolverAnalysisBackend>();
    for (const auto &backend : {fresh, cached}) {
        backend->setTemplateOrdering(true);
        backend->setNativeStiffnessCache(true);
        backend->setNativeVolumeBatching(true);
    }
    AnalysisSession control(ModelDefinition(makeNonlinearProblem()), fresh);
    AnalysisSession candidate(ModelDefinition(makeNonlinearProblem()), cached);
    for (auto *session : {&control, &candidate}) {
        session->setInstancedMesh(mesh);
        session->setNativeInstanced(true);
        session->prepareMesh();
    }
    const auto view = candidate.logicalView();
    const auto a = std::make_shared<ElementPartition>(ElementPartition::byInstance(
        *view, {0,0,0, 1,1,1, 2,2,2, 3,3,3}));
    const auto b = std::make_shared<ElementPartition>(ElementPartition::byInstance(
        *view, {0,0,0, 1,1,1, 1,1,1, 2,2,2}));
    std::vector<int> observed;
    std::size_t blocks = 0;
    const auto local = [&](std::size_t, const NativeLocalBlock &b, const NativeLocalSchur &s) {
        if (!b.interior || b.rows.size() != b.interior + s.load().size())
            throw std::runtime_error("wrong local Newton sample");
        ++blocks;
    };
    const auto capture = [&](const NativeTraceSample &sample) {
        std::ostringstream out;
        xfemm_test::writeTrace(out, 0, sample);
        if (sample.iteration != static_cast<int>(observed.size()) || out.str().empty())
            throw std::runtime_error("invalid Newton sample");
        if (blocks != sample.result.reuse.factorBuilds)
            throw std::runtime_error("missing Newton tile");
        for (std::size_t i = 0; i < sample.result.fullRows.size(); ++i)
            if (sample.field[sample.result.fullRows[i]] != sample.result.values[i])
                throw std::runtime_error("incorrect recovered trace");
        blocks = 0;
        observed.push_back(sample.result.iterations);
    };
    try {
        cached->setNativeNewtonTraceObserver(capture);
        REQUIRE(false);
    } catch (const std::invalid_argument &) {}
    bool reject = true;
    for (const auto &plan : {a, b, a}) {
        const std::size_t domains = plan == a ? 4 : 3;
        fresh->setNativeNewtonPartition(plan, true);
        cached->setNativeNewtonPartition(plan, true, [&](const NativeTangentSample &) {
            if (reject)
                throw std::runtime_error("reject after first factorisation");
        }, true);
        try {
            cached->setNativeNewtonTraceObserver({}, local);
            REQUIRE(false);
        } catch (const std::invalid_argument &) {}
        cached->setNativeNewtonTraceObserver(capture, local);
        if (paired)
            cached->setNativeNewtonTwoWorkers(true);
        for (double drive : {1., 20.}) {
            observed.clear();
            for (auto *session : {&control, &candidate})
                session->setCircuitCurrent(session->model().circuit("phase"), drive);
            if (reject) {
                try {
                    candidate.solve();
                    REQUIRE(false);
                } catch (const std::runtime_error &error) {
                    REQUIRE(std::string(error.what()) == "reject after first factorisation");
                }
                REQUIRE(!cached->hasNativeSessionResult());
                // The next constitutive evaluation rejects the attempt
                // after its first recovered step. A retry starts at step 0.
                REQUIRE(observed.size() == 1);
                observed.clear();
                reject = false;
            }
            const auto reference = control.solve();
            const auto actual = candidate.solve();
            REQUIRE(xfemm_test::compareNodalSolutions(reference, actual).passed);
            const auto &expected = fresh->nativeSolveReport().first.newtonSteps;
            const auto &steps = cached->nativeSolveReport().first.newtonSteps;
            REQUIRE(observed.size() == steps.size());
            REQUIRE(steps.size() == expected.size() && steps.size() > 1);
            for (std::size_t i = 0; i < steps.size(); ++i) {
                const auto &s = steps[i];
                const auto &ref = expected[i];
                REQUIRE(observed.at(i) == s.iterations);
                REQUIRE(ref.workers.pairs == 0);
                REQUIRE(s.workers.pairs == (paired ? domains / 2 : 0));
                REQUIRE(ref.symbolicBuilds == domains && !ref.symbolicHits && !ref.symbolicBytes);
                REQUIRE(ref.factorBuilds == domains && s.factorBuilds == domains && s.symbolicBytes);
                const bool cold = i == 0 && drive == 1.;
                REQUIRE(s.symbolicBuilds == (cold ? domains : 0));
                REQUIRE(s.symbolicHits == (cold ? 0 : domains));
                REQUIRE(s.correction == ref.correction && s.iterations == ref.iterations);
                REQUIRE(std::abs(s.nonlinearResidual - ref.nonlinearResidual) < 1.e-12);
            }
        }
    }
    if (paired) {
        // A caller may switch from a single simulation to an outer pool.
        // Disabling the helper and replacing the plan must both restore serial work.
        for (const bool replacePlan : {false, true}) {
            observed.clear();
            if (replacePlan) {
                cached->setNativeNewtonTwoWorkers(true);
                cached->setNativeNewtonPartition(a, true);
            } else {
                cached->setNativeNewtonTwoWorkers(false);
            }
            for (auto *session : {&control, &candidate})
                session->setCircuitCurrent(session->model().circuit("phase"), replacePlan ? 5. : 2.);
            const auto reference = control.solve();
            const auto actual = candidate.solve();
            REQUIRE(xfemm_test::compareNodalSolutions(reference, actual).passed);
            const auto &steps = cached->nativeSolveReport().first.newtonSteps;
            REQUIRE(!steps.empty());
            REQUIRE(observed.size() == (replacePlan ? 0 : steps.size()));
            REQUIRE(!blocks);
            for (const auto &step : steps)
                REQUIRE(step.workers.pairs == 0);
        }
    }
    REQUIRE(cached->nativeOrderingBuildCount() == 1 && candidate.logicalView() == view);
    REQUIRE(!candidate.materializationCount());
    return true;
}

InstancedMesh mixedRing()
{
    auto mesh = makeRing(12);
    mesh.templates.push_back(makeWedgeTemplate(1., 2., 30.));
    for (auto &element : mesh.templates[1].localMesh.elements)
        element.regionAttribute = 2;
    for (int i = 0; i < 6; ++i)
        mesh.instances[i].templateIndex = 1;
    return mesh;
}

std::unique_ptr<FemmProblem> mixedProblem()
{
    auto model = makeNonlinearProblem();
    auto air = std::make_unique<CMMaterialProp>();
    air->BlockName = "air";
    air->mu_x = air->mu_y = 1.;
    model->blockproplist.push_back(std::move(air));
    auto label = std::make_unique<CMBlockLabel>();
    label->BlockType = 1;
    label->BlockTypeName = "air";
    label->InCircuit = 0;
    label->Turns = -1;
    model->labellist.push_back(std::move(label));
    return model;
}

// Six linear wedges and six B-H wedges. The two halves share both
// endpoint seams. A second hybrid selection leaves two more wedges global.
bool testHybridNewton()
{
    const auto mesh = mixedRing();
    auto ordinary = std::make_shared<FSolverAnalysisBackend>();
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference(ModelDefinition(mixedProblem()), ordinary);
    AnalysisSession candidate(ModelDefinition(mixedProblem()), backend);
    for (auto *session : {&reference, &candidate}) {
        session->setInstancedMesh(mesh);
        session->setNativeInstanced(true);
        session->setCircuitCurrent(session->model().circuit("phase"), 750.);
        session->prepareMesh();
    }
    reference.setNativeWarmStart(true);
    const auto expected = reference.solve();
    const auto view = candidate.logicalView();
    const auto partition = [&](std::size_t skip) {
        std::vector<std::size_t> owners(12, 1);
        std::fill_n(owners.begin(), 6, 0);
        std::fill_n(owners.begin(), skip, ElementPartition::Global);
        return std::make_shared<ElementPartition>(ElementPartition::byInstance(*view, owners));
    };
    // Selecting only steel must fail even though its initial permeability
    // is linear. No automatic switch to full condensation or ordinary solve.
    backend->setNativeHybridPartition(partition(6));
    try {
        candidate.solve();
        REQUIRE(false);
    } catch (const std::invalid_argument &error) {
        REQUIRE(std::string(error.what()).find("private and retained") != std::string::npos);
    }
    REQUIRE(!backend->hasNativeSessionResult());
    for (int skip : {0, 2, -1}) {
        const bool hybrid = skip >= 0;
        if (hybrid)
            backend->setNativeHybridPartition(partition(skip), true);
        else
            backend->setNativeNewtonPartition(partition(0), true, {}, true);
        const auto solution = candidate.solve();
        REQUIRE(xfemm_test::compareNodalSolutions(expected, solution).passed);
        const auto &r = backend->nativeSolveReport().first;
        REQUIRE(!r.seedUsed && r.retainedDofs == (hybrid ? 19u + skip : 14u));
        REQUIRE(r.domains == (hybrid ? 1u : 2u) && r.localElements + r.globalElements == 24);
        REQUIRE(r.globalElements == (hybrid ? 12u + 2*skip : 0u));
        REQUIRE(r.newtonSteps.size() > 1 && r.newtonSteps.back().correction);
        for (std::size_t i = 0; i < r.newtonSteps.size(); ++i) {
            const auto &s = r.newtonSteps[i];
            const bool hit = hybrid && i;
            REQUIRE(s.factorHits == hit && s.schurHits == hit && s.loadBuilds == r.domains);
            REQUIRE(s.factorBuilds == r.domains - hit && s.schurBuilds == r.domains - hit);
            REQUIRE(s.traceEntries && s.equationError >= 0. && s.updateError >= 0.);
        }
    }
    REQUIRE(backend->nativeOrderingBuildCount() == 1 && !candidate.materializationCount());
    return true;
}

// Compare every internal seed row, including eliminated interiors. A
// one-assembly budget deliberately abandons a real recovered warm update.
bool testCondensedWarmStart()
{
    using Status = NativeStaticSolveReport::Status;
    enum class Mode { Full, Hybrid, Lagged, Direct, Gram, Study };
    std::vector<Mode> modes{Mode::Full, Mode::Hybrid, Mode::Lagged};
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
    modes.push_back(Mode::Direct);
#ifdef CHOLMOD_HAS_PARTITION
    modes.push_back(Mode::Gram);
    modes.push_back(Mode::Study);
#endif
#endif
    for (const auto mode : modes) {
        const bool gram = mode == Mode::Gram || mode == Mode::Study;
        const bool direct = mode == Mode::Direct || gram;
        const bool lagged = mode == Mode::Lagged;
        auto backend = std::make_shared<FSolverAnalysisBackend>();
        auto fresh = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession session(ModelDefinition(mixedProblem()), backend);
        AnalysisSession control(ModelDefinition(mixedProblem()), fresh);
        const auto mesh = mixedRing();
        for (auto *path : {&session, &control}) {
            path->setInstancedMesh(mesh);
            path->setNativeInstanced(true);
            path->prepareMesh();
        }
        session.setNativeWarmStart(true);
        auto plan = std::make_shared<ElementPartition>(ElementPartition::byInstance(
            *session.logicalView(), {0,0,0,0,0,0,1,1,1,1,1,1}));
        std::vector<double> seed;
        int seedVisits = 0;
        bool failCold = false;
        auto observe = [&](const NativeTangentSample &s) {
            if (s.iteration == 0) {
                if (seed.size() != 24 || !std::equal(seed.begin(), seed.end(), s.field))
                    throw std::runtime_error("wrong full seed");
                ++seedVisits;
            } else if (failCold) {
                throw std::runtime_error("injected cold failure");
            }
        };
        const auto install = [&](FSolverAnalysisBackend &solver, NativeTangentObserver observer) {
            if (lagged)
                solver.setNativeLaggedPartition(plan, true, observer);
            else if (mode == Mode::Hybrid)
                solver.setNativeHybridPartition(plan, true, observer);
            else
                solver.setNativeNewtonPartition(plan, true, observer, true);
        };
        install(*backend, observe);
        install(*fresh, {});
        if (lagged || mode == Mode::Hybrid) {
            try {
                backend->setNativeNewtonLocalGram(true);
                REQUIRE(false);
            } catch (const std::invalid_argument &) {}
            try {
                backend->setNativeNewtonCholesky(true);
                REQUIRE(false);
            } catch (const std::invalid_argument &) {}
        }
#ifdef XFEMM_ENABLE_NEWTON_CHOLMOD
        if (direct)
            backend->setNativeNewtonCholesky(true);
        if (gram) {
            backend->setNativeNewtonTwoWorkers(true);
            try {
                backend->setNativeNewtonLocalGram(true);
                REQUIRE(false);
            } catch (const std::invalid_argument &) {}
            backend->setNativeNewtonTwoWorkers(false);
            backend->setNativeNewtonLocalGram(true);
            try {
                backend->setNativeNewtonTwoWorkers(true);
                REQUIRE(false);
            } catch (const std::invalid_argument &) {}
        }
#else
        if (mode == Mode::Full) {
            try {
                backend->setNativeNewtonLocalGram(true);
                REQUIRE(false);
            } catch (const std::runtime_error &) {}
            try {
                backend->setNativeNewtonCholesky(true);
                REQUIRE(false);
            } catch (const std::runtime_error &) {}
        }
#endif
        for (int limit : {0, 1, 4000}) {
            if (lagged && limit == 1)
                continue;
            try {
                backend->setNativeLaggedTrialLimit(limit);
                REQUIRE(false);
            } catch (const std::invalid_argument &) {}
        }
        const auto drive = [&](double current) {
            for (auto *path : {&session, &control})
                path->setCircuitCurrent(path->model().circuit("phase"), current);
        };
        const auto remember = [&]() {
            const auto &field = backend->nativeSystem().solution();
            seed.assign(field.begin(), field.end());
            seedVisits = 0;
        };
        const auto &report = backend->nativeSolveReport();
        if (mode == Mode::Study)
            backend->setNativeGramStudy(GramStudy::Combined);
        drive(750.);
        const auto first = session.solve();
        if (mode == Mode::Study) {
            const auto &start = report.first.newtonSteps.at(0).phases;
            REQUIRE(start.layoutBuilds == 1 && !start.layoutHits && start.layoutBytes > 0);
        }
        REQUIRE(!report.first.seedUsed && !session.solveParameters().initialState);
        // M7 exports in logical node order even with different orderings.
        const auto &order = backend->nativeOrdering();
        REQUIRE(order.size() == session.logicalView()->nodeCount());
        for (std::size_t node = 0; node < order.size(); ++node) {
            double x, y;
            session.logicalView()->nodeCoordinates(node, x, y);
            REQUIRE(first.real->nodal.x.at(order[node]) == x && first.real->nodal.y.at(order[node]) == y);
        }
        remember();
        auto repeat = session.solve();
        REQUIRE(seedVisits == 12 && report.first.seedUsed && report.first.assemblies == 1);
        REQUIRE(report.first.newtonSteps.empty() && report.first.linearIterations == 0);
        REQUIRE(xfemm_test::compareNodalSolutions(first, repeat).passed);

        remember();
        drive(755.);
        const auto warm = session.solve();
        REQUIRE(seedVisits == 12 && report.first.status == Status::Converged);
        REQUIRE(report.coldRetry.status == Status::NotRun && !report.first.newtonSteps.empty());
        REQUIRE(report.first.initialNonlinearResidual > session.model().problem().Precision);
        REQUIRE(report.first.newtonSteps.back().correction);
        for (std::size_t i = 0; i < report.first.newtonSteps.size(); ++i) {
            const auto &step = report.first.newtonSteps[i];
            REQUIRE(step.traceSeedUsed == (!direct && !lagged && i == 0));
            REQUIRE(step.direct.factors == (direct ? 1u : 0u));
            if (gram) {
                REQUIRE(backend->nativeGramPatterns() == 2);
                if (mode == Mode::Study) {
                    REQUIRE(step.phases.layoutHits == 1 && !step.phases.layoutBuilds);
                    REQUIRE(step.phases.visits >= step.phases.forwardEntries);
                    REQUIRE(step.phases.products >= step.phases.forwardEntries);
                }
                REQUIRE(step.symbolicHits == 2 && step.factorBuilds == 2 && !step.factorHits);
            } else {
                REQUIRE(!backend->nativeGramPatterns());
            }
            REQUIRE(step.direct.analyses == (direct && i == 0 ? 1u : 0u));
            REQUIRE(step.fieldSeedUsed == (lagged && i == 0));
            if (lagged) {
                REQUIRE(step.laggedBuilds == (i == 0 ? 3 : 0));
                REQUIRE(step.laggedBytes && !step.factorHits && !step.factorBuilds);
                REQUIRE(step.applications == std::size_t(step.iterations));
                REQUIRE(step.products == step.applications + 1 + (i == 0));
                REQUIRE(step.pcgResidual >= 0. && step.pcgResidual <= 1.e-8);
            }
        }
        REQUIRE(xfemm_test::compareNodalSolutions(control.solve(), warm).passed);

        backend->setNativeNewtonWarmAssemblyLimit(1);
        remember();
        drive(-500.);
        const auto retried = session.solve();
        REQUIRE(seedVisits == 12 && report.first.seedUsed && report.first.status == Status::IterationLimit);
        REQUIRE(report.first.newtonSteps.size() == 1);
        REQUIRE(report.first.newtonSteps.front().traceSeedUsed == (!direct && !lagged));
        REQUIRE(report.first.newtonSteps.front().fieldSeedUsed == lagged);
        REQUIRE(!report.coldRetry.seedUsed && report.coldRetry.status == Status::Converged);
        REQUIRE(xfemm_test::compareNodalSolutions(control.solve(), retried).passed);
        const auto &cold = fresh->nativeSolveReport().first;
        REQUIRE(report.coldRetry.linearIterations == (direct ? 0 : cold.linearIterations));
        REQUIRE(report.coldRetry.newtonSteps.front().direct.analyses == (direct ? 1u : 0u));
        REQUIRE(report.coldRetry.assemblies == cold.assemblies);
        REQUIRE(report.coldRetry.newtonSteps.front().factorHits == 0);
        REQUIRE(!report.coldRetry.newtonSteps.front().traceSeedUsed);
        REQUIRE(!report.coldRetry.newtonSteps.front().fieldSeedUsed);
        if (lagged) {
            REQUIRE(report.first.newtonSteps.front().laggedBuilds == 3);
            REQUIRE(report.coldRetry.newtonSteps.front().laggedBuilds == 3);
        }
        REQUIRE(!session.solveParameters().initialState);
        try {
            session.acceptSolution(warm);
            REQUIRE(false);
        } catch (const std::invalid_argument &) {}

        // Fail the retry too. Returning to the previous operating point
        // must find the last good field, with no new solution ID consumed.
        remember();
        drive(400.);
        failCold = true;
        try {
            session.solve();
            REQUIRE(false);
        } catch (const std::runtime_error &e) {
            REQUIRE(std::string(e.what()) == "injected cold failure");
        }
        REQUIRE(report.first.status == Status::IterationLimit && !backend->hasNativeSessionResult());
        REQUIRE(!session.solveParameters().initialState);
        failCold = false;
        drive(-500.);
        const auto restored = session.solve();
        REQUIRE(restored.id == retried.id + 1 && report.first.seedUsed && report.first.assemblies == 1);
        REQUIRE(xfemm_test::compareNodalSolutions(retried, restored).passed);
        install(*backend, observe);
        session.solve();
        REQUIRE(!report.first.seedUsed && report.coldRetry.status == Status::NotRun);
        // Reinstalling a plan must restore the iterative solver, even on
        // the same partition with a previously accepted direct solution.
        REQUIRE(report.first.newtonSteps.at(0).direct.factors == 0);
        REQUIRE(!backend->nativeGramPatterns());
        REQUIRE(!report.first.newtonSteps.at(0).phases.layoutHits);
        REQUIRE(report.first.linearIterations > 0);
        REQUIRE(backend->nativeOrderingBuildCount() == 1 && !session.materializationCount());
        if (lagged) {
            backend->setNativeLaggedTrialLimit(1);
            session.setNativeWarmStart(false);
            const auto limited = session.solve();
            REQUIRE(xfemm_test::compareNodalSolutions(retried, limited).passed);
            REQUIRE(report.first.newtonSteps.at(1).restartedIterations == 1);
            REQUIRE(report.first.newtonSteps.at(1).laggedBuilds == 3);
            install(*backend, observe);
            session.solve();
            REQUIRE(report.first.newtonSteps.at(1).restartedIterations == 0);
        }
    }
    return true;
}

// Checked ordinary and condensed Newton on a signed cut. The full reference
// starts cold. Each condensed step is also checked at its own iterate.
bool testNewtonCondensation()
{
    for (bool anti : {false, true}) {
        auto mesh = makeRing(12);
        mesh.instances.resize(6);
        mesh.instances.back().seamConnections.clear();
        mesh.periodicClosures.push_back({5, 1, 0, 0});
        if (anti)
            mesh.periodicClosures.front().periodicity = SolverMesh::Periodicity::Antiperiodic;
        mesh.templates.front().localMesh.nodes[2].boundaryMarker = 2;
        auto control = std::make_shared<FSolverAnalysisBackend>();
        auto reduced = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession full(ModelDefinition(makeNonlinearProblem()), control);
        AnalysisSession local(ModelDefinition(makeNonlinearProblem()), reduced);
        for (auto *session : {&full, &local}) {
            session->setInstancedMesh(mesh);
            session->setNativeInstanced(true);
            session->setCircuitCurrent(session->model().circuit("phase"), 750.);
            session->prepareMesh();
        }
        full.setNativeWarmStart(true); // checked nonlinear stopping rule, no previous seed
        const auto expected = full.solve();
        const auto &ordinary = control->nativeSolveReport().first;
        REQUIRE(!ordinary.seedUsed && ordinary.finalNonlinearResidual >= 0.);
        auto plan = std::make_shared<ElementPartition>(ElementPartition::byInstance(
            *local.logicalView(), {0, 0, 0, 1, 1, 1}));
        for (bool verify : {true, false}) {
            reduced->setNativeNewtonPartition(plan, verify);
            const auto actual = local.solve();
            REQUIRE(xfemm_test::compareNodalSolutions(expected, actual).passed);
            const auto &r = reduced->nativeSolveReport().first;
            REQUIRE(r.status == NativeStaticSolveReport::Status::Converged && !r.seedUsed);
            REQUIRE(r.domains == 2 && r.retainedDofs == 10 && r.newtonSteps.size() + 1 == r.assemblies);
            REQUIRE(r.initialNonlinearResidual > 0. && r.finalNonlinearResidual >= 0.);
            REQUIRE(r.finalNonlinearResidual <= local.model().problem().Precision);
            REQUIRE(!r.newtonSteps.empty() && !r.newtonSteps.front().correction);
            REQUIRE(r.newtonSteps.back().correction);
            for (const auto &s : r.newtonSteps) {
                REQUIRE(s.factorBuilds == 2 && s.fullResidual <= 1.e-5 && s.interiorResidual <= 1.e-8);
                REQUIRE(s.equationError <= 1.e-7 && s.updateError <= 1.e-7);
                REQUIRE((s.equationError >= 0.) == verify && (s.updateError >= 0.) == verify);
            }
            REQUIRE(local.materializationCount() == 0);
        }
        local.setNativeWarmStart(true);
        const auto first = local.solve();
        REQUIRE(!reduced->nativeSolveReport().first.seedUsed);
        const auto repeat = local.solve();
        REQUIRE(reduced->nativeSolveReport().first.seedUsed);
        REQUIRE(reduced->nativeSolveReport().first.newtonSteps.empty());
        REQUIRE(xfemm_test::compareNodalSolutions(first, repeat).passed);
        const auto accepted = local.acceptSolution(repeat);
        try {
            local.solve();
            REQUIRE(false);
        } catch (const std::invalid_argument &) {}
        REQUIRE(!reduced->hasNativeSessionResult());
        REQUIRE(local.solveParameters().initialState == accepted);
        local.setInitialState(nullptr);
        local.setNativeWarmStart(false);
        reduced->setNativeLinearQualification(true);
        try {
            local.solve();
            REQUIRE(false);
        } catch (const std::invalid_argument &) {}
        REQUIRE(!reduced->hasNativeSessionResult());
        reduced->setNativeLinearQualification(false);
        reduced->setNativeNewtonPartition(nullptr);
        local.solve();
        REQUIRE(reduced->nativeSolveReport().first.newtonSteps.empty());
    }
    return true;
}

bool testWarmStartInvalidation()
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeNonlinearProblem()), backend);
    session.setInstancedMesh(makePeriodicSquare(false));
    session.setNativeInstanced(true);

    const auto &report = backend->nativeSolveReport();
    using Status = NativeStaticSolveReport::Status;
    session.solve();
    session.solve();
    REQUIRE(!report.first.seedUsed);
    REQUIRE(report.first.finalNonlinearResidual < 0.);

    session.setNativeWarmStart(true);
    session.solve();
    REQUIRE(!report.first.seedUsed);
    REQUIRE(report.first.finalNonlinearResidual >= 0.);
    auto trial = session.solve();
    REQUIRE(report.first.seedUsed);
    REQUIRE(report.first.assemblies == 1);

    const auto accepted = session.acceptSolution(trial);
    REQUIRE(accepted && accepted->backendState.empty());
    session.solve();
    REQUIRE(!report.first.seedUsed);
    session.setInitialState(nullptr);
    session.solve();
    REQUIRE(!report.first.seedUsed);
    session.solve();
    REQUIRE(report.first.seedUsed);
    // Explicitly clearing an already empty initial state invalidates the seed too.
    session.setInitialState(nullptr);
    session.solve();
    REQUIRE(!report.first.seedUsed);

    session.setMaterialProperty(MaterialId{0}, MaterialProperty::AppliedCurrentDensity, CComplex(1e-6));
    session.solve();
    REQUIRE(!report.first.seedUsed);
    REQUIRE(backend->nativeOrderingBuildCount() == 1);
    session.solve();
    REQUIRE(report.first.seedUsed);

    auto transform = session.instancedMesh()->instances[0].transform;
    transform.translationXMetres += 0.01;
    session.setInstanceTransform(0, transform);
    session.solve();
    REQUIRE(!report.first.seedUsed);
    REQUIRE(backend->nativeOrderingBuildCount() == 1);
    session.solve();
    REQUIRE(report.first.seedUsed);

    session.setNativeInstanced(false);
    session.solve();
    REQUIRE(report.first.status == Status::NotRun);
    session.setNativeInstanced(true);
    session.solve();
    REQUIRE(!report.first.seedUsed);
    session.solve();
    REQUIRE(report.first.seedUsed);

    session.setNativeWarmStart(false);
    session.setNativeWarmStart(true);
    session.solve();
    REQUIRE(!report.first.seedUsed);

#ifndef _WIN32
    // The PETSc CI pass also verifies that changing the linear backend with
    // an otherwise identical native session discards the previous seed.
    const auto *kind = std::getenv("XFEMM_SOLVER_BACKEND");
    if (kind && std::string(kind) == "petsc") {
        REQUIRE(setenv("XFEMM_SOLVER_BACKEND", "legacy", 1) == 0);
        session.solve();
        const bool legacySeeded = report.first.seedUsed;
        REQUIRE(setenv("XFEMM_SOLVER_BACKEND", "petsc", 1) == 0);
        session.solve();
        REQUIRE(!legacySeeded && !report.first.seedUsed);
    }
#endif

    session.setMaterialProperty(MaterialId{0}, MaterialProperty::LaminationType, 1);
    session.solve();
    session.solve();
    REQUIRE(!report.first.seedUsed);
    REQUIRE(report.first.finalNonlinearResidual < 0.);
    return true;
}

bool testWarmStartColdRetry()
{
    const auto makeFunctional = [] {
        auto problem = makeNonlinearProblem();
        static_cast<CMMaterialProp &>(*problem->blockproplist[0]).H_c = 10.;
        // The two-element fixture evaluates the angle twice per attempt.
        // Fault the first warm attempt, then both attempts in the next solve.
        static_cast<CMBlockLabel &>(*problem->labellist[0]).MagDirFctn =
            "dostring([[calls = (calls or 0) + 1 "
            "if calls == 3 or (calls >= 7 and calls <= 10) then return 1e308 end "
            "return 0]])";
        return problem;
    };
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(makeFunctional()), backend);
    const auto mesh = makePeriodicSquare(false);
    session.setInstancedMesh(mesh);
    session.setNativeInstanced(true);
    session.setNativeWarmStart(true);
    session.solve();

    const auto phase = session.model().circuit("phase");
    const auto previous = session.prepared().identities;
    session.setCircuitCurrent(phase, 55.);
    const auto retriedTrial = session.solve();
    const auto changed = session.prepared().identities;
    REQUIRE(changed.coefficients == previous.coefficients);
    REQUIRE(changed.system != previous.system);
    REQUIRE(changed.load != previous.load);
    const auto &report = backend->nativeSolveReport();
    using Status = NativeStaticSolveReport::Status;
    REQUIRE(report.first.seedUsed);
    REQUIRE(report.first.status == Status::NonFinite);
    REQUIRE(report.coldRetry.status == Status::Converged);
    REQUIRE(!report.coldRetry.seedUsed);

    auto coldBackend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession cold(ModelDefinition(makeFunctional()), coldBackend);
    cold.setInstancedMesh(mesh);
    cold.setNativeInstanced(true);
    cold.setNativeWarmStart(true);
    cold.setCircuitCurrent(phase, 55.);
    const auto coldTrial = cold.solve();
    REQUIRE(report.coldRetry.assemblies == coldBackend->nativeSolveReport().first.assemblies);
    REQUIRE(report.coldRetry.linearIterations == coldBackend->nativeSolveReport().first.linearIterations);
    REQUIRE(xfemm_test::compareNodalSolutions(coldTrial, retriedTrial).passed);
    REQUIRE(session.materializationCount() == 0);
    REQUIRE(backend->nativeOrderingBuildCount() == 1);

    // A persistent fault fails both attempts. Restoring the operating point
    // must recover the last good field, with no failed iterate cached.
    bool failed = false;
    try {
        session.solve();
    } catch (const std::runtime_error &) {
        failed = true;
    }
    REQUIRE(failed);
    REQUIRE(report.first.seedUsed && report.first.status == Status::NonFinite);
    REQUIRE(report.coldRetry.status != Status::Converged && report.coldRetry.status != Status::NotRun);
    session.solve();
    REQUIRE(report.first.seedUsed);
    REQUIRE(report.first.assemblies == 1 && report.first.linearIterations == 0);
    return true;
}

} // namespace

int main()
{
    const std::vector<std::pair<std::string, bool (*)()>> tests = {
        {"circuit-options", testCircuitOptions},
        {"H5-reflection", testH5Reflection},
        {"H4-rotated-tensor", testH4TensorRotation},
        {"I6-element-contributions", [] { return testElementContributions(false); }},
        {"L3-mixed-blocks", [] { return testElementContributions(true); }},
        {"L3-welded-load", testWeldedBlockLoad},
        {"L5-signed-sector", testRetainedSector},
        {"L7-numeric-reuse", testNumericReuse},
        {"L7-welded-reuse", testWeldedReuse},
        {"H1-stiffness-cache", [] { return compareOptimizedAssembly(false, true); }},
        {"H2-batches", [] { return compareOptimizedAssembly(true, false); }},
        {"H2-with-H1", [] { return compareOptimizedAssembly(true, true); }},
        {"ring-equivalence", testRingEquivalence},
        {"nonlinear-equivalence", testNonlinearEquivalence},
        {"periodic-matrix-equivalence", testPeriodicEquivalence},
        {"antiperiodic-matrix-equivalence", testAntiperiodicEquivalence},
        {"template-ordering", [] { return compareRingOrdering(true); }},
        {"session-native-mode", testSessionNativeMode},
        {"I2-materialized-refresh", [] { return testGeometryRefresh(false); }},
        {"I2-native-refresh", [] { return testGeometryRefresh(true); }},
        {"I2-native-weld-closure", [] { return testWeldAndClosure(true); }},
        {"I2-materialized-weld-closure", [] { return testWeldAndClosure(false); }},
        {"I2-rejected-move", testRejectedMove},
        {"M1-Newton-condensation", testNewtonCondensation},
        {"M2-occurrence-tangents", testOccurrenceTangents},
        {"M3-symbolic-Newton", [] { return testSymbolicNewton(false); }},
        {"O2-paired-Newton", [] { return testSymbolicNewton(true); }},
        {"M4-hybrid-Newton", testHybridNewton},
        {"M5-checked-warm-start", testCondensedWarmStart},
        {"warm-start-invalidation", testWarmStartInvalidation},
        {"warm-start-cold-retry", testWarmStartColdRetry},
    };
    bool success = true;
    for (const auto &test : tests) {
        try {
            if (test.second())
                continue;
            std::cerr << "FAILED: " << test.first << '\n';
        } catch (const std::exception &error) {
            std::cerr << "FAILED: " << test.first << ": " << error.what() << '\n';
        }
        success = false;
    }
    if (success)
        std::cout << "native static2d tests passed\n";
    return success ? 0 : 1;
}
