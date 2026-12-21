// Geometry and field checks run in Release builds as well.
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "NativeCircuitEnergyEquivalence.h"
#include "CPointProp.h"
#include "fpproc.h"

#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace femm;
using namespace femm::mesh;

std::unique_ptr<FemmProblem> problem()
{
    auto p = std::make_unique<FemmProblem>(FileType::MagneticsFile);
    auto pin = std::make_unique<CMPointProp>();
    pin->PointName = "fixed";
    p->nodeproplist.push_back(std::move(pin));
    auto mat = std::make_unique<CMMaterialProp>();
    mat->BlockName = "coil";
    mat->mu_x = mat->mu_y = 1.;
    p->blockproplist.push_back(std::move(mat));
    auto circuit = std::make_unique<CMCircuit>();
    circuit->CircName = "phase";
    circuit->CircType = 1;
    circuit->Amps = 2.;
    p->circproplist.push_back(std::move(circuit));
    auto label = std::make_unique<CMBlockLabel>();
    label->BlockType = 0;
    label->BlockTypeName = "coil";
    label->InCircuit = 0;
    label->Turns = 10;
    p->labellist.push_back(std::move(label));
    return p;
}

// Four rotated squares, including a four-way weld at the origin.
InstancedMesh squares()
{
    InstancedMesh m;
    m.templates.emplace_back();
    auto &t = m.templates[0];
    t.localMesh.nodes = {{0, 0, 2}, {1, 0}, {1, 1}, {0, 1}};
    t.localMesh.elements = {{{{0, 1, 2}}, 1}, {{{0, 2, 3}}, 1}};
    t.localMesh.edges = {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 2}};
    t.seams = {{"start", {0, 1}}, {"end", {0, 3}}};
    for (std::size_t i = 0; i < 4; ++i) {
        m.instances.emplace_back();
        m.instances.back().transform.rotationDegrees = 90.*i;
        m.instances.back().seamConnections.push_back({1, (i+1)%4, 0});
    }
    return m;
}

Displacements all(const Displacement2D &field)
{
    return {{0, field}, {1, field}, {2, field}, {3, field}};
}

template<class Action>
void reject(Action action, const std::string &message)
{
    try {
        action();
    } catch (const std::exception &e) {
        if (std::string(e.what()).find(message) != std::string::npos)
            return;
        throw;
    }
    throw std::runtime_error("expected rejection: " + message);
}

void cartesian()
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(problem()), backend);
    session.setNativeInstanced(true);
    session.setInstancedMesh(squares());
    session.synchronize();
    const auto reference = session.logicalView();
    assert(reference->nodeCount() == 9);
    Displacement2D f;
    f.dx = {.03, .1, 0., -.05};
    f.dy = {-.02, 0., 0., .08};
    session.setDisplacements(all(f));
    const auto first = session.solve();
    const auto displaced = session.logicalView();
    const auto &a = displaced->identities();
    const auto &b = reference->identities();
    assert(a.geometry != b.geometry && a.sameOrdering(b) && a.orientation == b.orientation);
    assert(displaced->nodeFor(3, 3) == displaced->nodeFor(0, 1));
    const auto expanded = session.instancedMesh()->materialize();
    assert(expanded.succeeded() && expanded.mesh.nodes.size() == 9);
    std::vector<double> x, y;
    displaced->allNodeCoordinates(x, y);
    for (MeshIndex i = 0; i < 9; ++i) {
        double X, Y;
        reference->nodeCoordinates(i, X, Y);
        assert(std::abs(x[i] - (X + .03 + .1*X - .05*X*Y)) < 1.e-14);
        assert(std::abs(y[i] - (Y - .02 + .08*X*Y)) < 1.e-14);
        assert(expanded.mesh.nodes[i].x == x[i] && expanded.mesh.nodes[i].y == y[i]);
        displaced->nodeCoordinates(i, X, Y);
        assert(X == x[i] && Y == y[i]);
    }
    session.setDisplacements(all(f));
    assert(session.logicalView() == displaced);
    reject([&] { session.setDisplacements({{0, f}}); }, "seam");
    assert(session.logicalView() == displaced && session.acceptSolution(first));

    Displacement2D local;
    local.frame = Displacement2D::Frame::Template;
    local.dx[3] = .1; // vanishes on both seams
    session.setDisplacements(all(local));
    double u, v;
    session.logicalView()->nodeCoordinates(displaced->nodeFor(1, 2), u, v);
    assert(std::abs(u+1.) < 1.e-14 && std::abs(v-1.1) < 1.e-14);
    session.setDisplacements(all(f));
    const auto repeated = session.solve();
    assert(repeated.real->nodal.x == first.real->nodal.x && repeated.real->nodal.y == first.real->nodal.y);
    assert(xfemm_test::compareNodalSolutions(first, repeated).passed);
    session.setDisplacements({});
    assert(session.logicalView()->identities().geometry == b.geometry);
    assert(!session.materializationCount() && backend->nativeOrderingBuildCount() == 1);
}

void shapeModes()
{
    AnalysisSession session(ModelDefinition(problem()), std::make_shared<FSolverAnalysisBackend>());
    session.setNativeInstanced(true);
    session.setInstancedMesh(squares());
    session.prepareMesh();
    const auto original = session.logicalView();
    const auto check = [&](MeshIndex node, double X, double Y) {
        double x, y;
        session.logicalView()->nodeCoordinates(node, x, y);
        assert(std::hypot(x-X, y-Y) < 1.e-14);
    };

    Displacement2D stretch;
    stretch.originX = .5;
    stretch.dx[1] = .2;
    stretch.dy[2] = -.1;
    session.setDisplacements(all(stretch));
    check(0, -.1, 0.);
    check(2, 1.1, .9);
    check(original->nodeFor(2, 2), -1.3, -.9);

    Displacement2D oval;
    oval.harmonic = Displacement2D::Harmonic{2, 1, 1., 0., .08, 0.};
    session.setDisplacements(all(oval));
    const auto shape = session.logicalView();
    check(0, 0., 0.);
    check(1, 1.08, 0.);
    check(2, 1., 1.);
    check(3, 0., .92);
    check(original->nodeFor(2, 1), -1.08, 0.);
    check(original->nodeFor(3, 1), 0., -.92);

    // At 45 degrees the phase is zero and r^2 = 2. At 135
    // degrees the wave reverses. Test both components in world axes.
    Displacement2D mode;
    mode.harmonic = Displacement2D::Harmonic{2, 2, 1., 45., .01, .02};
    session.setDisplacements(all(mode));
    const double q = .01 * std::sqrt(2.);
    check(2, 1.-q, 1.+3.*q);
    check(original->nodeFor(1, 2), -1.+3.*q, 1.+q);
    check(1, 1., 0.);
    assert(session.logicalView()->identities().geometry != shape->identities().geometry);
    mode.harmonic->power = 0;
    reject([&] { session.setDisplacements(all(mode)); }, "invalid displacement");
    check(2, 1.-q, 1.+3.*q);
}

// A quarter of a conforming ring, with radii 2 and 3 bounding the air.
InstancedMesh ring()
{
    InstancedMesh m;
    m.templates.emplace_back();
    auto &t = m.templates.front();
    auto &mesh = t.localMesh;
    for (int i = 0; i <= 4; ++i) {
        const double a = std::acos(-1.) * i / 8.;
        for (double r : {1., 2., 2.5, 3., 4.})
            mesh.nodes.push_back({r*std::cos(a), r*std::sin(a)});
    }
    for (MeshIndex i = 0; i < 20; ++i) {
        if (i % 5 == 4)
            continue;
        mesh.elements.push_back({{{i, i+1, i+6}}, 1});
        mesh.elements.push_back({{{i, i+6, i+5}}, 1});
    }
    for (MeshIndex i = 0; i < 4; ++i) {
        mesh.edges.push_back({i, i+1});
        mesh.edges.push_back({20+i, 21+i});
    }
    t.seams = {{"start", {0, 1, 2, 3, 4}}, {"end", {20, 21, 22, 23, 24}}};
    m.instances = squares().instances;
    return m;
}

// Split every quadrant into a winding, an air collar and a yoke. This
// exercises non-contiguous ranges and two shared circular boundaries.
void partitionShift()
{
    const auto model = [] {
        auto p = problem();
        p->Precision = 1.e-12;
        p->LengthUnits = LengthMeters;
        p->Depth = .1;
        for (const std::string name : {"air","yoke"}) {
            auto mat = std::make_unique<CMMaterialProp>();
            mat->BlockName = name;
            mat->mu_x = mat->mu_y = name == "air" ? 1. : 10.;
            p->blockproplist.push_back(std::move(mat));
            auto label = std::make_unique<CMBlockLabel>();
            label->BlockType = p->labellist.size();
            label->BlockTypeName = name;
            label->InCircuit = -1;
            p->labellist.push_back(std::move(label));
        }
        return p;
    };
    auto m = ring();
    auto &mesh = m.templates[0].localMesh;
    // The geometry-only fixture lists just its two seams. Complete
    // the graph for the materialised solver's bandwidth calculation.
    for (MeshIndex i = 0; i < 20; ++i) {
        mesh.edges.push_back({i,i+5});
        if (i%5 == 4) continue;
        mesh.edges.push_back({i,i+6});
        if (i >= 5) mesh.edges.push_back({i,i+1});
    }
    for (std::size_t i = 4; i < mesh.nodes.size(); i += 5)
        mesh.nodes[i].boundaryMarker = 2;
    for (std::size_t i = 0; i < mesh.elements.size(); ++i)
        mesh.elements[i].regionAttribute = i%8 < 2 ? 1 : i%8 < 6 ? 2 : 3;
    auto solver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession s(ModelDefinition(model()),solver);
    s.setNativeInstanced(true);
    s.setInstancedMesh(m);
    s.prepareMesh();
    bool fail = false;
    const auto install = [&](std::size_t air) {
        std::vector<ElementPartition::Range> ranges;
        for (MeshIndex i = 0; i < s.logicalView()->elementCount(); ++i) {
            const auto region = s.logicalView()->elementRegionAttribute(i);
            ranges.push_back({i,i+1,region == 1 ? 7u : region == 2 ? air : 19u});
        }
        auto plan = std::make_shared<ElementPartition>(*s.logicalView(),ranges);
        solver->setNativeAssemblyPartition(plan,[&](std::size_t id, const NativeLocalBlock &) {
            assert(id != ElementPartition::Global);
            if (fail) throw std::runtime_error("discard trial");
        });
        solver->setNativePartitionTracing(true);
    };
    Displacement2D f;
    f.collar = Displacement2D::Collar{2.+1.e-10,3.-1.e-10,.125,-.0625};
    for (auto air : {std::size_t(11),ElementPartition::Global}) {
        s.setDisplacements({});
        install(air);
        reject([&] { solver->nativePartitionChanges(); }, "no current");
        s.solve();
        assert(solver->nativePartitionChanges().cold);
        s.setDisplacements(all(f));
        reject([&] { solver->nativePartitionChanges(); }, "no current");
        fail = true;
        reject([&] { s.solve(); }, "discard trial");
        fail = false;
        // A new materialised session must reproduce the shifted field,
        // full equations and circuit integrals after the failed attempt.
        auto flat = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession control(ModelDefinition(model()),flat);
        control.setInstancedMesh(m);
        control.setDisplacements(all(f));
        const auto comparison = xfemm_test::compareCircuitEnergySessions(control,*flat,s,*solver);
        if (!comparison.passed) throw std::runtime_error(comparison.message);
        const auto &changes = solver->nativePartitionChanges();
        assert(!changes.cold && !changes.interfaceChanged && !changes.prescribedChanged &&
               !changes.pointLoadsChanged && changes.movedNodes == 48 && changes.domains.size() == 3);
        const auto &rotor = changes.domains.at(7), &gap = changes.domains.at(air);
        const auto &yoke = changes.domains.at(19);
        assert(rotor.movedNodes == 32 && rotor.touchedElements == 32);
        assert(gap.movedNodes == 32 && gap.touchedElements == 64 && gap.bb &&
               !gap.layout && !gap.interiorPattern && !gap.interiorLoad && !gap.traceLoad);
        assert(gap.ii == (air != ElementPartition::Global) && gap.ib == gap.ii);
        assert(!yoke.movedNodes && !yoke.touchedElements && !yoke.schurInvalid() && !yoke.loadInvalid());
        assert(solver->nativeSolveReport().first.globalElements == (air == ElementPartition::Global ? 64u : 0u));
        auto invalid = f;
        invalid.collar->innerX = 1.1;
        reject([&] { s.setDisplacements(all(invalid)); }, "clearance");
        assert(solver->nativePartitionChanges().movedNodes == 48);
        s.solve();
        assert(!solver->nativePartitionChanges().movedNodes);
        for (const auto &entry : solver->nativePartitionChanges().domains)
            assert(!entry.second.schurInvalid() && !entry.second.loadInvalid());
    }
    s.setCircuitCurrent(s.model().circuit("phase"),-3.);
    s.solve();
    const auto &load = solver->nativePartitionChanges();
    assert(!load.movedNodes);
    for (const auto &entry : load.domains) {
        assert(!entry.second.schurInvalid());
        assert(entry.second.loadInvalid() == (entry.first == 7));
    }
    s.setMaterialProperty(s.model().material("yoke"),MaterialProperty::RelativePermeabilityX,20.);
    s.setMaterialProperty(s.model().material("yoke"),MaterialProperty::RelativePermeabilityY,20.);
    s.solve();
    const auto &changed = solver->nativePartitionChanges();
    // The entire yoke lies on retained rings. Kbb alone changes.
    assert(!changed.movedNodes && changed.domains.at(19).bb);
    for (const auto &entry : changed.domains) {
        assert(!entry.second.factorInvalid() && !entry.second.loadInvalid());
        assert(entry.second.schurInvalid() == (entry.first == 19));
    }
    assert(solver->nativeOrderingBuildCount() == 1);
    solver->setNativeAssemblyPartition(nullptr);
    reject([&] { solver->setNativePartitionTracing(true); }, "linear plan");
    reject([&] { solver->nativePartitionChanges(); }, "no current");
}

void airLayer()
{
    AnalysisSession session(ModelDefinition(problem()), std::make_shared<FSolverAnalysisBackend>());
    session.setNativeInstanced(true);
    session.setInstancedMesh(ring());
    session.prepareMesh();
    const auto before = session.logicalView();
    assert(before->nodeCount() == 80);
    Displacement2D field;
    field.collar = Displacement2D::Collar{2., 3., .12, -.05, -.02, .01};
    session.setDisplacements(all(field));
    const auto after = session.logicalView();
    const auto expanded = session.instancedMesh()->materialize();
    assert(expanded.succeeded() && expanded.mesh.elements.size() == 128);
    for (std::size_t tile = 0; tile < 4; ++tile) {
        for (MeshIndex i = 0; i < 25; ++i) {
            const auto n = before->nodeFor(tile, i);
            assert(after->nodeFor(tile, i) == n);
            if (i >= 20)
                assert(n == after->nodeFor((tile+1)%4, i-20));
            double X, Y, x, y;
            before->nodeCoordinates(n, X, Y);
            after->nodeCoordinates(n, x, y);
            const auto band = i % 5;
            // Inner solid and its outer trace, mid-air, stator trace and solid.
            const double dx = band < 2 ? .12 : band == 2 ? .05 : -.02;
            const double dy = band < 2 ? -.05 : band == 2 ? -.02 : .01;
            assert(std::hypot(x-X-dx, y-Y-dy) < 1.e-14);
            assert(x == expanded.mesh.nodes[n].x && y == expanded.mesh.nodes[n].y);
        }
    }
    field.collar->outerRadius = 2.;
    reject([&] { session.setDisplacements(all(field)); }, "invalid displacement");
    assert(session.logicalView() == after);
}

void invalidGeometry()
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(problem()), backend);
    session.setNativeInstanced(true);
    auto m = squares();
    m.displacementLimits.minimumAngleDegrees = 5.;
    m.displacementLimits.minimumAreaRatio = .05;
    session.setInstancedMesh(m);
    Displacement2D f;
    f.dx[1] = .1;
    session.setDisplacements(all(f));
    const auto trial = session.solve();
    const auto view = session.logicalView();
    const auto report = session.diagnostics().quality;
    assert(std::abs(report.minimumAreaRatio - 1.1) < 1.e-12);
    assert(std::abs(report.minimumArea - .55) < 1.e-12);
    assert(report.minimumAngleDegrees > 40. && report.minimumAngleDegrees < 45.);
    f.dx[1] = -2.;
    reject([&] { session.setDisplacements(all(f)); }, "signed area at element");
    f.dx[1] = -.96;
    reject([&] { session.setDisplacements(all(f)); }, "area ratio");
    f.dx[1] = -.94;
    reject([&] { session.setDisplacements(all(f)); }, "minimum angle");
    f.dx[1] = std::numeric_limits<double>::quiet_NaN();
    reject([&] { session.setDisplacements(all(f)); }, "invalid displacement");
    f.dx[1] = f.dx[0] = std::numeric_limits<double>::max();
    reject([&] { session.setDisplacements(all(f)); }, "nonfinite displaced node");
    assert(session.logicalView() == view && backend->hasNativeSessionResult());
    assert(session.diagnostics().quality.minimumArea == report.minimumArea);
    assert(session.acceptSolution(trial));

    // Disconnected triangles can collide while all signed areas stay positive.
    m.instances.resize(2);
    m.instances[0].seamConnections.clear();
    m.instances[1].seamConnections.clear();
    m.instances[1].transform = {0., 2., 0.};
    session.setInstancedMesh(m);
    f = {};
    f.dx[0] = -1.5;
    f.dy[0] = .3;
    reject([&] { session.setDisplacements({{1, f}}); }, "overlap between elements");
    f.dx[0] = -1.;
    f.dy[0] = 0.;
    reject([&] { session.setDisplacements({{1, f}}); }, "overlap between elements");
    m.displacements = {{1, f}};
    assert(!m.materialize().succeeded());

    auto sector = ring();
    sector.instances.resize(2);
    sector.instances.back().seamConnections.clear();
    sector.periodicClosures.push_back({0, 0, 1, 1});
    for (const auto sign : {SolverMesh::Periodicity::Periodic, SolverMesh::Periodicity::Antiperiodic}) {
        sector.periodicClosures[0].periodicity = sign;
        session.setInstancedMesh(sector);
        reject([&] { session.setDisplacements({{0, f}, {1, f}}); }, "sector cut");
    }
    auto air = ring();
    air.displacementLimits.minimumClearanceMetres = .2;
    session.setInstancedMesh(air);
    f = {};
    f.collar = Displacement2D::Collar{2., 3., .3, .4};
    session.setDisplacements(all(f));
    assert(*session.diagnostics().quality.minimumClearanceMetres == .5);
    assert(session.diagnostics().quality.maximumOffsetFraction == .5);
    for (double shift : {.81, 1., 1.1}) {
        f.collar->innerX = shift;
        f.collar->innerY = 0.;
        reject([&] { session.setDisplacements(all(f)); }, "clearance");
    }
}

InstancedMesh patch()
{
    auto m = squares();
    m.instances.resize(1);
    m.instances[0].seamConnections.clear();
    return m;
}

void radialMagnet(bool native)
{
    const auto model = [] {
        auto p = problem();
        p->LengthUnits = LengthMillimeters;
        static_cast<CMMaterialProp &>(*p->blockproplist[0]).H_c = 500.;
        auto &label = static_cast<CMBlockLabel &>(*p->labellist[0]);
        label.InCircuit = -1;
        label.x = 500.;
        label.y = 500.;
        label.MagDirFctn = "theta";
        label.magnetisationOriginMetres = CComplex(.25, .25);
        return p;
    };
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    backend->setNativeVolumeBatching(true);
    AnalysisSession session(ModelDefinition(model()), backend);
    session.setNativeInstanced(native);
    session.setInstancedMesh(patch());
    const auto initial = session.solve();
    const auto frames = session.prepared().identities.frames;
    Displacement2D d;
    d.dx[0] = 2.;
    d.dy[0] = -1.;
    session.setDisplacements({{0, d}});
    const auto moved = session.solve();
    assert(session.prepared().identities.frames != frames);
    const auto &label = session.prepared().labels.front();
    assert(label.x == 2500. && label.y == -500.);
    assert(label.magnetisationOriginMetres->re == 2.25 && label.magnetisationOriginMetres->im == -.75);

    // Independent explicit geometry and a constant direction per triangle.
    // The two original centroid offsets from (.25,.25) are (5,1)/12 and (1,5)/12.
    const double a = std::atan2(1., 5.) * 180. / std::acos(-1.);
    auto flat = patch();
    for (auto &node : flat.templates[0].localMesh.nodes) {
        node.x += 2.;
        node.y -= 1.;
    }
    flat.templates[0].localMesh.elements[1].regionAttribute = 2;
    auto prototype = label;
    prototype.MagDirFctn.clear();
    prototype.magnetisationOriginMetres.reset();
    flat.templateLabels = {{prototype, prototype}};
    flat.templateLabels[0][0].MagDir = a;
    flat.templateLabels[0][1].MagDir = 90.-a;
    AnalysisSession control(ModelDefinition(model()), std::make_shared<FSolverAnalysisBackend>());
    control.setInstancedMesh(flat);
    assert(xfemm_test::compareNodalSolutions(control.solve(), moved).passed);
    assert(initial.real->nodal.magneticVectorPotential.size() == 4);
    FPProc post;
    assert(native ? post.OpenNativeDocument(session.model().problem(), *backend) :
           post.OpenDocument(session.model().problem(), backend->solvedSolver(), backend->solvedSystem()));
    assert(post.meshelem.size() == 2);
    for (const auto &el : post.meshelem)
        assert(std::abs(el.magdir - (el.ctr.re > 2500. ? a : 90.-a)) < 1.e-10);
    if (!native)
        reject([&] { backend->writeSolution("moving.ans"); }, "moving magnetisation origin");
}

void affineAxes(bool native)
{
    const auto model = [] {
        auto p = problem();
        auto &mat = static_cast<CMMaterialProp &>(*p->blockproplist[0]);
        mat.mu_x = 5.;
        mat.mu_y = 2.;
        mat.H_c = 100.;
        return p;
    };
    auto solver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(model()), solver);
    session.setNativeInstanced(native);
    session.setInstancedMesh(patch());
    session.synchronize();
    const auto original = session.prepared().identities;
    // F = rotation(c=.8,s=.6) times diag(1.25,.75).
    Displacement2D affine;
    affine.dx[2] = -.45;
    affine.dy[1] = .75;
    affine.dy[2] = -.4;
    affine.followAffineRotation = true;
    session.setDisplacements({{0, affine}});
    const auto trial = session.solve();
    const auto &label = session.prepared().labels.at(0);
    assert(session.prepared().identities.frames != original.frames);
    assert(label.tensor.active && std::abs(label.tensor.xy - 1.44) < 1.e-12);
    assert(std::abs(label.MagDir - 36.86989764584402) < 1.e-12);

    auto explicitMesh = patch();
    for (auto &p : explicitMesh.templates[0].localMesh.nodes) {
        p.x *= 1.25;
        p.y *= .75;
    }
    explicitMesh.instances[0].transform.rotationDegrees = 36.86989764584402;
    AnalysisSession control(ModelDefinition(model()), std::make_shared<FSolverAnalysisBackend>());
    control.setInstancedMesh(explicitMesh);
    assert(xfemm_test::compareNodalSolutions(control.solve(), trial).passed);
    affine.dy[3] = .1;
    reject([&] { session.setDisplacements({{0, affine}}); }, "invalid displacement");
}

void conductors()
{
    auto m = patch();
    m.instances.emplace_back();
    m.instances.back().transform.translationXMetres = 3.;
    InstanceRegionOverride reverse;
    reverse.currentScale = -1.;
    m.instances.back().regionOverrides.push_back(reverse);
    auto a = std::make_shared<FSolverAnalysisBackend>();
    auto b = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference(ModelDefinition(problem()), a), native(ModelDefinition(problem()), b);
    reference.setInstancedMesh(m);
    native.setInstancedMesh(m);
    native.setNativeInstanced(true);
    b->setNativeStiffnessCache(true);
    b->setNativeVolumeBatching(true);
    for (double width : {1., 1.5, .75}) {
        Displacement2D d;
        d.frame = Displacement2D::Frame::Template;
        d.dx[1] = width-1.;
        native.setDisplacements({{1, d}});
        // A second explicit template for the differently sized conductor.
        auto flat = m;
        flat.templates.push_back(m.templates.front());
        flat.instances.back().templateIndex = 1;
        for (auto &node : flat.templates.back().localMesh.nodes)
            node.x *= width;
        reference.setInstancedMesh(flat);
        const auto check = xfemm_test::compareCircuitEnergySessions(reference, *a, native, *b);
        if (!check.passed)
            throw std::runtime_error(check.message);
        for (const auto &solver : {a, b}) {
            const auto &s = solver->solvedSolver();
            const auto density = [&](int i) {
                return s.circproplist.at(s.labellist.at(i).InCircuit).J.re * 1.e6;
            };
            assert(std::abs(density(0)-20.) < 1.e-10);
            assert(std::abs(density(1)*width+20.) < 1.e-10);
        }
    }
    assert(b->nativeOrderingBuildCount() == 1);
}

void physics()
{
    for (bool native : {false, true}) {
        radialMagnet(native);
        affineAxes(native);
    }
    conductors();
}
} // namespace

int main()
{
    try {
        cartesian();
        shapeModes();
        partitionShift();
        airLayer();
        invalidGeometry();
        physics();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
