// Geometry and field checks run in Release builds as well.
#ifdef NDEBUG
#undef NDEBUG
#endif
#include "NativeCircuitEnergyEquivalence.h"
#include "CPointProp.h"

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
} // namespace

int main()
{
    try {
        cartesian();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
