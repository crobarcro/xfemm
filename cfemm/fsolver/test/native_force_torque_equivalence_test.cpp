#include "NativeForceTorqueEquivalence.h"

#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"
#include "fpproc.h"
#include "FemmReader.h"
#include "TangleMesherBackend.h"
#include "CBlockLabel.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "CPointProp.h"
#include "mesh/InstancedMesh.h"
#include "mesh/PlanarLoad.h"
#include "mesh/LogicalMeshView.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace femm;
using namespace femm::mesh;

const double pi = std::acos(-1.0);
const double coilOffsetX = 0.5; // metres; creates nonzero torque about global origin

void check(bool condition, const std::string &label)
{
    if (!condition) throw std::runtime_error(label);
}

std::unique_ptr<FemmProblem> coilProblem()
{
    auto p = std::make_unique<FemmProblem>(FileType::MagneticsFile);
    p->LengthUnits = femm::LengthMeters; // Dimensions and depth are specified in metres.
    p->Depth = 0.15;
    p->Precision = 1e-9;

    const double b = 0.15;
    for (double sign : {-1., 1.}) {
        auto fixed = std::make_unique<CMPointProp>();
        fixed->PointName = sign > 0 ? "A_top" : "A_bottom";
        fixed->A = b * sign * 1.25;
        p->nodeproplist.push_back(std::move(fixed));
    }
    auto coil = std::make_unique<CMMaterialProp>();
    coil->BlockName = "coil";
    coil->mu_x = coil->mu_y = 1.;
    p->blockproplist.push_back(std::move(coil));
    auto air = std::make_unique<CMMaterialProp>();
    air->BlockName = "air";
    air->mu_x = air->mu_y = 1.;
    p->blockproplist.push_back(std::move(air));

    auto circuit = std::make_unique<CMCircuit>();
    circuit->CircName = "drive";
    circuit->CircType = 1;
    circuit->Amps = 3.;
    p->circproplist.push_back(std::move(circuit));
    auto label = std::make_unique<CMBlockLabel>();
    label->BlockType = 0;
    label->BlockTypeName = "coil";
    label->InCircuit = 0;
    label->Turns = 4;
    label->x = coilOffsetX;
    p->labellist.push_back(std::move(label));
    auto background = std::make_unique<CMBlockLabel>();
    background->BlockType = 1;
    background->BlockTypeName = "air";
    background->InCircuit = -1;
    background->Turns = 0;
    background->x = coilOffsetX + 0.6;
    p->labellist.push_back(std::move(background));
    return p;
}

// A magnetically driven central coil, an annular air buffer, and an outer
// Dirichlet rectangle imposing A=B_x*y. The two air rings isolate the coil
// from the boundary and allow a valid FEMM weighted-stress mask.
// The coil is centred within its own air buffer but offset from the global
// origin, so self-field force cancels while both force and torque are nonzero;
// the imposed uniform field creates an independent nonzero force prediction.
InstancedMesh biasedCoil()
{
    SolverMesh mesh;
    for (double half : {0.25, 0.75, 1.25}) {
        const int markerBottom = half == 1.25 ? 2 : 0;
        const int markerTop = half == 1.25 ? 3 : 0;
        mesh.nodes.push_back({coilOffsetX-half, -half, markerBottom});
        mesh.nodes.push_back({coilOffsetX+half, -half, markerBottom});
        mesh.nodes.push_back({coilOffsetX+half,  half, markerTop});
        mesh.nodes.push_back({coilOffsetX-half,  half, markerTop});
    }
    mesh.elements.push_back({{{0, 1, 2}}, 1});
    mesh.elements.push_back({{{0, 2, 3}}, 1});
    for (MeshIndex layer = 0; layer < 2; ++layer) {
        const MeshIndex a = 4 * layer;
        const MeshIndex b = a + 4;
        for (MeshIndex i = 0; i < 4; ++i) {
            const MeshIndex j = (i + 1) % 4;
            mesh.elements.push_back({{{a+i, b+i, b+j}}, 2});
            mesh.elements.push_back({{{a+i, b+j, a+j}}, 2});
        }
    }
    // Cuthill--McKee in the materialized solver uses the supplied edge list
    // to determine its bandwidth. A hand-authored mesh must contain *all*
    // triangle edges, not only boundary segments; otherwise SetValue can
    // silently miss out-of-band couplings for nonzero Dirichlet conditions.
    std::set<std::pair<MeshIndex, MeshIndex>> edges;
    for (const auto &element : mesh.elements) {
        for (std::size_t side = 0; side < 3; ++side) {
            const auto a = element.nodes[side];
            const auto b = element.nodes[(side + 1) % 3];
            edges.insert(std::minmax(a, b));
        }
    }
    for (const auto &edge : edges)
        mesh.edges.push_back({edge.first, edge.second, 0});

    MeshTemplate templateMesh;
    templateMesh.localMesh = std::move(mesh);
    InstancedMesh result;
    result.templates.push_back(std::move(templateMesh));
    result.instances.push_back({});
    return result;
}

struct Pair {
    std::shared_ptr<FSolverAnalysisBackend> refBackend =
        std::make_shared<FSolverAnalysisBackend>();
    std::shared_ptr<FSolverAnalysisBackend> nativeBackend =
        std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference;
    AnalysisSession native;

    Pair(std::unique_ptr<FemmProblem> refProblem,
         std::unique_ptr<FemmProblem> nativeProblem, const InstancedMesh &instanced)
        : reference(ModelDefinition(std::move(refProblem)), refBackend),
          native(ModelDefinition(std::move(nativeProblem)), nativeBackend)
    {
        reference.setInstancedMesh(instanced);
        native.setInstancedMesh(instanced);
        native.setNativeInstanced(true);
    }
};

// Integrate a known pair of adjacent harmonics directly. Both components
// and both moments are nonzero, so mixed axes and lever-arm signs matter.
void circularLoad()
{
    FPProc post;
    post.Frequency = 0.;
    post.Depth = .08;
    post.agelist.emplace_back();
    auto &a = post.agelist.back();
    a.BdryName = "control";
    a.ri = .049;
    a.ro = .051;
    a.agc = CComplex(.004, -.007);
    a.totalArcLength = 360.;
    CComplex rc[]{0., .4, .15}, rs[]{0., .23, -.11};
    CComplex tc[]{0., -.1, .31}, ts[]{0., .16, .21};
    a.nn = 3;
    a.brc = rc;
    a.brs = rs;
    a.btc = tc;
    a.bts = ts;
    double t;
    CComplex fx, fy;
    check(post.gapDCForceIntegral("control", fx, fy) == FPProcError::NoError &&
          post.gapDCTorqueIntegral("control", t) == FPProcError::NoError, "AGE load unavailable");
    const PlanarLoad load{fx.re, fy.re, t, a.agc.re, a.agc.im};
    double x = 0., y = 0., origin = 0., centre = 0.;
    for (int j = 0; j < 256; ++j) {
        const double theta = 2*pi*j/256, c = std::cos(theta), s = std::sin(theta);
        const double br = .4*c + .23*s + .15*std::cos(2*theta) - .11*std::sin(2*theta);
        const double bt = -.1*c + .16*s + .31*std::cos(2*theta) + .21*std::sin(2*theta);
        const double factor = post.Depth * .05 * (2*pi/256) / (4*pi*1.e-7);
        const double dx = factor * (.5*(br*br-bt*bt)*c - br*bt*s);
        const double dy = factor * (.5*(br*br-bt*bt)*s + br*bt*c);
        x += dx;
        y += dy;
        origin += (.004+.05*c)*dy - (-.007+.05*s)*dx;
        centre += .05*(c*dy-s*dx);
    }
    check(std::hypot(load.fx-x, load.fy-y) < 1.e-7 && std::abs(t-centre) < 1.e-8 &&
          std::abs(load.about(0.,0.).torque-origin) < 1.e-8 && std::abs(origin-centre) > .1,
          "incorrect AGE force or moment reference");
    post.agelist.clear();
}

void biasedCoilForce()
{
    auto mesh = biasedCoil();
    Pair fixture(coilProblem(), coilProblem(), mesh);

    xfemm_test::ForceTorqueOptions opt;
    opt.selectedLabels = {0};
    opt.compareLorentz = true;
    opt.compareWeightedStress = true;
    opt.requireNonzeroLorentz = true;
    opt.requireNonzeroWeightedStress = true;
    opt.baseline.field.maximumRelativeResidual = 1e-3;
    auto result = xfemm_test::compareForceTorqueSessions(
        fixture.reference, *fixture.refBackend,
        fixture.native, *fixture.nativeBackend, opt);
    if (!result.passed) {
        const auto view = fixture.native.logicalView();
        const auto &m = fixture.refBackend->solvedSolver().meshnode;
        const auto &refA = fixture.refBackend->solvedSystem().rhs();
        const auto &nativeA = fixture.nativeBackend->solvedSystem().rhs();
        const auto ordering = view->cuthillMcKeeOrdering();
        std::cerr << "biased coil G5.4 per-node diagnostic: " << result.message << '\n';
        for (std::size_t i = 0; i < view->nodeCount(); ++i) {
            double x = 0, y = 0;
            view->nodeCoordinates(i, x, y);
            std::size_t j = 0;
            for (; j < m.size(); ++j)
                if (std::hypot(m[j].x / 100. - x, m[j].y / 100. - y) < 1e-8) break;
            std::cerr << "logical=" << i << " xy=" << x << "," << y
                      << " raw_marker=" << view->nodeBoundaryMarker(i)
                      << " reference=" << (j < m.size() ? refA[j] : -999.)
                      << " native=" << nativeA[ordering[i]] << '\n';
        }
    }
    check(result.passed, "biased coil: " + result.message);
    check(fixture.native.materializationCount() == 0,
          "biased coil: native solver materialized a mesh");
    check(fixture.refBackend->solveCount() == 1 &&
          fixture.nativeBackend->nativeSolveCount() == 1,
          "biased coil: both paths must solve exactly once");
    // The externally imposed uniform Bx=0.15 T acts on a 3A*4turn
    // current through a 0.15m-depth planar domain:
    // F_y = Bx * I * N * Depth = 0.27 N. The self-field part integrates
    // to zero on the symmetric coil (allow finite-mesh numerical error).
    const double expectedFy = 0.15 * 3. * 4. * 0.15;
    check(std::abs(result.reference.lorentzFy - expectedFy) < 0.03,
          "biased coil: wrong analytical Lorentz force: " +
          std::to_string(result.reference.lorentzFy));
    check(std::abs(result.reference.lorentzFx) < 0.03,
          "biased coil: unexpected lateral Lorentz force");
    // The coil centre is offset by +0.5 m in x, creating a known torque
    // about the common global origin without changing the uniform field.
    const double expectedTorque = coilOffsetX * expectedFy;
    check(std::abs(result.reference.lorentzTorque - expectedTorque) < 0.03,
          "biased coil: wrong analytical torque: " +
          std::to_string(result.reference.lorentzTorque));
    check(std::abs(result.reference.stressFy) > 1e-5 ||
          std::abs(result.reference.stressFx) > 1e-5,
          "biased coil: weighted stress reported a vacuous zero");
    std::cout << "G5.4 biased coil " << result.message
              << " expected_Lorentz_Fy_N=" << expectedFy << '\n';

    // A distinct test-side field must change the measured Lorentz load;
    // otherwise two zero/borrowed-result comparisons would pass vacuously.
    const auto &rhs = fixture.refBackend->solvedSystem().rhs();
    std::vector<double> changed(rhs.begin(), rhs.end());
    for (double &a : changed) a *= 1.1;
    const auto altered = xfemm_test::measureForceTorque(
        fixture.reference.model().problem(),
        fixture.refBackend->solvedSolver(), fixture.refBackend->solvedSolver(),
        changed, opt);
    check(std::abs(altered.lorentzFy - result.reference.lorentzFy) > 1e-3,
          "biased coil: Lorentz integral ignores the supplied nodal field");

    opt.selectedLabels = {5000};
    bool rejected = false;
    try {
        (void)xfemm_test::measureForceTorque(
            fixture.reference.model().problem(),
            fixture.refBackend->solvedSolver(), fixture.refBackend->solvedSolver(),
            changed, opt);
    } catch (const std::invalid_argument &) {
        rejected = true;
    }
    check(rejected, "invalid force selection was not rejected");
}

std::unique_ptr<FemmProblem> loadBenchmark(const std::string &path)
{
    auto problem = std::make_unique<FemmProblem>(FileType::MagneticsFile);
    auto borrowed = std::shared_ptr<FemmProblem>(problem.get(), [](FemmProblem *) {});
    MagneticsReader reader(borrowed, std::cerr);
    if (reader.parse(path) != F_FILE_OK)
        throw std::runtime_error("could not load G5.4 AGE benchmark: " + path);
    return problem;
}

// The established FEMM anti-periodic AGE benchmark's torque is sin(theta)
// N m to within 0.02 N m, independent of the native/materialized comparison.
// Use one template of the real benchmark mesh here to avoid redraw effects;
// multi-tile machine coverage is reserved for G5.5.
void ageTorque(const std::string &path)
{
    auto source = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession meshing(ModelDefinition(loadBenchmark(path)),
                            std::make_shared<fmesher::TangleMesherBackend>(), source);
    auto mesh = meshing.ensureMesh();
    check(mesh && !mesh->nodes.empty() && !mesh->airGaps.empty(),
          "G5.4 benchmark mesh lacks an AGE");
    MeshTemplate prototype;
    prototype.localMesh = *mesh;
    InstancedMesh instanced;
    instanced.templates.push_back(std::move(prototype));
    instanced.instances.push_back({});

    Pair fixture(loadBenchmark(path), loadBenchmark(path), instanced);
    xfemm_test::ForceTorqueOptions opt;
    opt.airGapBoundary = "AGE";
    opt.requireNonzeroAirGapTorque = true;
    opt.absoluteTorqueTolerance = 1e-5;
    opt.relativeTorqueTolerance = 2e-3;
    opt.baseline.requireNonzeroLinkage = false; // permanent-magnet model, no circuits
    opt.baseline.field.nodal.absoluteTolerance = 1e-5;
    opt.baseline.field.nodal.relativeTolerance = 1e-5;
    opt.baseline.field.maximumRelativeResidual = 2e-2;
    opt.baseline.field.residualAgreementTolerance = 1e-4;
    opt.baseline.field.matrixRelativeTolerance = 1e-5;
    opt.baseline.field.fieldRelativeTolerance = 1e-4;
    opt.baseline.field.hRelativeTolerance = 1e-4;

    for (double angle : {15., 30., 70.}) {
        fixture.reference.setAirGapAngle(fixture.reference.model().airGap("AGE"), angle, 0.);
        fixture.native.setAirGapAngle(fixture.native.model().airGap("AGE"), angle, 0.);
        const auto result = xfemm_test::compareForceTorqueSessions(
            fixture.reference, *fixture.refBackend,
            fixture.native, *fixture.nativeBackend, opt);
        check(result.passed, "AGE at " + std::to_string(angle) + ": " + result.message);
        FPProc productionPost;
        check(productionPost.OpenNativeDocument(fixture.native.model().problem(),
                                                *fixture.nativeBackend),
              "could not open a production native AGE result");
        double nativeTorque = 0.;
        check(productionPost.gapDCTorqueIntegral("AGE", nativeTorque) == FPProcError::NoError &&
              std::abs(nativeTorque - result.native.airGapTorque) < 1e-10,
              "production native AGE postprocessing disagrees with the same-mesh oracle");

        const double analytic = std::sin(angle * pi / 180.);
        check(std::abs(result.reference.airGapTorque - analytic) < 0.02,
              "AGE analytical torque: angle=" + std::to_string(angle) +
              " expected=" + std::to_string(analytic) +
              " actual=" + std::to_string(result.reference.airGapTorque));
        check(fixture.native.materializationCount() == 0,
              "G5.4 AGE native path unexpectedly materialized");
        std::cout << "G5.4 AGE angle=" << angle << ' ' << result.message
                  << " analytical_torque_Nm=" << analytic << '\n';
    }
    bool rejected = false;
    try {
        fixture.nativeBackend->writeSolution("native_output_not_supported.ans");
    } catch (const std::logic_error &) {
        rejected = true;
    }
    check(rejected, "native .ans export must report that it is not supported");
    check(fixture.nativeBackend->nativeSolveCount() == 3 &&
          fixture.refBackend->solveCount() == 3,
          "G5.4 AGE expected exactly three solves on each path");
    check(fixture.native.viewGenerationCount() == 1,
          "G5.4 AGE angle changes rebuilt the native mesh");
}

} // namespace

int main(int argc, char **argv)
{
    if (argc != 2) {
        std::cerr << "usage: native_force_torque_equivalence_test AGE_fixture.fem\n";
        return 2;
    }
    try {
        circularLoad();
        biasedCoilForce();
        ageTorque(argv[1]);
        std::cout << "G5.4 native force and torque equivalence passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "G5.4 FAILED: " << e.what() << '\n';
        return 1;
    }
}
