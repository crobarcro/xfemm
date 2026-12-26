// Public session contract shared with the Python and MEX motion tests.
#include "NonlinearMotionCheck.h"
#include "TiledModelJson.h"

#include <fstream>
#include <sstream>

using namespace femm;
using xfemm_test::requireMotion;

namespace {

void roundTrip(const char *file)
{
    std::ifstream input(file);
    std::ostringstream source;
    source << input.rdbuf();
    tiled::TiledModel model, copy;
    std::vector<tiled::TiledDiagnostic> errors;
    requireMotion(tiled::loadTiledModelJson(source.str(), model, errors), "cannot load v1 model");
    const auto canonical = tiled::saveTiledModelJson(model);
    requireMotion(tiled::loadTiledModelJson(canonical, copy, errors) &&
                  tiled::saveTiledModelJson(copy) == canonical, "unstable v2 serialization after v1 import");
}

void annular(const char *file, bool outer)
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    auto s = AnalysisSession::fromTiledModelFile(file, backend);
    s->setNativeInstanced(true);
    s->setNativeWarmStart(true);
    backend->setTemplateOrdering(true);
    const auto gap = s->model().airGap("band");
    s->makeConformingGap(gap,s->model().material("air"),2,outer);
    s->setCircuitCurrent(s->model().circuit("field"),60.);
    s->setCircuitCurrent(s->model().circuit("armature"),36.);
    s->setCircuitCurrent(s->model().circuit("slot"),31.);
    const double inner = .04001, outside = .04790;
    const auto move = [&](double dx, double dy, bool seed, double degrees=0.) {
        s->setAnnularDisplacement(inner,outside,dx,dy,outer,seed,degrees);
    };
    move(0.,0.,false);
    const auto reference = s->solve();
    const auto original = s->logicalView();
    requireMotion(original->airGaps().empty(), "bridge left an active gap");
    move(.0003,-.0002,true);
    const auto first = s->solve();
    bool stale = false;
    try { s->validateTrial(reference); } catch (const std::invalid_argument &) { stale = true; }
    requireMotion(stale && backend->nativeSolveReport().first.seedUsed &&
                  backend->nativeOrderingBuildCount() == 1, "missing displaced seed or stale trial");
    const auto displaced = s->logicalView();
    const auto &instances = s->instancedMesh()->instances;
    for (std::size_t i=0; i+1<instances.size(); ++i) {
        const auto &nodes = s->instancedMesh()->templates.at(instances[i].templateIndex).localMesh.nodes;
        for (std::size_t j=0; j<nodes.size(); ++j) {
            double x,y,u,v;
            original->nodeCoordinates(original->nodeFor(i,j),x,y);
            displaced->nodeCoordinates(displaced->nodeFor(i,j),u,v);
            const auto r = std::hypot(x,y);
            if (inner < r && r < outside) continue;
            const bool moving = (r > outside) == outer;
            requireMotion(std::hypot(u-x-(moving ? .0003 : 0.),v-y+(moving ? .0002 : 0.)) < 1.e-12,
                          "incorrect rigid side");
        }
    }
    for (int i=0; i<7; ++i) {
        bool rejected = false;
        try {
            if (i==0) move(.01,0.,true,3.);
            if (i==1) s->setAnnularDisplacement(.03,outside,0.,0.,outer);
            if (i==2) s->setAirGapAngle(gap,1.,0.);
            if (i==3) s->setAnnularDisplacement(.001,.003,.0003,0.,outer);
            if (i==4) s->setMaterialProperty(s->model().material("air"),MaterialProperty::Coercivity,1.);
            if (i==5) s->addInstanceRegionOverride(instances.size()-1,{});
            if (i==6) s->setInstanceRegionOverrides(instances.size()-1,{{}});
        } catch (const std::exception &) { rejected = true; }
        requireMotion(rejected && s->logicalView()==displaced, "bad movement changed geometry");
        s->validateTrial(first);
    }
    move(.0003,-.0002,true,7.);
    s->solve();
    requireMotion(!backend->nativeSolveReport().first.seedUsed, "angular re-pairing imported old seed");
    move(.0003,-.0002,false);
    const auto cold = s->solve();
    requireMotion(!backend->nativeSolveReport().first.seedUsed, "cold control used seed");
    const auto &a = first.real->nodal.magneticVectorPotential;
    const auto &b = cold.real->nodal.magneticVectorPotential;
    requireMotion(a.size()==b.size(), "changed nodal count");
    for (std::size_t j=0; j<a.size(); ++j)
        requireMotion(std::abs(a[j]-b[j]) < 1.e-8, "warm and cold fields differ");
    move(0.,0.,false);
    requireMotion(s->logicalView()->identities().geometry==original->identities().geometry,
                  "round trip changed geometry");
}

void motion(const char *file)
{
    using Path = xfemm_test::NewtonPath;
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    auto s = AnalysisSession::fromTiledModelFile(file, backend);
    requireMotion(!s->nativeInstanced() && !s->solveParameters().nativeWarmStart &&
                  s->nativeSolver() == "ordinary", "changed v1 defaults");
    s->setNativeInstanced(true);
    s->setNativeWarmStart(true);
    backend->setTemplateOrdering(true);
    const auto gap = s->model().airGap("band");
    const AnalysisSession::RotorMotion pose{.04001, .04299, 0., -.0002, .0003, 0., .00012, 17.};
    s->setEccentricPosition(gap, pose, 13.125);
    s->setCircuitCurrent(s->model().circuit("field"), 60.);
    s->setCircuitCurrent(s->model().circuit("armature"), 36.);
    s->setCircuitCurrent(s->model().circuit("slot"), 31.);
    const std::vector<double> amps{60., 36., 31.};
    FPProc post;
    const auto reference = xfemm_test::solveMotion(*s, *backend, Path::Ordinary, "ordinary",
        "oval", false, "band", amps, nullptr, post);
    const double peak = backend->nativeSolveReport().first.peakIsotropicB;
    requireMotion(std::isfinite(peak) && peak >= reference.peak - 1.e-8,
                  "Newton report missed the converged steel field");
    const auto &load = reference.load;
    requireMotion(std::abs(load.fx - .92310161) < 1.e-5 && std::abs(load.fy - 2.74257021) < 1.e-5 &&
                  std::abs(load.torque + 7.17401174) < 1.e-5, "unexpected signed AGE load");

    struct Option { const char *name, *partition; Path path; };
    for (const auto &o : {Option{"newton", "panels", Path::Exact}, Option{"newton", "global", Path::Exact},
                          Option{"hybrid", "global", Path::Hybrid}, Option{"lagged", "panels", Path::Lagged}}) {
        s->setNativeSolver(o.name, o.partition, "air");
        FPProc field;
        const auto trial = xfemm_test::solveMotion(*s, *backend, o.path, o.name, "oval", false,
                                                    "band", amps, &reference, field);
        requireMotion(backend->nativeStatistics().assemblies > 1, "missing nonlinear updates");
        try {
            s->setNativeSolver("explicit");
            throw std::runtime_error("accepted linear recovery on nonlinear steel");
        } catch (const std::invalid_argument &) {
            requireMotion(s->nativeSolver() == o.name && s->nativePartition() == o.partition &&
                          backend->hasNativeSessionResult(), "rejected solver edit lost the trial");
        }
        xfemm_test::rejectMotion(*s, *backend, "band", pose, trial);
        FPProc repeat;
        xfemm_test::solveMotion(*s, *backend, o.path, o.name, "repeat", true,
                                "band", amps, &reference, repeat);
        requireMotion(backend->nativeStatistics().assemblies == 1, "lost converged seed");
    }
    s->setNativeSolver("newton");
    s->solve();
    s->setCircuitCurrent(s->model().circuit("slot"), 32.);
    const auto trial = s->solve();
    requireMotion(backend->nativeSolveReport().first.seedUsed && !backend->nativeStatistics().coldRetry,
                  "current change lost an eligible seed");
    try {
        s->acceptSolution(trial);
        throw std::runtime_error("Newton accepted an unsupported initial state");
    } catch (const std::invalid_argument &) {
        requireMotion(!s->solveParameters().initialState, "accepted state leaked");
    }
    auto moved = pose;
    moved.staticY = 0.;
    s->setEccentricPosition(gap, moved, 15.);
    s->solve();
    requireMotion(!backend->nativeSolveReport().first.seedUsed &&
                  backend->nativeOrderingBuildCount() == 1, "geometry reused a seed or reordered the mesh");
    s->setNativeSolver("ordinary");
    s->setNativeInstanced(false);
}

} // namespace

int main(int argc, char **argv)
try {
    if (argc != 4) throw std::invalid_argument("expected motion, ring and machine fixtures");
    for (int i = 1; i < argc; ++i) roundTrip(argv[i]);
    annular(argv[1],false);
    annular(argv[1],true);
    motion(argv[1]);
    return 0;
} catch (const std::exception &e) {
    std::cerr << "native options: " << e.what() << '\n';
    return 1;
}
