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
    motion(argv[1]);
    return 0;
} catch (const std::exception &e) {
    std::cerr << "native options: " << e.what() << '\n';
    return 1;
}
