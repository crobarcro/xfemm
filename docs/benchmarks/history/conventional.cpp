// Common denominator of the pre-#64 and current session APIs. No solver
// sources are included here. The same driver links to each tree's libraries.
#include "AnalysisSession.h"
#include "CBoundaryProp.h"
#include "FSolverAnalysisBackend.h"
#include "FemmReader.h"
#include "TangleMesherBackend.h"
#include "fpproc.h"
#include "linsolve/backend_factory.h"
#include <chrono>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <stdexcept>

using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

int main(int argc, char **argv) try
{
    if (argc != 5 || femm::default_backend_kind() != femm::BackendKind::Legacy)
        throw std::runtime_error("expected legacy driver DRAWING OUTPUT_STEM 60|360 raw|measure");
    const std::string stem(argv[2]);
    const bool ring = std::string(argv[3]) == "360";
    const bool raw = std::string(argv[4]) == "raw";
    if ((!ring && std::string(argv[3]) != "60") || (!raw && std::string(argv[4]) != "measure"))
        throw std::runtime_error("invalid control");
    std::ofstream fields(stem + ".bin", std::ios::binary), audit(stem + ".age");
    fields.exceptions(std::ios::failbit | std::ios::badbit);
    audit.exceptions(std::ios::failbit | std::ios::badbit);
    audit << std::setprecision(17);
    const auto start = Clock::now();
    auto model = std::make_unique<femm::FemmProblem>(femm::FileType::MagneticsFile);
    {
        std::shared_ptr<femm::FemmProblem> view(model.get(), [](femm::FemmProblem *) {});
        femm::MagneticsReader reader(view, std::cerr);
        if (reader.parse(argv[1]) != femm::F_FILE_OK)
            throw std::runtime_error("invalid FEM file");
    }
    auto backend = std::make_shared<femm::FSolverAnalysisBackend>();
    femm::AnalysisSession session(femm::ModelDefinition(std::move(model)),
                                 std::make_shared<fmesher::TangleMesherBackend>(), backend);
    const auto meshStart = Clock::now();
    const auto mesh = session.ensureMesh();
    const double meshTime = seconds(meshStart);
    session.synchronize();
    const auto &problem = session.model().problem();
    std::string gap;
    for (const auto &p : problem.lineproplist) {
        const auto &b = dynamic_cast<const femm::CMBoundaryProp &>(*p);
        if (b.BdryFormat == 6 || b.BdryFormat == 7)
            gap = b.BdryName;
    }
    if (gap.empty() || problem.Precision != 1.e-12 || problem.circproplist.size() != 3)
        throw std::runtime_error("wrong machine");
    const double setup = seconds(start);
    // Match the three-phase schedule in instanced_solver_benchmark --matched.
    const double schedule[][4] = {{5.,1.25,-.625,-.625}, {5.25,1.25,-.625,-.625},
        {11.25,1.25,-.625,-.625}, {11.25,5.,-2.5,-2.5}, {11.25,-1.25,.5,.25}, {11.25,0.,0.,0.}};
    int i = 0;
    for (const auto &step : schedule) {
        const auto begin = Clock::now();
        session.setAirGapAngle(session.model().airGap(gap), step[0], 0.);
        for (int j = 0; j < 3; ++j)
            session.setCircuitCurrent(session.model().circuit(std::to_string(j+1)), step[j+1]);
        const auto solveStart = Clock::now();
        const auto trial = session.solve();
        const double solve = seconds(solveStart);
        const auto postStart = Clock::now();
        FPProc post;
        const auto &field = trial.real.value().nodal;
        const auto &solver = backend->solvedSolver();
        double torque = 0.;
        CComplex fx = 0., fy = 0.;
        if (!post.OpenDocument(problem, solver, backend->solvedSystem()) ||
            post.gapDCTorqueIntegral(gap, torque) != FPProcError::NoError ||
            (ring && post.gapDCForceIntegral(gap, fx, fy) != FPProcError::NoError))
            throw std::runtime_error("AGE output failed");
        double flux[3] = {}, voltage[3] = {};
        const bool mapped = post.circproplist.size() == 3;
        // The raw expansion exposes internal circuits. Do not call the old
        // linkage routine on a parent without any member labels.
        if (!mapped && !raw)
            throw std::runtime_error("internal circuits leaked");
        if (mapped) {
            for (int j = 0; j < 3; ++j) {
                const auto &c = post.circproplist.at(j);
                if (c.CircName != std::to_string(j+1) || abs(c.Amps-CComplex(step[j+1])) >= 1.e-12)
                    throw std::runtime_error("wrong circuit state");
                flux[j] = post.GetFluxLinkage(j).re;
                voltage[j] = post.GetVoltageDrop(j).re;
            }
        }
        const double postTime = seconds(postStart);
        const double point = seconds(begin);
        if (backend->orderingCount() != 1 || backend->topologyImportCount() != 1 ||
            solver.agelist.size() != 1 || backend->solveCount() != std::size_t(i+1))
            throw std::runtime_error("wrong session state");
        const auto &age = solver.agelist.front();
        audit << i << ' ' << age.InnerAngle << ' ' << age.OuterAngle << ' ' << age.InnerShift
              << ' ' << age.OuterShift << ' ' << age.quadNode.size() << '\n';
        for (const auto &q : age.quadNode)
            audit << q.n0 << ' ' << q.n1 << ' ' << q.n2 << ' ' << q.n3 << ' '
                  << q.w0 << ' ' << q.w1 << ' ' << q.w2 << ' ' << q.w3 << '\n';
        if (!i) {
            std::ofstream elements(stem + ".tri", std::ios::binary);
            elements.exceptions(std::ios::failbit | std::ios::badbit);
            for (const auto &e : post.meshelem) {
                const int indices[] = {e.p[0],e.p[1],e.p[2],e.lbl,e.blk};
                elements.write(reinterpret_cast<const char *>(indices), sizeof(indices));
            }
            elements.close();
        }
        const auto write = [&](const std::vector<double> &v) {
            if (v.size() != mesh->nodes.size()) throw std::runtime_error("wrong node count");
            fields.write(reinterpret_cast<const char *>(v.data()), v.size()*sizeof(double));
        };
        if (!i) { write(field.x); write(field.y); }
        write(field.magneticVectorPotential);
        std::cout << std::setprecision(17) << "qualification point=" << i
                  << " nodes=" << mesh->nodes.size() << " triangles=" << mesh->elements.size()
                  << " circuits=" << post.circproplist.size() << " angle_deg=" << step[0]
                  << " mesh_s=" << (i ? 0. : meshTime) << " setup_s=" << (i ? 0. : setup)
                  << " point_s=" << point << " solve_s=" << solve << " post_s=" << postTime
                  << " torque=" << torque << " fx=" << fx.re << " fy=" << fy.re;
        if (mapped)
            for (int j = 0; j < 3; ++j)
                std::cout << " name" << j << "=" << j+1 << " " << "ABC"[j] << "=" << step[j+1]
                          << " current" << j << "=" << post.circproplist[j].Amps.re
                          << " flux" << j << "=" << flux[j] << " voltage" << j << "=" << voltage[j];
        std::cout << std::endl;
        ++i;
    }
    fields.close();
    audit.close();
    return 0;
} catch (const std::exception &e) {
    std::cerr << "historical benchmark failed: " << e.what() << '\n';
    return 1;
}
