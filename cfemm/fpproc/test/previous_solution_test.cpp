#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"
#include "MesherBackend.h"
#include "CBlockLabel.h"
#include "CPointProp.h"
#include "femmconstants.h"
#include "fpproc.h"
#include "fsolver.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace {
using namespace femm;

void near(double actual, double expected, const char *name)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-7 * (1 + std::abs(expected)))
        throw std::runtime_error(std::string(name) + " expected " + std::to_string(expected) +
                                 ", got " + std::to_string(actual));
}

// Unit square away from the symmetry axis. Prescribe the four corners and
// leave the centre free so the second solve also exercises assembly.
class Square final : public fmesher::MesherBackend {
public:
    const char *name() const override { return "Square"; }
    femm::mesh::MeshResult mesh(FemmProblem &problem, const femm::mesh::MeshingRequest &) override
    {
        femm::mesh::MeshResult result;
        result.status = femm::mesh::MeshStatus::Success;
        result.mesh.nodes = {{1,0,2}, {2,0,3}, {2,1,4}, {1,1,5}, {1.5,0.5,0}};
        // Present the same mesh with different numbering for the second solve.
        if (!problem.previousSolutionFile.empty()) {
            auto first = result.mesh.nodes.begin();
            std::rotate(first, first + 1, first + 4);
        }
        for (std::size_t i = 0; i < 4; ++i) {
            result.mesh.elements.push_back({{{i,(i+1)%4,4}},1});
            result.mesh.edges.push_back({i,(i+1)%4,0});
            result.mesh.edges.push_back({i,4,0});
        }
        return result;
    }
};

std::unique_ptr<FemmProblem> model(bool axi, int mode, const std::string &previous)
{
    auto problem = std::make_unique<FemmProblem>(FileType::MagneticsFile);
    problem->LengthUnits = LengthMeters;
    problem->problemType = axi ? AXISYMMETRIC : PLANAR;
    problem->previousSolutionFile = previous;
    problem->PrevType = mode;
    problem->Precision = 1e-11;
    const bool bias = previous.empty();
    for (int i = 0; i < 4; ++i) {
        const double x = i == 1 || i == 2 ? 2. : 1.;
        const double y = i >= 2 ? 1. : 0.;
        auto point = std::make_unique<CMPointProp>();
        point->PointName = std::to_string(i);
        // Planar bias B=(0.54,0.72) tests the off-diagonal tensor term.
        // In axisymmetry A_phi = B_z r / 2 gives uniform axial flux.
        point->A = axi ? x * (bias ? 0.45 : 0.05) : (bias ? 0.54*y - 0.72*x : 0.1*y);
        problem->nodeproplist.push_back(std::move(point));
    }
    auto steel = std::make_unique<CMSolverMaterialProp>();
    steel->BlockName = "steel";
    steel->LamFill = 0.9;
    steel->Bdata = {0., 0.5, 1., 1.5, 2.};
    steel->Hdata = {0., 100., 250., 600., 1500.};
    steel->BHpoints = 5;
    problem->blockproplist.push_back(std::move(steel));
    auto label = std::make_unique<CMBlockLabel>();
    label->BlockType = 0;
    label->BlockTypeName = "steel";
    label->InCircuit = -1;
    label->x = 1.5;
    label->y = 0.25;
    problem->labellist.push_back(std::move(label));
    return problem;
}

void solve(bool axi, int mode, const std::string &previous, const std::string &name)
{
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(model(axi, mode, previous)), std::make_shared<Square>(), backend);
    session.solve();
    const auto &problem = session.model().problem();
    if (!problem.saveFEMFile(name + ".fem")) throw std::runtime_error("writing problem failed");
    backend->writeSolution(name + ".ans");
    if (previous.empty()) return;

    FPProc memory, file;
    const auto &solver = backend->solvedSolver();
    if (!memory.OpenDocument(problem, solver, backend->solvedSystem()) || !file.OpenDocument(name + ".ans"))
        throw std::runtime_error("opening solution failed");

    // Resolve B into parallel and perpendicular components independently
    // of FPProc's tensor inversion, using the once-prepared solver curve.
    const CMMaterialProp &curve = solver.blockproplist.at(0);
    const double secant = curve.GetH(0.9) / 0.9;
    const double tangent = Re(curve.GetdHdB(0.9));
    const double parallel = mode == 1 ? tangent : secant;
    const double hx = mode ? 0.1 * (0.36*parallel + 0.64*secant) : curve.GetH(0.1);
    const double hy = mode ? 0.1 * 0.48 * (parallel - secant) : 0.;
    if (mode) {
        const auto &element = solver.meshele.at(0);
        const double expectedH = axi ? 0.1*parallel : hx;
        near(0.1 / (muo * (axi ? element.mu2 : element.mu1).re), expectedH, "assembled H");
    }
    for (auto *post : {&memory, &file}) {
        if (post->bIncremental != mode) throw std::runtime_error("wrong permeability mode");
        post->Smooth = false;
        for (const auto &element : post->meshelem) {
            near(element.B1p, mode && !axi ? 0.54 : 0., "previous Bx");
            near(element.B2p, mode ? (axi ? 0.9 : 0.72) : 0., "previous By");
        }
        CMPointVals p;
        if (!post->GetPointValues(1.5, 0.25, p)) throw std::runtime_error("point lookup failed");
        near(p.B1.re, axi ? 0. : 0.1, "Bx");
        near(p.B2.re, axi ? 0.1 : 0., "By");
        near(p.H1.re, axi ? 0. : hx, "Hx");
        near(p.H2.re, axi ? (mode ? 0.1*parallel : curve.GetH(0.1)) : hy, "Hy");
    }
}

// Sessions are DC-only. Supply a harmonic answer with a known complex B
// and a lossless nonlinear material to test the harmonic file reader.
void harmonic(int mode)
{
    const std::string path = "harmonic_" + std::to_string(mode) + ".ans";
    auto problem = model(false, mode, "dc.ans");
    problem->Frequency = 50.;
    {
        std::ofstream out(path);
        problem->writeProblemDescription(out);
        out << "[Solution]\n4\n"
            << "1 0 0 0 -1 0\n2 0 0 -0.2 -1 0\n"
            << "2 1 0.1 -0.2 -1 0.9\n1 1 0.1 0 -1 0.9\n"
            << "2\n0 1 2 0 -1 -1 -1 0\n0 2 3 0 -1 -1 -1 0\n"
            << "1\n1 0 0\n0\n0\n";
    }
    FPProc post;
    CMPointVals p;
    if (!post.OpenDocument(path) || !post.GetPointValues(1.75, 0.25, p))
        throw std::runtime_error("harmonic solution lookup failed");
    const auto &curve = post.blockproplist.at(0);
    const double secant = curve.GetH(0.9) / 0.9;
    near(p.H1.re, 0.1 * (mode == 1 ? Re(curve.GetdHdB(0.9)) : secant), "real Hx");
    near(p.H2.im, 0.2 * secant, "imaginary Hy");
    near(p.H1.im, 0., "imaginary Hx");
    near(p.H2.re, 0., "real Hy");
}

void invalidBias()
{
    const std::string path = "bad_bias.ans";
    for (const auto *records : {"4\n", "5\n1 0 0 -1\n",
                                "5\n1 0 0 -1\n2 0 0 -1\n2 1 0 -1\n1 1 0 -1\n1.6 0.5 0 -1\n"}) {
        std::ofstream(path) << "[Format] = 4.0\n[Frequency] = 0\n[ProblemType] = planar\n"
                              "[LengthUnits] = meters\n[Solution]\n" << records;
        auto backend = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession session(ModelDefinition(model(false, 1, path)), std::make_shared<Square>(), backend);
        try {
            session.solve();
        } catch (const std::invalid_argument &) {
            continue;
        }
        throw std::runtime_error("mismatched previous solution was accepted");
    }
}
} // namespace

int main(int argc, char **argv)
{
    if (argc != 3) return 1;
    try {
        const std::string geometry = argv[1];
        if (geometry == "harmonic") {
            harmonic(std::stoi(argv[2]));
            return 0;
        }
        if (geometry == "invalid") {
            invalidBias();
            return 0;
        }
        const bool axi = geometry == "axi";
        const std::string name = std::string("previous_") + argv[1] + argv[2];
        solve(axi, 0, "", name + "_bias");
        solve(axi, std::stoi(argv[2]), name + "_bias.ans", name);
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
