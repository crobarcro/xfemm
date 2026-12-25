#include "FemmProblem.h"
#include "femmconstants.h"
#include "fpproc.h"
#include "fsolver.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void checkNear(double actual, double expected, const char *quantity)
{
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-9 * std::abs(expected))
        throw std::runtime_error(std::string(quantity) + " expected " +
                                 std::to_string(expected) + ", got " + std::to_string(actual));
}

void checkPrevious(const char *path, int mode)
{
    femm::FemmProblem problem(femm::FileType::MagneticsFile);
    problem.LengthUnits = femm::LengthMeters;
    problem.problemType = femm::PLANAR;
    problem.previousSolutionFile = path;
    problem.PrevType = mode;

    FSolver solver;
    solver.LengthUnits = problem.LengthUnits;
    solver.Frequency = 0;
    solver.NumCircPropsOrig = 0;
    solver.previousSolutionFile = path;
    solver.PrevType = mode;
    solver.labellist.emplace_back();
    solver.labellist.back().BlockType = 0;
    solver.labellist.back().InCircuit = -1;
    if (!solver.loadPreviousSolution(mode != 0))
        throw std::runtime_error("failed to load previous DC mesh");

    solver.blockproplist.emplace_back();
    auto &steel = solver.blockproplist.back();
    steel.LamType = 0;
    steel.LamFill = 0.9;
    steel.Bdata = {0., 0.5, 1., 1.5, 2.};
    steel.Hdata = {0., 100., 250., 600., 1500.};
    steel.BHpoints = 5;
    steel.GetSlopes(0.);
    // DC incremental analysis uses MuMax as a flag. A mesh-only restart
    // must discard a leftover flag when it copies the material.
    steel.MuMax = 1.;

    FPProc post;
    const std::vector<double> potentials{0., 0., 0.1, 0.1};
    if (!mode) {
        problem.PrevType = 1;
        bool rejected = false;
        try {
            post.OpenDocument(problem, solver, potentials);
        } catch (const std::invalid_argument &) {
            rejected = true;
        }
        if (!rejected) throw std::runtime_error("missing bias was accepted");
        problem.PrevType = 0;
    }
    if (!post.OpenDocument(problem, solver, potentials))
        throw std::runtime_error("failed to open in-memory solution");
    if (post.PrevSoln != path || post.PrevType != mode || post.bIncremental != mode)
        throw std::runtime_error("previous solution metadata was lost");

    // The fixture has A = 0.9 y. Check the actual imported bias and H.
    checkNear(post.meshelem.at(0).B1p, mode ? 0.9 : 0., "previous Bx");
    CMPointVals point;
    if (!post.GetPointValues(0.75, 0.25, point))
        throw std::runtime_error("point lookup failed");
    const double bias = 0.9;
    const femm::CMMaterialProp &curve = steel;
    const double secant = bias / (muo * curve.GetH(bias));
    const double tangent = 1. / (muo * Re(curve.GetdHdB(bias)));
    checkNear(point.H1.re, mode ? 0.1 / (muo * tangent) : curve.GetH(0.1), "Hx");
    double parallel, transverse;
    post.GetMu(bias, 0., parallel, transverse, 0);
    checkNear(parallel, mode == 1 ? tangent : secant, "parallel permeability");
    checkNear(transverse, secant, "transverse permeability");
    checkNear(post.blockproplist.at(0).GetH(bias), curve.GetH(bias), "field at bias");
}

} // namespace

int main(int argc, char **argv)
{
    if (argc != 3) return 1;
    try {
        checkPrevious(argv[1], std::stoi(argv[2]));
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
