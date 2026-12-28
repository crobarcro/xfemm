#include "fpproc.h"

#include "CBlockLabel.h"
#include "FSolverAnalysisBackend.h"
#include "CCircuit.h"
#include "fsolver.h"
#include "linsolve/LinearSystemBackend.h"

#include <stdexcept>
#include <cmath>

bool FPProc::OpenDocument(const femm::FemmProblem &problem, const FSolver &solver,
                          const femm::LinearSystemBackend<double> &solution)
{
    if (solution.dimension() != solver.NumNodes)
        throw std::invalid_argument("solution and solver node counts differ");
    return openDocumentPotentials(problem, solver, solution.rhs().data(),
                                  solution.rhs().size());
}

bool FPProc::OpenDocument(const femm::FemmProblem &problem, const FSolver &solver,
                          const std::vector<double> &nodalPotential)
{
    return openDocumentPotentials(problem, solver, nodalPotential.data(),
                                  nodalPotential.size());
}

bool FPProc::OpenNativeDocument(const femm::FemmProblem &problem,
                                const femm::FSolverAnalysisBackend &backend)
{
    const auto geometry = backend.expandNativePostprocessingGeometry();
    if (problem.problemType != femm::PLANAR || geometry->Frequency != 0.)
        throw std::invalid_argument("invalid problem for native planar post-processing");
    const auto &potentials = backend.solvedSystem().rhs();
    return openDocumentPotentials(problem, *geometry, potentials.data(), potentials.size());
}

bool FPProc::openDocumentPotentials(const femm::FemmProblem &problem,
                                   const FSolver &solver,
                                   const double *nodalPotential,
                                   std::size_t nodeCount)
{
    if (nodeCount != solver.meshnode.size() || nodeCount != static_cast<std::size_t>(solver.NumNodes) ||
        (nodeCount && !nodalPotential))
        throw std::invalid_argument("nodal potential and solver node counts differ");
    if (static_cast<std::size_t>(solver.NumCircPropsOrig) != problem.circproplist.size())
        throw std::invalid_argument("problem and solver original circuit counts differ");

    const auto &previous = solver.previousPotentials();
    if (problem.PrevType && previous.size() != nodeCount)
        throw std::invalid_argument("incremental or frozen solution requires one previous potential per node");

    NewDocument();
    Frequency = solver.Frequency;
    Depth = problem.Depth;
    Precision = problem.Precision;
    LengthUnits = problem.LengthUnits;
    problemType = problem.problemType;
    Coords = problem.Coords;
    ProblemNote = problem.comment;
    extRo = problem.extRo;
    extRi = problem.extRi;
    extZo = problem.extZo;
    PrevSoln = problem.previousSolutionFile;
    PrevType = problem.PrevType;
    bIncremental = problem.PrevType;

    for (const auto &item : problem.nodelist) nodelist.push_back(*item);
    for (const auto &item : problem.linelist) linelist.push_back(*item);
    for (const auto &item : problem.arclist) arclist.push_back(*item);

    // Solver labels are in mesh region order, including per-instance overrides.
    blocklist = solver.labellist;
    nodeproplist = solver.nodeproplist;
    lineproplist = solver.lineproplist;
    blockproplist.clear();
    blockproplist.reserve(solver.blockproplist.size());
    for (const auto &source : solver.blockproplist) {
        blockproplist.push_back(static_cast<const femm::CMMaterialProp &>(source));
        auto &item = blockproplist.back();
        // DC uses MuMax as an incremental flag only for nonlinear curves.
        item.MuMax = problem.PrevType && item.BHpoints
            ? (Frequency == 0. ? 1. : source.MuMax) : 0.;
        // GetSlopes corrects the B-H data in place for lamination and frequency.
        // Keep the solver's slopes, so that it leaves a prepared curve alone.
        item.GetSlopes(2. * std::acos(-1.) * Frequency);
        if (item.BHpoints > 0 && item.slope.size() < static_cast<std::size_t>(item.BHpoints))
            throw std::runtime_error("could not prepare nonlinear material slopes");
    }
    // The first solver entries carry the solved current for each original
    // circuit. The problem definition supplies the original name and type.
    circproplist.reserve(problem.circproplist.size());
    for (std::size_t i = 0; i < problem.circproplist.size(); ++i) {
        const auto *original = dynamic_cast<const femm::CMCircuit *>(problem.circproplist[i].get());
        if (!original)
            throw std::invalid_argument("post-processing requires magnetic circuits");
        circproplist.push_back(*original);
        circproplist.back().Amps = solver.circproplist.at(i).Amps;
    }

    const double centimetresPerSourceUnit[] = {2.54, 0.1, 1., 100., 0.00254, 1.e-04};
    const double coordinateScale = centimetresPerSourceUnit[LengthUnits];
    meshnode.resize(solver.meshnode.size());
    for (std::size_t i = 0; i < solver.meshnode.size(); ++i) {
        meshnode[i].x = solver.meshnode[i].x / coordinateScale;
        meshnode[i].y = solver.meshnode[i].y / coordinateScale;
        meshnode[i].A = nodalPotential[i];
        meshnode[i].Aprev = bIncremental ? previous[i] : 0.;
    }

    meshelem.resize(solver.meshele.size());
    for (std::size_t i = 0; i < solver.meshele.size(); ++i) {
        static_cast<femmsolver::CMElement &>(meshelem[i]) = solver.meshele[i];
        meshelem[i].blk = blocklist[meshelem[i].lbl].BlockType;
    }

    // The solver stores AGE lengths in centimetres; FPProc uses metres here.
    agelist = solver.agelist;
    for (auto &age : agelist) {
        age.ri /= 100.;
        age.ro /= 100.;
        age.agc /= 100.;
    }
    NumAirGapElems = static_cast<int>(agelist.size());
    pmeshnode = &meshnode;
    pmeshelem = &meshelem;

    for (auto &label : blocklist) {
        const int driven = label.InCircuit;
        if (driven < 0) {
            label.Case = 1;
            label.J = 0.;
            continue;
        }

        // Preserve the solved drive for this block, then restore the circuit
        // membership used to sum voltage and flux linkage over the winding.
        const auto &circuit = solver.circproplist.at(driven);
        label.Case = circuit.Case;
        label.dVolts = circuit.dV;
        label.J = circuit.J;
        label.InCircuit = circuit.OrigCirc >= 0 ? circuit.OrigCirc : driven;
        if (static_cast<std::size_t>(label.InCircuit) >= circproplist.size())
            throw std::logic_error("solved circuit cannot map to an original circuit");
    }

    return finalizeSolution();
}
