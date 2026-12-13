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
    if (problem.problemType != femm::PLANAR || geometry->Frequency != 0. ||
        static_cast<std::size_t>(geometry->NumCircPropsOrig) != problem.circproplist.size())
        throw std::invalid_argument("invalid problem for native planar post-processing");
    const auto &potentials = backend.solvedSystem().rhs();
    if (!openDocumentPotentials(problem, *geometry, potentials.data(), potentials.size(), true))
        return false;

    // Restore original circuit membership and preserve the per-label drive
    // (J or dVolts) copied from the expanded series member by OpenDocument.
    // An instanced problem's input labels cannot be used for that mapping.
    circproplist.clear();
    for (std::size_t i = 0; i < problem.circproplist.size(); ++i) {
        const auto *original = dynamic_cast<const femm::CMCircuit *>(problem.circproplist[i].get());
        if (!original)
            throw std::invalid_argument("native post-processing requires magnetic circuits");
        circproplist.push_back(*original);
        circproplist.back().Amps = geometry->circproplist.at(i).Amps;
    }
    for (std::size_t i = 0; i < blocklist.size(); ++i) {
        const auto drive = geometry->labellist.at(i).InCircuit;
        blocklist[i].InCircuit = -1;
        if (drive < 0) continue;
        const auto &circuit = geometry->circproplist.at(drive);
        const int original = circuit.OrigCirc >= 0 ? circuit.OrigCirc : drive;
        if (static_cast<std::size_t>(original) >= circproplist.size())
            throw std::logic_error("native solved circuit cannot map to an original circuit");
        blocklist[i].InCircuit = original;
    }
    return true;
}

bool FPProc::openDocumentPotentials(const femm::FemmProblem &problem,
                                   const FSolver &solver,
                                   const double *nodalPotential,
                                   std::size_t nodeCount, bool forceSolverLabels)
{
    if (nodeCount != static_cast<std::size_t>(solver.NumNodes) ||
        (nodeCount && !nodalPotential))
        throw std::invalid_argument("nodal potential and solver node counts differ");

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

    // The solver expands each "series" circuit into one sub-circuit per block
    // label and relabels the labels to point at those sub-circuits. The legacy
    // .ans post-processing path instead exposes the original problem definition,
    // so GetFluxLinkage/GetVoltageDrop can sum a series circuit over its labels.
    // Mirror that by using the problem's block labels and circuits, then drive
    // each label from the solver's expanded sub-circuit. A reshaped label list
    // (an instanced session) has no original counterpart, so keep the solver's
    // view there.
    blocklist.clear();
    for (const auto &item : problem.labellist) {
        const auto *label = dynamic_cast<const femm::CMBlockLabel *>(item.get());
        if (label && !label->isHole())
            blocklist.push_back(*label);
    }
    const bool useProblemDefinition = !forceSolverLabels && blocklist.size() == solver.labellist.size();
    if (!useProblemDefinition)
        blocklist = solver.labellist;
    else {
        // A single placed tile can have the same label count as its source.
        // Preserve the prepared frame even when restoring original circuits.
        for (std::size_t i = 0; i < blocklist.size(); ++i) {
            if (!solver.labellist[i].tensor.active)
                continue;
            const int circuit = blocklist[i].InCircuit;
            blocklist[i] = solver.labellist[i];
            blocklist[i].InCircuit = circuit;
        }
    }
    nodeproplist = solver.nodeproplist;
    lineproplist = solver.lineproplist;
    blockproplist.clear();
    blockproplist.reserve(solver.blockproplist.size());
    for (const auto &source : solver.blockproplist) {
        blockproplist.push_back(static_cast<const femm::CMMaterialProp &>(source));
        auto &item = blockproplist.back();
        // MuMax also acts as the DC incremental-permeability flag, so clear it
        // for ordinary problems after copying the complete material state.
        item.MuMax = problem.PrevType ? source.MuMax : 0.;
        item.clearSlopes();
        item.GetSlopes(2. * std::acos(-1.) * Frequency);
        if (item.BHpoints > 0 && item.slope.size() < static_cast<std::size_t>(item.BHpoints))
            throw std::runtime_error("could not prepare nonlinear material slopes");
    }
    if (useProblemDefinition) {
        circproplist.clear();
        for (const auto &item : problem.circproplist) {
            const auto *circuit = dynamic_cast<const femm::CMCircuit *>(item.get());
            if (circuit)
                circproplist.push_back(*circuit);
        }
    } else {
        circproplist = solver.circproplist;
    }

    const double centimetresPerSourceUnit[] = {2.54, 0.1, 1., 100., 0.00254, 1.e-04};
    const double coordinateScale = centimetresPerSourceUnit[LengthUnits];
    meshnode.resize(solver.meshnode.size());
    for (std::size_t i = 0; i < solver.meshnode.size(); ++i) {
        meshnode[i].x = solver.meshnode[i].x / coordinateScale;
        meshnode[i].y = solver.meshnode[i].y / coordinateScale;
        meshnode[i].A = nodalPotential[i];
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

    for (std::size_t i = 0; i < blocklist.size(); ++i) {
        // The solver's expanded sub-circuit carries the drive (Case/J/dVolts).
        const int driven = useProblemDefinition ? solver.labellist[i].InCircuit
                                                : blocklist[i].InCircuit;
        if (driven < 0 ||
            static_cast<std::size_t>(driven) >= solver.circproplist.size()) {
            blocklist[i].Case = 1;
            blocklist[i].J = 0.;
        } else if (solver.circproplist[driven].Case == 0) {
            blocklist[i].Case = 0;
            blocklist[i].dVolts = solver.circproplist[driven].dVolts;
        } else {
            blocklist[i].Case = 1;
            blocklist[i].J = solver.circproplist[driven].J;
        }
    }

    return finalizeSolution();
}
