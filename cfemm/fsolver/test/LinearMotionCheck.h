#ifndef XFEMM_TEST_LINEAR_MOTION_CHECK_H
#define XFEMM_TEST_LINEAR_MOTION_CHECK_H

#include "NativeCircuitEnergyEquivalence.h"

#include <iostream>
#include <stdexcept>

namespace xfemm_test {

// Check the path actually taken, separately from G5's comparison of
// the complete constrained equations and reconstructed field.
inline void checkMotionSolve(const femm::FSolverAnalysisBackend &backend,
                             femm::NativeRecovery policy, std::size_t domains,
                             std::size_t global, std::size_t hits)
{
    const auto &r = backend.nativeSolveReport().first;
    const auto &z = r.retained;
    const auto &c = z.reuse;
    const bool implicit = policy == femm::NativeRecovery::Implicit;
    if (r.seedUsed || backend.nativeOrderingBuildCount() != 1 || r.assemblies != 1)
        throw std::runtime_error("expected a cold linear solve and stable ordering");
    if (policy == femm::NativeRecovery::None) {
        if (r.domains || z.recovered || !z.fullRows.empty())
            throw std::runtime_error("expected ordinary native assembly");
        return;
    }
    if (!z.recovered || z.fullRows.size() != r.retainedDofs || r.domains != domains ||
        r.globalElements != global || c.loadBuilds != domains || c.factorHits != hits ||
        c.factorBuilds != domains-hits || c.decisions.size() != domains || c.withinSolveHits ||
        c.schurHits != (implicit ? 0 : hits) || c.schurBuilds != (implicit ? 0 : domains-hits) ||
        (implicit ? c.schurBytes || !z.implicit.localSolves || !z.implicit.applications
                  : !c.schurBytes || z.implicit.applications))
        throw std::runtime_error("unexpected linear recovery, partition or reuse");
}

inline void logMotionSolve(const CircuitEnergyResult &result,
                           const femm::FSolverAnalysisBackend &backend, double h,
                           double force, double torque)
{
    const auto &b = result.baseline;
    const auto &r = backend.nativeSolveReport().first;
    const auto &z = r.retained;
    std::cout << " reference_s=" << b.referenceSolveSeconds << " session_s=" << b.nativeSolveSeconds
              << " rows=" << (z.recovered ? z.fullRows.size() : b.nodal.matchedNodes)
              << " builds=" << z.reuse.factorBuilds << " hits=" << z.reuse.factorHits
              << " local_s=" << z.schurSeconds << " assembly_s=" << z.assemblySeconds
              << " setup_s=" << z.implicit.setupSeconds << " solve_s=" << z.solveSeconds
              << " recovery_s=" << z.recoverySeconds << " iterations=" << r.linearIterations
              << " applications=" << z.implicit.applications << " local_solves=" << z.implicit.localSolves
              << " ref_R=" << b.matrix.referenceRelativeResidual << " R=" << b.matrix.nativeRelativeResidual
              << " private_R=" << z.interiorResidual << " dK=" << b.matrix.maximumMatrixDifference
              << " dRhs=" << b.matrix.maximumRhsDifference << " dA=" << b.nodal.maxAbsoluteError
              << " dB=" << b.maximumBError << " dH=" << h << " dFlux=" << result.maximumFluxDifference
              << " dE=" << result.energyDifference << " dW=" << result.coenergyDifference
              << " dF=" << force << " dT=" << torque << std::endl;
}

} // namespace xfemm_test
#endif
