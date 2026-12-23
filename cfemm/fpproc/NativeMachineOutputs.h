#ifndef XFEMM_NATIVE_MACHINE_OUTPUTS_H
#define XFEMM_NATIVE_MACHINE_OUTPUTS_H

#include <cstddef>
#include <string>
#include <vector>

namespace femm {

class FSolverAnalysisBackend;

/** Selected scalar results for the latest native planar DC session solve.
 * Series windings cover only the modelled labels. Supply a circular AGE
 * name for loads, or leave it empty for circuits only. No mesh or field is
 * retained. Torque is for the full repeated machine. For sectors fx and
 * fy are the symmetry-implied zero resultant, never sector tractions.
 */
struct NativeMachineOutputs {
    struct Circuit {
        std::string name;
        double current, linkage, voltage;
    };
    std::vector<Circuit> circuits;
    std::vector<std::size_t> materialElements;
    // Optional integrated Lorentz force on all modelled winding labels.
    double windingFx = 0., windingFy = 0.;
    int gapCopies = 0; // 0 without a gap, 1 for a full ring
    bool antiperiodic = false;
    double torque = 0., fx = 0., fy = 0., peakSteel = 0.;

    static NativeMachineOutputs evaluate(const FSolverAnalysisBackend &backend,
                                         const std::string &gap = {}, bool peak = false,
                                         bool windingForce = false);
};

} // namespace femm
#endif
