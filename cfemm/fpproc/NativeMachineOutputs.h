#ifndef XFEMM_NATIVE_MACHINE_OUTPUTS_H
#define XFEMM_NATIVE_MACHINE_OUTPUTS_H

#include <cstddef>
#include <string>
#include <vector>

namespace femm {

class FSolverAnalysisBackend;

/** Selected scalar results for the latest native planar DC session solve.
 * Series windings only. Supply a full circular AGE name for force and
 * torque, or leave it empty for circuits only. No mesh or field is retained.
 */
struct NativeMachineOutputs {
    struct Circuit {
        std::string name;
        double current, linkage, voltage;
    };
    std::vector<Circuit> circuits;
    std::vector<std::size_t> materialElements;
    double torque = 0., fx = 0., fy = 0., peakSteel = 0.;

    static NativeMachineOutputs evaluate(const FSolverAnalysisBackend &backend,
                                         const std::string &gap = {}, bool peak = false);
};

} // namespace femm
#endif
