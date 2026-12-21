#ifndef FEMM_MESH_PLANARLOAD_H
#define FEMM_MESH_PLANARLOAD_H

#include <cmath>

namespace femm {

/** Planar resultant in N and Nm. Positions are in metres in the same axes.
 * The circular AGE reports a moment about its own centre. */
struct PlanarLoad {
    double fx, fy, torque, aboutX, aboutY;

    PlanarLoad about(double x, double y) const {
        return {fx, fy, torque + (aboutX-x)*fy - (aboutY-y)*fx, x, y};
    }
};

} // namespace femm
#endif
