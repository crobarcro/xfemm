/*
   This code is a modified version of an algorithm
   forming part of the software program Finite
   Element Method Magnetics (FEMM), authored by
   David Meeker. The original software code is
   subject to the Aladdin Free Public Licence
   version 8, November 18, 1999. For more information
   on FEMM see www.femm.info. This modified version
   is not endorsed in any way by the original
   authors of FEMM.

   This software has been modified to use the C++
   standard template libraries and remove all Microsoft (TM)
   MFC dependent code to allow easier reuse across
   multiple operating system platforms.

   Date Modified: 2011 - 11 - 10
   By: Richard Crozier
   Contact: richard.crozier@yahoo.co.uk
*/
#include "CAirGapElement.h"

#include "stringTools.h"

#include <algorithm>
#include <cmath>
#include <istream>
#include <sstream>

using femm::trim;


femmsolver::CAirGapElement::~CAirGapElement()
{

}


femmsolver::CAirGapElement::CAirGapElement()
    : BdryName("")
    , BdryFormat(0)
    , totalArcElements(0)
    , totalArcLength(0)
    , ri(0)
    , ro(0)
    , InnerAngle(0)
    , OuterAngle(0)
    , agc(0)
{
}

std::unique_ptr<femmsolver::CAirGapElement> femmsolver::CAirGapElement::clone() const
{
    return std::unique_ptr<femmsolver::CAirGapElement>(new femmsolver::CAirGapElement(*this));
}


//femmsolver::CAirGapElement femmsolver::CMElement::fromStream(std::istream &input, std::ostream &)
//{
//    std::string line;
//    // read whole line to prevent reading from the next line if a line is malformed/too short
//    std::getline(input, line);
//    trim(line);
//    std::istringstream inputStream(line);
//
//    CMElement e;
//    // scan in data
//    inputStream >> e.p[0];
//    inputStream >> e.p[1];
//    inputStream >> e.p[2];
//    inputStream >> e.lbl;
//
//    return e;
//}

bool femmsolver::CAirGapElement::positionRings(double innerAngle, double outerAngle)
{
    if (InnerAngle == innerAngle && OuterAngle == outerAngle)
        return false;
    if (innerRingTopology.empty() || outerRingTopology.empty()) {
        InnerAngle = innerAngle;
        OuterAngle = outerAngle;
        return false;
    }

    const double step = totalArcLength / totalArcElements;
    const auto positioned = [this, step](const std::vector<femm::CQuadPoint> &topology,
                                         double angle) {
        auto ring = topology;
        const double span = static_cast<double>(topology.size());
        // Element positions repeat over the stored ring, not necessarily over
        // 360 degrees. Wrapping a single tiled sector at 360 left its first
        // node several elements from zero at shifted rotor positions.
        double period = span;
        if (BdryFormat == 1 && span * step < 360. - 1e-9) {
            // A compact antiperiodic ring needs the opposite-sign copy for
            // the stencil across the seam. Full virtual rings already have it.
            period *= 2.;
            ring.reserve(2 * topology.size());
            for (auto point : topology) {
                point.w0 += span;
                point.w1 = -point.w1;
                ring.push_back(point);
            }
        }
        const double offset = std::fmod(angle / step, period);
        for (auto &point : ring) {
            double position = std::fmod(point.w0 + offset, period);
            if (position < 0.)
                position += period;
            // Analytically aligned nodes can land just below the seam due
            // to atan2/rotation roundoff. Keep their integer grid position.
            const double nearest = std::round(position);
            if (std::abs(position - nearest) < 1e-10)
                position = nearest == period ? 0. : nearest;
            point.w0 = position;
        }
        std::stable_sort(ring.begin(), ring.end(),
                         [](const femm::CQuadPoint &a, const femm::CQuadPoint &b) {
                             return a.w0 < b.w0;
                         });
        return ring;
    };

    const auto inner = positioned(innerRingTopology, innerAngle);
    const auto outer = positioned(outerRingTopology, outerAngle);
    const auto count = inner.size();
    InnerShift = inner.front().w0;
    OuterShift = outer.front().w0;
    quadNode.clear();
    quadNode.reserve(totalArcElements + 1);
    for (int i = 0; i <= totalArcElements; ++i) {
        const auto next = static_cast<std::size_t>(i) % count;
        const auto previous = next == 0 ? count - 1 : next - 1;
        femm::CQuadPoint point;
        point.n0 = inner[previous].n0;
        point.n1 = inner[next].n0;
        point.n2 = outer[previous].n0;
        point.n3 = outer[next].n0;
        point.w0 = inner[previous].w1;
        point.w1 = inner[next].w1;
        point.w2 = outer[previous].w1;
        point.w3 = outer[next].w1;
        quadNode.push_back(point);
    }
    InnerAngle = innerAngle;
    OuterAngle = outerAngle;
    return true;
}
