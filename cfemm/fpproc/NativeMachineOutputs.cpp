#include "NativeMachineOutputs.h"

#include "FSolverAnalysisBackend.h"
#include "fpproc.h"
#include "linsolve/LinearSystemBackend.h"
#include "mesh/LogicalMeshView.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace femm {

NativeMachineOutputs NativeMachineOutputs::evaluate(const FSolverAnalysisBackend &backend,
                                                    const std::string &name, bool peak,
                                                    bool windingForce)
{
    if (!backend.hasNativeSessionResult() || !backend.m_nativeView)
        throw std::logic_error("machine outputs require a current native session solution");
    const auto &solver = backend.solvedSolver();
    const auto &view = *backend.m_nativeView;
    const auto &order = backend.nativeOrdering();
    // As in OpenNativeDocument, rhs contains physical A after the solve.
    const auto &a = backend.solvedSystem().rhs();
    if (solver.ProblemType != PLANAR || solver.Frequency || solver.PrevType ||
        order.size() != a.size() || order.size() != view.nodeCount())
        throw std::logic_error("invalid native planar DC field");

    FPProc post;
    post.LengthUnits = solver.LengthUnits;
    post.Depth = solver.Depth == -1. ? 1. : solver.Depth * post.LengthConv[post.LengthUnits];
    NativeMachineOutputs result;
    if (!name.empty()) {
        auto gaps = backend.nativeOutputAirGaps();
        const auto it = std::find_if(gaps.begin(), gaps.end(),
                                     [&](const auto &g) { return g.BdryName == name; });
        if (it == gaps.end() || !(it->totalArcLength > 0.) || it->totalArcElements <= 0 ||
            (it->BdryFormat != 0 && it->BdryFormat != 1))
            throw std::invalid_argument("machine loads require a named circular air gap");
        // FPProc rounds the fundamental harmonic. Require a closed repeat
        // before using that convention, including the sign at the final cut.
        const double copies = std::round(360. / it->totalArcLength);
        if (copies < 1. || copies * it->totalArcElements > std::numeric_limits<int>::max() ||
            std::abs(copies * it->totalArcLength - 360.) > 1.e-8)
            throw std::invalid_argument("air gap must repeat around a full circle");
        result.gapCopies = static_cast<int>(copies);
        result.antiperiodic = it->BdryFormat == 1;
        if (result.antiperiodic && result.gapCopies % 2)
            throw std::invalid_argument("antiperiodic air gap requires an even number of sectors");
        // Only the positioned quadrature points need the logical-to-row map.
        post.agelist.resize(1);
        auto &gap = post.agelist.front();
        gap.BdryName = name;
        gap.BdryFormat = it->BdryFormat;
        gap.totalArcElements = it->totalArcElements;
        gap.totalArcLength = it->totalArcLength;
        gap.InnerShift = it->InnerShift;
        gap.OuterShift = it->OuterShift;
        gap.ri = it->ri / 100.;
        gap.ro = it->ro / 100.;
        gap.quadNode.swap(it->quadNode);
        for (auto &q : gap.quadNode) {
            for (int *n : {&q.n0, &q.n1, &q.n2, &q.n3})
                *n = static_cast<int>(order.at(*n));
        }
        const auto count = gap.totalArcElements;
        const auto nn = result.antiperiodic ? (count+1)/2 : count/2 + 1;
        std::vector<CComplex> br(count), bt(count), brc(nn), brs(nn), btc(nn), bts(nn);
        std::vector<int> nh(nn);
        gap.br = br.data(); gap.bt = bt.data();
        gap.brc = brc.data(); gap.brs = brs.data();
        gap.btc = btc.data(); gap.bts = bts.data();
        gap.nh = nh.data();
        post.NumAirGapElems = 1;
        post.prepareGapHarmonics(a.data());
        CComplex fx, fy;
        if (post.gapDCTorqueIntegral(name, result.torque) != FPProcError::NoError ||
            post.gapDCForceIntegral(name, fx, fy) != FPProcError::NoError)
            throw std::runtime_error("could not integrate native air gap");
        result.fx = fx.re;
        result.fy = fy.re;
        post.agelist.clear();
    }

    for (int i = 0; i < solver.NumCircPropsOrig; ++i) {
        const auto &c = solver.circproplist.at(i);
        if (c.Amps.im != 0.)
            throw std::invalid_argument("machine outputs require real circuit currents");
        result.circuits.push_back({c.CircName, c.Amps.re, 0., 0.});
    }

    // At DC the current density is constant on a region. Sum only two
    // scalar moments per label, plus integrated B when forces are requested.
    struct Moments { double area = 0., potential = 0.; };
    std::vector<Moments> sums(solver.labellist.size());
    result.materialElements.resize(solver.blockproplist.size());
    struct FieldIntegral { double bx = 0., by = 0.; };
    std::vector<FieldIntegral> field(windingForce ? sums.size() : 0);
    int fallback = -1;
    for (int i = 0; i < solver.NumBlockLabels; ++i)
        if (solver.labellist[i].IsDefault) fallback = i;
    for (std::size_t e = 0; e < view.elementCount(); ++e) {
        const int attr = view.elementRegionAttribute(e);
        const int label = attr > 0
            ? static_cast<int>(backend.m_nativeLabelBases.at(view.elementInstance(e))) + attr - 1
            : fallback;
        const auto &bl = solver.labellist.at(label);
        const auto &mat = solver.blockproplist.at(bl.BlockType);
        ++result.materialElements[bl.BlockType];
        const bool steel = peak && mat.BHpoints;
        if (bl.InCircuit < 0 && !steel) continue;
        const auto nodes = view.elementNodes(e);
        double x[3], y[3], v[3];
        for (int i = 0; i < 3; ++i) {
            view.nodeCoordinates(nodes[i], x[i], y[i]); // welded, displaced metres
            v[i] = a[order[nodes[i]]];
        }
        const double dx1 = x[1]-x[0], dx2 = x[2]-x[0];
        const double dy1 = y[1]-y[0], dy2 = y[2]-y[0];
        const double det = dx1*dy2 - dx2*dy1;
        if (!(det > 0.)) throw std::runtime_error("invalid native output triangle");
        if (bl.InCircuit >= 0) {
            sums[label].area += det/2.;
            sums[label].potential += (det/2.)*((v[0]+v[1]+v[2])/3.);
        }
        if (steel || (windingForce && bl.InCircuit >= 0)) {
            const double bx = ((v[2]-v[0])*dx1 - (v[1]-v[0])*dx2)/det;
            const double by = ((v[2]-v[0])*dy1 - (v[1]-v[0])*dy2)/det;
            if (windingForce && bl.InCircuit >= 0) {
                field[label].bx += (det/2.)*bx;
                field[label].by += (det/2.)*by;
            }
            if (!steel) continue;
            const double magnitude = std::hypot(bx, by);
            if (!std::isfinite(magnitude)) throw std::runtime_error("invalid native steel field");
            result.peakSteel = std::max(result.peakSteel, magnitude);
        }
    }

    for (std::size_t i = 0; i < sums.size(); ++i) {
        auto bl = solver.labellist[i];
        if (bl.InCircuit < 0) continue;
        const auto &drive = solver.circproplist.at(bl.InCircuit);
        if (drive.OrigCirc < 0)
            throw std::invalid_argument("machine outputs require series circuit labels");
        auto &c = result.circuits.at(drive.OrigCirc);
        const double length = post.Depth * bl.Turns;
        if (drive.Case == 0) c.voltage -= length * drive.dV.re;
        const auto &m = sums[i];
        if (!m.area) continue;
        const auto &mat = solver.blockproplist.at(bl.BlockType);
        post.setConductorProperties(&bl, &mat, m.area);
        // DC GetJA, including the solid voltage-gradient case. Use the
        // solved drive, already normalized to the physical winding area.
        double sigma = mat.Cduct;
        if ((mat.Lam_d != 0 && mat.LamType == 0) || bl.FillFactor > 0) sigma = 0.;
        const auto j = 1.e6 * (mat.J + (drive.Case == 0 ? -sigma*drive.dV : drive.J));
        if (j.im != 0. || drive.dV.im != 0.)
            throw std::invalid_argument("machine outputs require real DC winding data");
        // FPProc planar block integrals 11 and 12. J is signed and
        // constant over the winding region, B is constant per triangle.
        if (windingForce) {
            result.windingFx -= post.Depth * j.re * field[i].by;
            result.windingFy += post.Depth * j.re * field[i].bx;
        }
        if (drive.Case != 0 && bl.o.re != 0.) c.voltage += length * j.re / (bl.o.re * 1.e6);
        if (c.current == 0.) {
            // Open winding: integrate A per unit area with signed turns.
            c.linkage += length * (m.potential / m.area);
        } else {
            // The imaginary part of DC effective conductivity stores the
            // local wire-energy correction used by FPProc::GetFluxLinkage.
            c.linkage += post.Depth * j.re * (m.potential + bl.o.im*j.re*m.area) / c.current;
        }
    }
    if (!std::isfinite(result.torque) || !std::isfinite(result.fx) || !std::isfinite(result.fy))
        throw std::runtime_error("non-finite native air gap integral");
    if (!std::isfinite(result.windingFx) || !std::isfinite(result.windingFy))
        throw std::runtime_error("non-finite native winding force");
    for (const auto &c : result.circuits)
        if (!std::isfinite(c.current) || !std::isfinite(c.linkage) || !std::isfinite(c.voltage))
            throw std::runtime_error("non-finite native circuit result");
    return result;
}

} // namespace femm
