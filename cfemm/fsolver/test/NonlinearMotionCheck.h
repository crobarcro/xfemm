#ifndef XFEMM_TEST_NONLINEAR_MOTION_CHECK_H
#define XFEMM_TEST_NONLINEAR_MOTION_CHECK_H

#include "FSolverAnalysisBackend.h"
#include "NativeEquivalence.h"
#include "NativeMachineOutputs.h"
#include "fpproc.h"
#include "mesh/PlanarLoad.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace xfemm_test {

enum class NewtonPath { Ordinary, Exact, Hybrid, Lagged };

inline void requireMotion(bool ok, const std::string &message)
{
    if (!ok) throw std::runtime_error(message);
}

// A reference is an independent cold solve at the requested point. Keep
// the field and observables, never its solver, seed or local factors.
struct NonlinearField {
    femm::TrialSolution trial;
    femm::PlanarLoad load{};
    std::vector<double> flux, voltage;
    double peak = 0.;
};

inline femm::PlanarLoad motionLoad(FPProc &post, const std::string &gap)
{
    CComplex fx, fy;
    double torque;
    requireMotion(post.gapDCForceIntegral(gap,fx,fy) == FPProcError::NoError &&
                  post.gapDCTorqueIntegral(gap,torque) == FPProcError::NoError,
                  "missing nonlinear AGE load");
    return {fx.re,fy.re,torque,0.,0.};
}

inline void measureMotion(NonlinearField &field, FPProc &post, const std::string &gap,
                          const std::vector<double> &amps)
{
    field.load = motionLoad(post,gap);
    for (const auto &e : post.meshelem) {
        if (!post.blockproplist.at(e.blk).BHpoints) continue;
        const double b = std::hypot(e.B1.re,e.B2.re);
        requireMotion(std::isfinite(b),"nonfinite steel field");
        field.peak = std::max(field.peak,b);
    }
    requireMotion(field.peak > 0. && post.circproplist.size() == amps.size(),"missing steel or circuit");
    for (std::size_t i = 0; i < amps.size(); ++i) {
        requireMotion(abs(post.circproplist[i].Amps-CComplex(amps[i])) < 1.e-12,"incorrect phase drive");
        field.flux.push_back(post.GetFluxLinkage(i).re);
        field.voltage.push_back(post.GetVoltageDrop(i).re);
    }
}

// A failed edit must preserve both the compressed view and the public
// solved state. The next repeat also tests survival of the private seed.
inline void rejectMotion(femm::AnalysisSession &session, femm::FSolverAnalysisBackend &backend,
                         const std::string &gap, femm::AnalysisSession::RotorMotion bad,
                         const NonlinearField &before, bool nativeOutputs = false)
{
    const auto view = session.logicalView();
    const auto angles = session.airGapPositioning();
    bad.dynamicX = .003;
    try {
        session.setEccentricPosition(session.model().airGap(gap),bad,25.);
        throw std::runtime_error("accepted collapsed orbit");
    } catch (const std::runtime_error &e) {
        requireMotion(std::string(e.what()).find("clearance") != std::string::npos &&
                      view == session.logicalView() && angles == session.airGapPositioning() &&
                      backend.hasNativeSessionResult(),"rejected motion changed geometry or field");
    }
    if (nativeOutputs) {
        const auto out = femm::NativeMachineOutputs::evaluate(backend, gap, true);
        requireMotion(out.fx == before.load.fx && out.fy == before.load.fy &&
                      out.torque == before.load.torque && out.peakSteel == before.peak &&
                      out.circuits.size() == before.flux.size(), "rejection damaged native results");
        for (std::size_t i = 0; i < before.flux.size(); ++i)
            requireMotion(out.circuits[i].linkage == before.flux[i] &&
                          out.circuits[i].voltage == before.voltage[i], "rejection damaged winding");
        return;
    }
    FPProc post;
    requireMotion(post.OpenNativeDocument(session.model().problem(),backend),"lost solution on rejection");
    const auto load = motionLoad(post,gap);
    requireMotion(load.fx == before.load.fx && load.fy == before.load.fy &&
                  load.torque == before.load.torque,"rejection damaged solved field");
    for (std::size_t i = 0; i < before.flux.size(); ++i)
        requireMotion(post.GetFluxLinkage(i).re == before.flux[i],"linkage changed on rejection");
}

struct NewtonWork {
    std::size_t factors = 0, hits = 0, symbolic = 0, lagged = 0;
    double full = 0., interior = 0., recovery = 0., factorTime = 0.;
};

inline NewtonWork checkNewtonWork(const femm::NativeStaticSolveReport &r, NewtonPath path)
{
    NewtonWork total;
    const bool ordinary = path == NewtonPath::Ordinary;
    requireMotion(ordinary ? r.newtonSteps.empty() : r.newtonSteps.size()+1 == r.assemblies,
                  "unexpected Newton solve path");
    for (const auto &s : r.newtonSteps) {
        requireMotion(r.domains && s.fullResidual >= 0. && s.fullResidual <= 1.e-5 &&
                      s.interiorResidual >= 0. && s.interiorResidual <= 1.e-8,
                      "recovered Newton equation failed");
        if (path == NewtonPath::Lagged) {
            requireMotion(s.applications && s.pcgResidual >= 0. && s.pcgResidual <= 1.e-5 &&
                          !s.factorBuilds && (total.lagged || s.laggedBuilds),"missing M6 block inverse");
        } else {
            requireMotion(s.traceResidual >= 0. && s.traceResidual <= 1.e-5 &&
                          s.loadBuilds == r.domains && s.factorBuilds+s.factorHits == r.domains &&
                          s.schurBuilds+s.schurHits == r.domains,"incomplete local elimination");
            if (path == NewtonPath::Exact)
                requireMotion(!s.factorHits && s.symbolicBuilds+s.symbolicHits == r.domains,
                              "nonlinear numeric reuse");
            else
                requireMotion(total.factors ? !s.factorBuilds && !s.schurBuilds : s.factorBuilds > 0,
                              "hybrid operator lifetime mismatch");
        }
        total.full = std::max(total.full,s.fullResidual);
        total.interior = std::max(total.interior,s.interiorResidual);
        total.factors += s.factorBuilds;
        total.hits += s.factorHits;
        total.symbolic += s.symbolicHits;
        total.lagged += s.laggedBuilds;
        total.recovery += s.recoverySeconds;
        total.factorTime += s.factorSeconds;
    }
    return total;
}

inline NonlinearField solveMotion(femm::AnalysisSession &session, femm::FSolverAnalysisBackend &backend,
    NewtonPath path, const std::string &name, const char *point, bool seed, const std::string &gap,
    const std::vector<double> &amps, const NonlinearField *reference, FPProc &post)
{
    using Clock = std::chrono::steady_clock;
    using Status = femm::NativeStaticSolveReport::Status;
    NonlinearField field;
    const auto start = Clock::now();
    field.trial = session.solve();
    const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
    const auto &attempt = backend.nativeSolveReport();
    const auto &r = attempt.first;
    requireMotion(r.seedUsed == seed && r.status == Status::Converged &&
                  attempt.coldRetry.status == Status::NotRun && r.finalNonlinearResidual >= 0. &&
                  r.finalNonlinearResidual <= session.model().problem().Precision &&
                  !session.materializationCount() && backend.nativeOrderingBuildCount() == 1,
                  "unexpected seed, retry, residual or ordering on "+name+" at "+point);
    const auto work = checkNewtonWork(r,path);
    requireMotion(post.OpenNativeDocument(session.model().problem(),backend),"cannot open nonlinear field");
    measureMotion(field,post,gap,amps);
    const auto &ref = reference ? *reference : field;
    double da = 0., flux = 0., volts = 0.;
    if (reference) {
        const auto nodal = compareNodalSolutions(ref.trial,field.trial);
        requireMotion(nodal.passed,nodal.message);
        da = nodal.maxAbsoluteError;
    }
    const auto delta = [](double x,double y,double absolute,double relative) {
        const double d = std::abs(x-y);
        requireMotion(d <= absolute+relative*std::abs(x),"nonlinear field output mismatch");
        return d;
    };
    for (std::size_t i = 0; i < amps.size(); ++i) {
        flux = std::max(flux,delta(ref.flux.at(i),field.flux[i],1.e-9,1.e-5));
        volts = std::max(volts,delta(ref.voltage.at(i),field.voltage[i],1.e-10,1.e-6));
    }
    const double fx = delta(ref.load.fx,field.load.fx,1.e-6,1.e-3);
    const double fy = delta(ref.load.fy,field.load.fy,1.e-6,1.e-3);
    const double torque = delta(ref.load.torque,field.load.torque,1.e-7,1.e-3);
    std::cout << "N4 point=" << point << " path=" << name << " seed=" << r.seedUsed
              << " nodes=" << session.logicalView()->nodeCount() << " rows=" << (path == NewtonPath::Ordinary || path == NewtonPath::Lagged ?
                    session.logicalView()->nodeCount() : r.retainedDofs)
              << " assemblies=" << r.assemblies << " iterations=" << r.linearIterations
              << " factors=" << work.factors << " hits=" << work.hits << " symbolic=" << work.symbolic
              << " lagged=" << work.lagged << " residual=" << r.finalNonlinearResidual
              << " full_R=" << work.full << " private_R=" << work.interior
              << " factor_s=" << work.factorTime << " recovery_s=" << work.recovery << " solve_s=" << elapsed
              << " peak_T=" << field.peak << " Fx=" << field.load.fx << " Fy=" << field.load.fy
              << " torque=" << field.load.torque << " dA=" << da << " dFlux=" << flux << " dV=" << volts
              << " dFx=" << fx << " dFy=" << fy << " dT=" << torque;
    for (std::size_t i = 0; i < amps.size(); ++i)
        std::cout << " I" << i << "=" << amps[i] << " flux" << i << "=" << field.flux[i];
    std::cout << std::endl;
    return field;
}

} // namespace xfemm_test
#endif
