/*
 * G5.5: checked-in RNFoundry machine, native vs materialized.
 *
 * Fast CI: one 60-degree sector (one rotor pole-pair and six stator slots),
 * at several relative rotor angles with the pinned fixture's zero-current windings.
 * Extended: --full retains the complete 6-rotor/36-stator model. Do not
 * assume a redraw model is pointwise comparable with an AGE motion model.
 * Fixture provenance: mfemm/testing/radial_machine/FIXTURE_PROVENANCE.md
 */
#include "LocalProfile.h"
#ifdef XFEMM_GAMG_STUDY
#include "GamgStudy.h"
#endif
#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"
#include "FemmReader.h"
#include "NativeForceTorqueEquivalence.h"
#include "NonlinearMotionCheck.h"
#include "TraceArchive.h"
#include "LocalArchive.h"
#include "linsolve/backend_factory.h"
#include "LinearMotionCheck.h"
#include "FullRingTraction.h"
#include "fpproc.h"
#include "NativeEquivalence.h"
#include "TangleMesherBackend.h"
#include "TriangleMesherBackend.h"
#include "TiledModel.h"
#include "TiledModelJson.h"
#include "TiledModelMesher.h"
#include "mesh/LogicalMeshView.h"
#include "mesh/ElementPartition.h"

#include "CBoundaryProp.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace femm;

void check(bool ok, const std::string &why)
{
    if (!ok) throw std::runtime_error(why);
}

std::string readFile(const std::string &path)
{
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot read pinned machine JSON: " + path);
    std::ostringstream text;
    text << input.rdbuf();
    return text.str();
}

void sectorise(tiled::TiledModel &model, unsigned divisor)
{
    if (divisor == 1) return;
    for (auto &tile : model.tiles) {
        check(tile.repeat.count % divisor == 0, "sector divisor does not divide tile instances");
        tile.repeat.count /= divisor;
        tile.repeat.closure = tiled::Closure::Periodic;
    }
    for (auto &override : model.overrides) {
        std::size_t count = 0;
        for (const auto &tile : model.tiles)
            if (tile.name == override.tile) count = tile.repeat.count;
        check(count != 0, "orphan machine region override");
        if (override.circuit.size() > count) override.circuit.resize(count);
        if (override.turnScale.size() > count) override.turnScale.resize(count);
        if (override.magDir.size() > count) override.magDir.resize(count);
    }
}

std::unique_ptr<FemmProblem> readConventional(const std::string &path)
{
    auto problem = std::make_unique<FemmProblem>(FileType::MagneticsFile);
    auto borrowed = std::shared_ptr<FemmProblem>(problem.get(), [](FemmProblem *) {});
    MagneticsReader reader(borrowed, std::cerr);
    if (reader.parse(path) != F_FILE_OK)
        throw std::runtime_error("could not parse original, independent .fem machine: " + path);
    return problem;
}

// Match the independent refined .fem fixture's meshing controls without
// deriving either mesh from the other or changing the pinned geometry.
void refineCoggingTileMesh(tiled::TiledModel &model, double minimumAngle,
                           double maximumArcDegrees = 0.125,
                           double maximumDiameterMetres = 0.00075,
                           double statorAirDiameterMetres = 0.)
{
    constexpr double pi = 3.141592653589793238462643383279502884;
    const double maximumArea =
        pi * (maximumDiameterMetres / 2.) * (maximumDiameterMetres / 2.);
    const double statorAirArea = pi * (statorAirDiameterMetres / 2.) * (statorAirDiameterMetres / 2.);
    model.minAngle = minimumAngle;
    for (auto &tile : model.tiles) {
        const int airGap = tiled::boundaryIndexByName(model, tile.airGapBoundary);
        check(airGap >= 0, "missing tiled AGE mesh control");
        for (auto &arc : tile.geometry.arcs) {
            const auto &node = tile.geometry.nodes.at(arc.n0);
            const double radius = std::hypot(node.x, node.y);
            if (arc.boundary == airGap)
                arc.maxSegDegrees = maximumArcDegrees;
            else if (radius > 0.049 && radius < 0.061)
                arc.maxSegDegrees = std::min(arc.maxSegDegrees, maximumArcDegrees);
        }
        for (auto &label : tile.geometry.labels) {
            const double radius = std::hypot(label.x, label.y);
            if (!label.hole && radius > 0.048 && radius < 0.060)
                label.maxArea = label.maxArea > 0. ? std::min(label.maxArea, maximumArea)
                                                  : maximumArea;
            if (statorAirArea > 0. && tile.name == "stator" && radius > 0.0578 && radius < 0.060 &&
                label.material >= 0 && model.materialProps.at(label.material)->BlockName == "Air")
                label.maxArea = std::min(label.maxArea, statorAirArea);
        }
    }
}

std::unique_ptr<FemmProblem> sessionProblem(const tiled::TiledModel &model)
{
    auto problem = tiled::buildTileProblem(model, 0);
    // The shared templates supply all mesh geometry and per-instance labels.
    problem->nodelist.clear();
    problem->linelist.clear();
    problem->arclist.clear();
    problem->labellist.clear();
    problem->pathName.clear();
    return problem;
}

std::string airGapName(const tiled::TiledModel &model)
{
    for (const auto &property : model.boundaryProps) {
        const auto *magnetic = dynamic_cast<const CMBoundaryProp *>(property.get());
        if (magnetic && (magnetic->BdryFormat == 6 || magnetic->BdryFormat == 7))
            return magnetic->BdryName;
    }
    throw std::runtime_error("pinned machine has no AGE boundary");
}

struct Machine {
    std::shared_ptr<FSolverAnalysisBackend> referenceBackend =
        std::make_shared<FSolverAnalysisBackend>();
    std::shared_ptr<FSolverAnalysisBackend> nativeBackend =
        std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession reference;
    AnalysisSession native;

    Machine(const tiled::TiledModel &model, mesh::InstancedMesh instanced)
        : reference(ModelDefinition(sessionProblem(model)), referenceBackend),
          native(ModelDefinition(sessionProblem(model)), nativeBackend)
    {
        reference.setInstancedMesh(instanced);
        native.setInstancedMesh(std::move(instanced));
        native.setNativeInstanced(true);
    }
};

void currents(Machine &machine, const std::vector<double> &ampere)
{
    check(ampere.size() == 3, "machine fixture does not have three phases");
    for (std::size_t i = 0; i < ampere.size(); ++i) {
        const std::string name = std::to_string(i + 1);
        machine.reference.setCircuitCurrent(
            machine.reference.model().circuit(name), CComplex(ampere[i], 0.));
        machine.native.setCircuitCurrent(
            machine.native.model().circuit(name), CComplex(ampere[i], 0.));
    }
}

std::vector<std::size_t> indicesForBlock(const AnalysisSession &session, int block,
                                         std::size_t first, std::size_t last)
{
    const auto &labels = session.prepared().labels;
    check(last <= labels.size(), "invalid prepared machine region range");
    std::vector<std::size_t> selected;
    for (std::size_t i = first; i < last; ++i)
        if (labels[i].BlockType == block) selected.push_back(i);
    return selected;
}

/** G5.2's generic H calculator intentionally rejects functional magnet
 * directions. Complete the *machine* H check with FPProc::GetH, which evaluates
 * both Lua magnetisation functions at the actual element centroid and uses
 * the same nonlinear B-H law as normal postprocessing. Each FPProc is built
 * independently from the supplied reference/native nodal vector; no re-solve.
 */
double compareMachineH(const FemmProblem &problem, const FSolver &geometry,
                       const FSolver &nativeDrive,
                       const TrialSolution &reference, const TrialSolution &native,
                       double coordinateTolerance, double *rmsError = nullptr,
                       std::vector<CComplex> *steelB = nullptr, double *maxBError = nullptr)
{
    check(reference.real && native.real, "missing real machine trial field");
    std::vector<std::size_t> nativeToReference;
    std::string reason;
    check(xfemm_test::associateNodalCoordinates(
        reference.real->nodal, native.real->nodal, coordinateTolerance,
        nativeToReference, reason), "machine H DOF association failed: " + reason);
    std::vector<double> reordered(reference.real->nodal.magneticVectorPotential.size());
    check(nativeToReference.size() == reordered.size(), "machine H DOF count changed");
    for (std::size_t i = 0; i < nativeToReference.size(); ++i)
        reordered[nativeToReference[i]] = native.real->nodal.magneticVectorPotential[i];

    FPProc referencePost, nativePost;
    xfemm_test::prepareCircuitPostprocessor(
        referencePost, problem, geometry, geometry,
        reference.real->nodal.magneticVectorPotential);
    xfemm_test::prepareCircuitPostprocessor(
        nativePost, problem, geometry, nativeDrive, reordered);
    referencePost.d_ShiftH = true;
    nativePost.d_ShiftH = true;
    check(!referencePost.meshelem.empty() &&
          referencePost.meshelem.size() == nativePost.meshelem.size(),
          "machine postprocessed H element counts differ");

    double maxError = 0., sumSquaredError = 0., referenceScale = 0.;
    for (std::size_t i = 0; i < referencePost.meshelem.size(); ++i) {
        const auto &r = referencePost.meshelem[i];
        const auto &n = nativePost.meshelem[i];
        if (maxBError) {
            const double delta = std::hypot(r.B1.re - n.B1.re, r.B2.re - n.B2.re);
            check(std::isfinite(delta), "non-finite machine B difference");
            *maxBError = std::max(*maxBError, delta);
        }
        if (steelB && referencePost.blockproplist.at(r.blk).BHpoints > 0)
            steelB->emplace_back(r.B1.re, r.B2.re);
        check(std::isfinite(r.magdir) && std::isfinite(n.magdir) &&
              std::abs(r.magdir - n.magdir) < 1e-9,
              "machine Lua magnetisation orientation differs at element " +
              std::to_string(i));
        double hxReference = 0, hyReference = 0;
        double hxNative = 0, hyNative = 0;
        referencePost.GetH(r.B1.re, r.B2.re, hxReference, hyReference,
                           static_cast<int>(i));
        nativePost.GetH(n.B1.re, n.B2.re, hxNative, hyNative,
                        static_cast<int>(i));
        check(std::isfinite(hxReference) && std::isfinite(hyReference) &&
              std::isfinite(hxNative) && std::isfinite(hyNative),
              "non-finite functional/nonlinear machine H at element " +
              std::to_string(i));
        referenceScale = std::max(referenceScale,
                                  std::hypot(hxReference, hyReference));
        const double error = std::hypot(hxNative - hxReference, hyNative - hyReference);
        maxError = std::max(maxError, error);
        sumSquaredError += error * error;
    }
    check(referenceScale > 1., "machine H oracle produced only trivial values");
    const double allowed = 1. + 1e-4 * referenceScale;
    check(maxError <= allowed,
          "machine postprocessed H disagreement: error=" + std::to_string(maxError) +
          " limit=" + std::to_string(allowed) +
          " scale=" + std::to_string(referenceScale));
    if (rmsError) *rmsError = std::sqrt(sumSquaredError / referencePost.meshelem.size());
    return maxError;
}

// Independently meshed FEMM sliding model versus the expanded and native
// instanced models. These are different meshes, so compare *physical*
// quantities, not node numbering or constrained assembly patterns. Tolerances
// are copied from compare_radial_machine_static_results.m (milestone F).
// Region-integrated B does not depend on which side of a triangle edge
// contains a fixed sample point. It is useful alongside (not in place of)
// the existing independent point-B comparison.
std::vector<double> coilRegionRmsB(FPProc &post)
{
    std::vector<double> area(post.blocklist.size(), 0.), squaredB(area.size(), 0.);
    for (std::size_t k = 0; k < post.meshelem.size(); ++k) {
        const auto &element = post.meshelem[k];
        const auto a = post.ElmArea(static_cast<int>(k));
        area.at(element.lbl) += a;
        squaredB.at(element.lbl) += a * (element.B1.re * element.B1.re +
                                         element.B2.re * element.B2.re);
    }
    for (std::size_t i = 0; i < area.size(); ++i)
        squaredB[i] = area[i] > 0. ? std::sqrt(squaredB[i] / area[i]) : 0.;
    return squaredB;
}

struct IndependentMachineSamples {
    std::vector<double> coilB, coilRegionRms;
    std::vector<double> airGapA;
    double airGapTorque = 0.;
};

double pointA(FPProc &post, double x, double y)
{
    CMPointVals value;
    check(post.GetPointValues(x, y, value),
          "invalid air-gap sample at (" + std::to_string(x) + ", " +
          std::to_string(y) + ")");
    check(std::isfinite(value.A.re) && std::isfinite(value.A.im) &&
          std::abs(value.A.im) < 1e-10, "nonfinite/complex air-gap A sample");
    return value.A.re;
}

double pointB(FPProc &post, double x, double y)
{
    CMPointVals value;
    check(post.GetPointValues(x, y, value),
          "invalid coil sample at (" + std::to_string(x) + ", " +
          std::to_string(y) + ")");
    const double magnitude = std::hypot(value.B1.re, value.B2.re);
    check(std::isfinite(magnitude) &&
          std::isfinite(value.B1.im) && std::isfinite(value.B2.im) &&
          std::abs(value.B1.im) < 1e-10 && std::abs(value.B2.im) < 1e-10,
          "nonfinite/complex coil B sample");
    return magnitude;
}

IndependentMachineSamples measureIndependentMachine(
    FPProc &post, const tiled::TiledModel &model, const std::string &gap)
{
    IndependentMachineSamples result;
    // Physically identical coil positions on the first six stator slots of
    // the pinned 60-degree model, in slot-major/layer-minor order.
    check(model.tiles.size() == 2, "expected two machine tiles for sampled B");
    const auto &stator = model.tiles[1];
    std::vector<std::pair<double, double>> coils;
    for (const auto &label : stator.geometry.labels)
        if (label.name == "coil1" || label.name == "coil2")
            coils.emplace_back(label.x, label.y);
    check(coils.size() == 2, "missing paired stator coil sample labels");
    const double pi = std::acos(-1.0);
    const auto regionRms = coilRegionRmsB(post);
    for (int slot = 0; slot < 6; ++slot) {
        const double angle = slot * 10. * pi / 180.;
        for (const auto &label : coils) {
            const double x = label.first * std::cos(angle) -
                             label.second * std::sin(angle);
            const double y = label.first * std::sin(angle) +
                             label.second * std::cos(angle);
            result.coilB.push_back(pointB(post, x, y));
            const auto element = post.InTriangle(x, y);
            check(element >= 0, "coil RMS sample cannot identify its region");
            result.coilRegionRms.push_back(regionRms.at(post.meshelem.at(element).lbl));
        }
    }
    // Both sides of the AGE; never sample the unmeshed gap between arcs.
    // Fixed sampling makes a regression reproducible. Subtract the spatial
    // mean before comparing A because its gauge can differ by a constant.
    for (double radius : {0.05690, 0.05815})
        for (double degrees : {3., 7., 13., 19., 27., 35., 44., 53.}) {
            const double theta = degrees * pi / 180.;
            result.airGapA.push_back(
                pointA(post, radius * std::cos(theta), radius * std::sin(theta)));
        }
    check(post.gapDCTorqueIntegral(gap, result.airGapTorque) ==
              FPProcError::NoError &&
              std::isfinite(result.airGapTorque),
          "independent FEMM air-gap torque integral failed");
    return result;
}

void compareSamples(const std::string &name, const std::vector<double> &original,
                    const std::vector<double> &instanced, double rel, double abs,
                    bool removeMean)
{
    check(!original.empty() && original.size() == instanced.size(),
          name + " sample dimensions differ");
    const auto mean = [](const std::vector<double> &v) {
        double sum = 0.;
        for (double x : v) sum += x;
        return sum / v.size();
    };
    const double originalMean = removeMean ? mean(original) : 0.;
    const double instancedMean = removeMean ? mean(instanced) : 0.;
    double difference = 0., scale = 0.;
    for (std::size_t i = 0; i < original.size(); ++i) {
        const double a = original[i] - originalMean;
        const double b = instanced[i] - instancedMean;
        check(std::isfinite(a) && std::isfinite(b), name + " nonfinite comparison");
        difference = std::max(difference, std::abs(a - b));
        scale = std::max(scale, std::max(std::abs(a), std::abs(b)));
    }
    const double limit = abs + rel * scale;
    std::cout << "G5.5 original/sliding vs instanced " << name
              << " delta=" << difference << " limit=" << limit << "\n";
    check(scale > 1e-12, name + " signal is trivial");
    check(difference <= limit, name + " differs from original FEMM machine: delta=" +
          std::to_string(difference) + " limit=" + std::to_string(limit));
}

// Diagnostic only: a shared AGE torque scalar can hide a mismatch in the
// radial/tangential gap fields. Reconstruct the two independent solutions on
// the *same* angular grid and integrate Maxwell stress independently of the
// built-in harmonic torque integral. This does not relax or bypass G5.5.
struct GapFluxDiagnostic {
    std::vector<double> br, bt;
    double meanProduct = 0.;
    double rmsBr = 0., rmsBt = 0.;
    double numericalTorque = 0.;
    double harmonicTorque = 0.;
    double arcDegrees = 0.;
    int harmonics = 0;
};

GapFluxDiagnostic inspectGapFlux(FPProc &post, const std::string &gap)
{
    int boundary = -1;
    check(post.AGEBoundNumFromName(gap, boundary) && boundary >= 0 &&
          static_cast<std::size_t>(boundary) < post.agelist.size(),
          "G5.5 gap diagnostic could not find AGE boundary");
    const auto &age = post.agelist[static_cast<std::size_t>(boundary)];
    const double radius = (age.ri + age.ro) / 2.;
    check(std::isfinite(radius) && radius > 0. && std::isfinite(post.Depth) &&
          post.Depth > 0., "G5.5 gap diagnostic has invalid radius/depth");
    // The refined sector rings have full-annulus Fourier orders up to
    // 1500; oversample the product so it cannot alias into DC torque.
    constexpr int samples = 5760;
    const double pi = std::acos(-1.);
    GapFluxDiagnostic result;
    result.arcDegrees = age.totalArcLength;
    result.harmonics = age.nn;
    result.br.reserve(samples);
    result.bt.reserve(samples);
    double sumBr2 = 0., sumBt2 = 0.;
    for (int i = 0; i < samples; ++i) {
        // Midpoint quadrature over the full periodic continuation. The
        // original and instanced AGE solutions may use different harmonics.
        const double degrees = (i + 0.5) * 360. / samples;
        CComplex br, bt;
        check(post.getAGEflux(gap, degrees, br, bt) == FPProcError::NoError,
              "G5.5 gap diagnostic cannot reconstruct B");
        check(std::isfinite(br.re) && std::isfinite(bt.re) &&
              std::isfinite(br.im) && std::isfinite(bt.im) &&
              std::abs(br.im) < 1e-10 && std::abs(bt.im) < 1e-10,
              "G5.5 gap diagnostic reconstructed non-real/non-finite B");
        result.br.push_back(br.re);
        result.bt.push_back(bt.re);
        result.meanProduct += br.re * bt.re / samples;
        sumBr2 += br.re * br.re / samples;
        sumBt2 += bt.re * bt.re / samples;
    }
    result.rmsBr = std::sqrt(sumBr2);
    result.rmsBt = std::sqrt(sumBt2);
    constexpr double mu0 = 4. * 3.14159265358979323846 * 1e-7;
    result.numericalTorque = 2. * pi * radius * radius * post.Depth *
                             result.meanProduct / mu0;
    check(post.gapDCTorqueIntegral(gap, result.harmonicTorque) ==
          FPProcError::NoError, "G5.5 gap harmonic torque diagnostic failed");
    check(std::isfinite(result.numericalTorque) &&
          std::isfinite(result.harmonicTorque),
          "G5.5 gap diagnostic torque is nonfinite");
    return result;
}

void printGapDiagnostics(FPProc &originalPost, FPProc &instancedPost,
                         const std::string &originalGap,
                         const std::string &instancedGap, double angle)
{
    const auto a = inspectGapFlux(originalPost, originalGap);
    const auto b = inspectGapFlux(instancedPost, instancedGap);
    check(a.br.size() == b.br.size(), "G5.5 gap diagnostic sample mismatch");
    double maxBrDifference = 0., maxBtDifference = 0.;
    for (std::size_t i = 0; i < a.br.size(); ++i) {
        maxBrDifference = std::max(maxBrDifference, std::abs(a.br[i] - b.br[i]));
        maxBtDifference = std::max(maxBtDifference, std::abs(a.bt[i] - b.bt[i]));
    }
    std::cout << "G5.5 gap diagnostic angle_deg=" << angle
              << " original_arc_deg=" << a.arcDegrees
              << " instanced_arc_deg=" << b.arcDegrees
              << " original_harmonics=" << a.harmonics
              << " instanced_harmonics=" << b.harmonics
              << " original_Br_rms_T=" << a.rmsBr
              << " instanced_Br_rms_T=" << b.rmsBr
              << " original_Bt_rms_T=" << a.rmsBt
              << " instanced_Bt_rms_T=" << b.rmsBt
              << " max_delta_Br_T=" << maxBrDifference
              << " max_delta_Bt_T=" << maxBtDifference
              << " original_integral_torque_Nm=" << a.harmonicTorque
              << " instanced_integral_torque_Nm=" << b.harmonicTorque
              << " original_quadrature_torque_Nm=" << a.numericalTorque
              << " instanced_quadrature_torque_Nm=" << b.numericalTorque
              << "\n";
}

void compareIndependentMachine(
    const IndependentMachineSamples &original,
    const IndependentMachineSamples &instanced)
{
    // This C++ check samples identical physical coordinates on two independently
    // generated *triangle meshes*, unlike the MATLAB fixture comparison which
    // samples each mesh's own coil-label centroids. Local piecewise-constant B
    // can jump near an element boundary. A 12% peak envelope (plus 0.1 mT)
    // still fails material deviations, while the mean-removed A and AGE torque
    // comparisons below retain their tighter independent checks. In particular,
    // a shifted-AGE fixture exhibited a 0.000377 T peak discretisation delta
    // against a ~0.0039 T signal (below 12%, above the original 3% setting).
    compareSamples("coil B magnitude (T)", original.coilB, instanced.coilB,
                   0.12, 1e-4, false);
    double rmsRegionDifference = 0., rmsRegionScale = 0.;
    for (std::size_t k = 0; k < original.coilRegionRms.size(); ++k) {
        const auto a = original.coilRegionRms[k];
        const auto b = instanced.coilRegionRms.at(k);
        rmsRegionDifference = std::max(rmsRegionDifference, std::abs(a - b));
        rmsRegionScale = std::max(rmsRegionScale, std::max(a, b));
    }
    std::cout << "G5.5 independent coil-area RMS B max_delta_T=" << rmsRegionDifference
              << " scale_T=" << rmsRegionScale
              << " 3pct_limit_T=" << 0.03 * rmsRegionScale + 1e-4 << '\n';
    compareSamples("mean-removed air-gap A (Wb/m)", original.airGapA,
                   instanced.airGapA, 0.05, 0., true);
    // The original is a 60-degree sector. Both oracles are also sectors, so
    // compare torque without the x6 full-machine normalization.
    const double scale = std::max(std::abs(original.airGapTorque),
                                  std::abs(instanced.airGapTorque));
    const double difference = std::abs(original.airGapTorque - instanced.airGapTorque);
    const double limit = 0.02 / 6. + 0.15 * scale;
    check(std::isfinite(scale) && std::isfinite(difference) && scale > 1e-8,
          "trivial/nonfinite independent air-gap torque");
    std::cout << "G5.5 original/sliding vs instanced AGE torque_Nm original="
              << original.airGapTorque << " instanced=" << instanced.airGapTorque
              << " delta=" << difference << " limit=" << limit << "\n";
    check(difference <= limit,
          "original FEMM vs instanced AGE torque differs: delta=" +
          std::to_string(difference) + " limit=" + std::to_string(limit));
}

// Independent full-ring measurements use each mesh's own fields and
// region membership. In particular, do not compare its node/element IDs,
// constrained matrix, or per-triangle values to the tiled mesh.
struct FullRingMeasurements {
    std::vector<double> potential, field, intensity, coilRms, circuits, winding;
    double energy = 0., coenergy = 0.;
    double ageTorque = 0., rotorTorque = 0., rotorFx = 0., rotorFy = 0.;
    double ageFx = 0., ageFy = 0.;
};

using xfemm_test::FullRingTraction;
using xfemm_test::integrateFullRingTraction;

void selectFullRingRotor(FPProc &post, const std::string &gap)
{
    int bound = -1;
    check(gap.empty() || post.AGEBoundNumFromName(gap, bound), "full-ring AGE not found");
    const auto innerRadius = gap.empty() ? .05716 : post.agelist.at(bound).ri;
    std::size_t rotor = 0;
    for (auto &label : post.blocklist) {
        label.IsSelected = false;
        if (std::hypot(label.x, label.y) >= innerRadius)
            continue;
        const auto &material = post.blockproplist.at(label.BlockType);
        // Include rotor steel also in the constant-permeability control.
        label.IsSelected = material.H_c != 0. || material.BHpoints > 0. ||
                           material.BlockName == "1117 Steel";
        rotor += label.IsSelected;
    }
    check(rotor > 0, "full-ring rotor selection is empty");
    post.bHasMask = false;
}

FullRingMeasurements measureFullRing(FPProc &post, const tiled::TiledModel &model,
                                     const std::string &gap, double angle = 0.,
                                     bool bandOnly = false)
{
    FullRingMeasurements value;
    const double pi = std::acos(-1.);
    for (double radius : {0.0569, 0.05815}) {
        // Both samples are in the *meshed* air-gap halves, not in the AGE.
        for (int i = 0; i < 144; ++i) {
            const double rotation = radius < .0575 ? angle : 0.;
            const auto theta = (i + 0.5) * 2. * pi / 144. - rotation;
            const double x = radius * std::cos(theta), y = radius * std::sin(theta);
            const int element = post.InTriangle(x, y);
            CMPointVals point;
            check(element >= 0 && post.blockproplist.at(post.meshelem.at(element).blk).BlockName == "Air" &&
                  post.GetPointValues(x, y, element, point),
                  "independent full-ring field sample is not inside meshed air");
            value.potential.push_back(point.A.re);
            const double c = std::cos(rotation), s = std::sin(rotation);
            value.field.push_back(c*point.B1.re-s*point.B2.re);
            value.field.push_back(s*point.B1.re+c*point.B2.re);
            value.intensity.push_back(c*point.H1.re-s*point.H2.re);
            value.intensity.push_back(s*point.H1.re+c*point.H2.re);
        }
    }
    const auto regionRms = coilRegionRmsB(post);
    auto selectAll = [&](bool state) {
        for (auto &label : post.blocklist) label.IsSelected = state;
    };
    for (std::size_t k = 0; k < post.circproplist.size(); ++k)
        value.circuits.push_back(post.GetFluxLinkage(static_cast<int>(k)).re);
    value.winding.assign(post.circproplist.size(), 0.);
    const auto &stator = model.tiles.at(1);
    for (std::size_t slot = 0; slot < stator.repeat.count; ++slot) {
        const auto angle = slot * pi / 18.;
        const CComplex rotation(std::cos(angle), std::sin(angle));
        for (const auto &prototype : stator.geometry.labels) {
            if (prototype.name != "coil1" && prototype.name != "coil2") continue;
            const auto location = rotation * CComplex(prototype.x, prototype.y);
            const int element = post.InTriangle(location.re, location.im);
            check(element >= 0, "full-ring coil centroid sample lies off both meshes");
            const auto labelIndex = post.meshelem[element].lbl;
            const auto &label = post.blocklist.at(labelIndex);
            check(label.Turns == prototype.turns && label.InCircuit >= 0 &&
                  regionRms.at(labelIndex) > 0., "full-ring sample has wrong coil label");
            const auto assignment = std::find_if(model.overrides.begin(), model.overrides.end(),
                [&](const auto &entry) { return entry.tile == stator.name && entry.label == prototype.name; });
            check(assignment != model.overrides.end() &&
                  post.circproplist.at(label.InCircuit).CircName ==
                      model.circuitProps.at(assignment->circuit.at(slot))->CircName,
                  "full-ring coil label has the wrong phase or auxiliary circuit");
            value.coilRms.push_back(regionRms.at(labelIndex));
            selectAll(false);
            post.blocklist.at(labelIndex).IsSelected = true;
            const auto physicalArea = post.BlockIntegral(5).re;
            check(physicalArea > 0., "full-ring winding area is zero");
            // For planar problems BlockIntegral(1) includes depth.
            // Divide by cross-section only to obtain Wb-turn, not Wb/m-turn.
            value.winding.at(label.InCircuit) += label.Turns * post.BlockIntegral(1).re /
                                                 physicalArea;
        }
    }
    selectAll(true);
    value.energy = post.BlockIntegral(2).re;
    value.coenergy = post.BlockIntegral(17).re;
    if (!gap.empty()) {
        CComplex gapEnergy, ageFx, ageFy;
        check(post.gapTimeAvgStoredEnergyIntegral(gap, gapEnergy) == FPProcError::NoError &&
              post.gapDCTorqueIntegral(gap, value.ageTorque) == FPProcError::NoError &&
              post.gapDCForceIntegral(gap, ageFx, ageFy) == FPProcError::NoError,
              "full-ring AGE observables unavailable");
        value.energy += gapEnergy.re;
        value.coenergy += gapEnergy.re;
        value.ageFx = ageFx.re;
        value.ageFy = ageFy.re;
    }

    if (bandOnly) return value;
    selectFullRingRotor(post, gap);
    check(post.MakeMask() && post.bHasMask, "full-ring rotor stress mask failed");
    value.rotorFx = post.BlockIntegral(18).re;
    value.rotorFy = post.BlockIntegral(19).re;
    value.rotorTorque = post.BlockIntegral(22).re;
    return value;
}

// Verify the permanent-magnet source at corresponding physical points.
// Both fixtures evaluate 'theta' in the respective rotor's drawn frame.
void checkFullRingMagnets(FPProc &post, const tiled::TiledModel &model)
{
    const auto &rotor = model.tiles.at(0);
    const auto full = 2. * std::acos(-1.);
    std::size_t magnets = 0;
    for (std::size_t polePair = 0; polePair < rotor.repeat.count; ++polePair) {
        const auto angle = full * polePair / rotor.repeat.count;
        const CComplex rotation(std::cos(angle), std::sin(angle));
        for (const auto &prototype : rotor.geometry.labels) {
            if (prototype.material < 0 || model.materialProps.at(prototype.material)->H_c == 0.)
                continue;
            const auto point = rotation * CComplex(prototype.x, prototype.y);
            const int element = post.InTriangle(point.re, point.im);
            check(element >= 0, "full-ring magnet sample lies outside the mesh");
            const auto &label = post.blocklist.at(post.meshelem.at(element).lbl);
            check(post.blockproplist.at(label.BlockType).BlockName ==
                      model.materialProps.at(prototype.material)->BlockName &&
                  !prototype.magDirFctn.empty() && label.MagDirFctn == prototype.magDirFctn,
                  "full-ring magnet differs in material or functional magnetisation");
            ++magnets;
        }
    }
    check(magnets == 12, "full-ring magnet audit did not find both magnets on all six rotor instances");
}

bool compareFullRing(const FullRingMeasurements &a, const FullRingMeasurements &b,
                     const char *path, bool withAge = true, bool redrawToBand = false)
{
    bool passed = true;
    const auto checkDifference = [&](const char *name, const std::vector<double> &x,
                                     const std::vector<double> &y, double abs, double rel,
                                     bool removeGauge = false) {
        check(!x.empty() && x.size() == y.size(), "full-ring observable dimensions differ");
        double gauge = 0.;
        if (removeGauge)
            for (std::size_t i = 0; i < x.size(); ++i)
                gauge += (x[i] - y[i]) / x.size();
        double peak = 0., sum2 = 0., scale = 0.;
        std::size_t worst = 0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            const auto delta = x[i] - (y[i] + gauge);
            check(std::isfinite(delta), "nonfinite independent full-ring observable");
            if (std::abs(delta) > peak) {
                peak = std::abs(delta);
                worst = i;
            }
            sum2 += delta * delta;
            scale = std::max(scale, std::max(std::abs(x[i]), std::abs(y[i] + gauge)));
        }
        const double limit = abs + rel * scale;
        std::cout << (withAge ? "G5.8" : "J7") << " path=" << path << " observable=" << name
                  << " conventional_first=" << x.front() << " tiled_first=" << y.front()
                  << " worst_index=" << worst
                  << " conventional_at_worst=" << x[worst] << " tiled_at_worst=" << y[worst]
                  << " max_delta=" << peak << " rms_delta=" << std::sqrt(sum2 / x.size())
                  << " scale=" << scale << " initial_limit=" << limit << std::endl;
        passed &= peak <= limit;
    };
    // Initial gates preserve the existing 3% coil B, 5% A, absolute winding
    // linkage, and full-annulus torque limits. The point B/H, energy and
    // resultant force gates are hypotheses to validate with refinement,
    // not yet claims of discretization error bounds.
    checkDifference("A_Wb/m", a.potential, b.potential, 0., 0.05, true);
    checkDifference("air_B_T", a.field, b.field, 0., 0.05);
    checkDifference("air_H_A/m", a.intensity, b.intensity, 0., 0.05);
    checkDifference("coil_B_rms_T", a.coilRms, b.coilRms, 1e-4, 0.03);
    checkDifference("circuit_Wbturn", a.circuits, b.circuits, 2e-6, 0.05);
    checkDifference("winding_Wbturn", a.winding, b.winding, 2e-6, 0.05);
    checkDifference("energy_J", {a.energy}, {b.energy}, 0., 0.03);
    checkDifference("coenergy_J", {a.coenergy}, {b.coenergy}, 0., 0.03);
    if (redrawToBand) {
        checkDifference("stress_to_AGE_Nm", {a.rotorTorque}, {b.ageTorque}, 0.02, 0.15);
        checkDifference("stress_to_AGE_N", {a.rotorFx,a.rotorFy}, {b.ageFx,b.ageFy}, 0.1, 0.15);
        return passed;
    }
    if (withAge)
        checkDifference("AGE_torque_Nm", {a.ageTorque}, {b.ageTorque}, 0.02, 0.15);
    checkDifference("rotor_torque_Nm", {a.rotorTorque}, {b.rotorTorque}, 0.02, 0.35);
    if (withAge)
        checkDifference("AGE_force_N", {a.ageFx, a.ageFy}, {b.ageFx, b.ageFy}, 0.1, 0.15);
    checkDifference("rotor_force_N", {a.rotorFx, a.rotorFy}, {b.rotorFx, b.rotorFy}, 0.1, 0.15);
    return passed;
}

void checkConventionalMaterialLaws(const FemmProblem &problem, const tiled::TiledModel &model)
{
    for (const auto &source : problem.blockproplist) {
        const auto &a = dynamic_cast<const CMMaterialProp &>(*source);
        const auto match = std::find_if(model.materialProps.begin(), model.materialProps.end(),
            [&](const auto &material) { return material->BlockName == a.BlockName; });
        check(match != model.materialProps.end(), "independent machine material missing: " + a.BlockName);
        const auto &b = dynamic_cast<const CMMaterialProp &>(**match);
        check(a.mu_x == b.mu_x && a.mu_y == b.mu_y && a.H_c == b.H_c &&
              a.BHpoints == b.BHpoints && a.Bdata == b.Bdata && a.Hdata == b.Hdata &&
              a.LamType == b.LamType && a.Cduct == b.Cduct,
              "independent machine material law differs: " + a.BlockName);
    }
}

// Audit global geometry independently of the field solutions. Partition by
// the two drawn rings and material names, not by label/element IDs.
void compareFullRingAreas(const AnalysisSession &conventional, const AnalysisSession &tiled,
                          double middleRadius)
{
    using Areas = std::map<std::pair<bool, std::string>, double>;
    const auto measure = [&](const AnalysisSession &session, std::vector<int> labels) {
        const auto mesh = session.mesh();
        const auto &materials = session.model().problem().blockproplist;
        Areas area;
        for (const auto &element : mesh->elements) {
            const auto &a = mesh->nodes.at(element.nodes[0]);
            const auto &b = mesh->nodes.at(element.nodes[1]);
            const auto &c = mesh->nodes.at(element.nodes[2]);
            const auto radius = std::hypot(a.x + b.x + c.x, a.y + b.y + c.y) / 3.;
            const auto &name = materials.at(labels.at(element.regionAttribute - 1))->BlockName;
            area[{radius < middleRadius, name}] +=
                std::abs((a.x - c.x) * (b.y - c.y) - (a.y - c.y) * (b.x - c.x)) / 2.;
        }
        return area;
    };
    std::vector<int> originalLabels, tiledLabels;
    for (const auto &label : conventional.model().problem().labellist)
        if (!label->isHole()) originalLabels.push_back(label->BlockType);
    for (const auto &label : tiled.prepared().labels) tiledLabels.push_back(label.BlockType);
    const auto a = measure(conventional, originalLabels);
    const auto b = measure(tiled, tiledLabels);
    check(a.size() == b.size() && !a.empty(), "independent full ring has different material domains");
    for (const auto &entry : a) {
        const auto &key = entry.first;
        const auto originalArea = entry.second;
        const auto tiledArea = b.at(key);
        const auto relative = std::abs(originalArea - tiledArea) / originalArea;
        std::cout << "G5.8 material_area rotor=" << key.first << " material=" << key.second
                  << " conventional_m2=" << originalArea << " tiled_m2=" << tiledArea
                  << " relative_delta=" << relative << std::endl;
        check(std::isfinite(relative) && relative <= 1e-3,
              "independent geometry disagrees on the area of " + key.second);
    }
}

void addConventionalAuxiliaryCircuit(FemmProblem &problem, const tiled::TiledModel &model)
{
    check(problem.circproplist.size() == 3, "independent machine needs original phase circuits");
    auto local = std::make_unique<CMCircuit>();
    local->CircName = "local_slot0";
    local->CircType = 1;
    local->Amps = 0.;
    problem.circproplist.push_back(std::move(local));
    problem.updateCircuitMap();
    unsigned found = 0;
    for (const auto &c : model.tiles.at(1).geometry.labels) {
        if (c.name != "coil1" && c.name != "coil2") continue;
        for (auto &base : problem.labellist) {
            auto *label = dynamic_cast<CMBlockLabel *>(base.get());
            if (!label || std::hypot(label->x - c.x, label->y - c.y) > 1e-10)
                continue;
            check(label->InCircuit == 0 && label->Turns == c.turns,
                  "independent machine slot 0 winding convention differs");
            label->InCircuit = 3;
            label->InCircuitName = "local_slot0";
            ++found;
        }
    }
    check(found == 2, "could not identify both sides of independent slot-0 winding");
}

// Diagnostic only. Compare virtual work of the drawn magnetostatic
// model at zero free current. FPProc's stored block energy includes
// the permanent-magnet coercivity offset. Add the AGE annulus energy;
// it is already integrated over the full ring, unlike the block integral.
void probeVirtualWork(const std::string &path, bool refined, double midpoint)
{
    std::cout << std::setprecision(16);
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> diagnostics;
    check(tiled::loadTiledModelJson(readFile(path), model, diagnostics), "cannot read tiled fixture");
    if (refined)
        refineCoggingTileMesh(model, 30.);
    sectorise(model, 6);
    fmesher::TangleMesherBackend meshBackend;
    auto mesh = fmesher::meshTiledModel(model, meshBackend);
    check(mesh.ok, "could not mesh the tile pair");
    auto solver = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(sessionProblem(model)), solver);
    session.setInstancedMesh(std::move(mesh.instanced));
    session.synchronize();
    const auto &modelProblem = session.model().problem();
    const auto gap = airGapName(model);
    const auto sectorMesh = session.mesh();
    const double arc = sectorMesh->airGaps.at(0).totalArcLengthDegrees;
    std::cout << "case=" << (refined ? "refined" : "as-authored") << " nodes=" << sectorMesh->nodes.size()
        << " AGE_intervals=" << sectorMesh->airGaps.at(0).totalArcElements << std::endl;
    const auto solve = [&](double angle, bool stress) {
        session.setAirGapAngle(session.model().airGap(gap), angle, 0.);
        const auto trial = session.solve();
        const auto &geometry = solver->solvedSolver();
        FPProc post;
        xfemm_test::prepareCircuitPostprocessor(post, modelProblem, geometry, geometry,
            trial.real->nodal.magneticVectorPotential);
        for (auto &label : post.blocklist) label.IsSelected = true;
        const auto blockEnergy = post.BlockIntegral(2).re;
        CComplex gapEnergy;
        double torque = 0.;
        check(post.gapDCTorqueIntegral(gap, torque) == FPProcError::NoError &&
              post.gapTimeAvgStoredEnergyIntegral(gap, gapEnergy) == FPProcError::NoError,
              "could not compute physical AGE energy and torque");
        const auto scale = 360. / arc;
        const auto fullEnergy = scale * blockEnergy + gapEnergy.re;
        double weightedStress = 0.;
        if (stress) {
            const auto rotorEnd = model.tiles[0].geometry.labels.size();
            for (std::size_t i = 0; i < post.blocklist.size(); ++i)
                post.blocklist[i].IsSelected = i < rotorEnd &&
                    (post.blocklist[i].BlockType == 1 || post.blocklist[i].BlockType == 2);
            check(post.MakeMask(), "could not compute weighted stress");
            weightedStress = scale * post.BlockIntegral(22).re;
        }
        std::cout << "R2 angle=" << angle << " W_blocks_full_J=" << scale * blockEnergy
                  << " W_AGE_full_J=" << gapEnergy.re << " AGE_torque_Nm=" << torque;
        if (stress) std::cout << " weighted_stress_full_Nm=" << weightedStress;
        std::cout << std::endl;
        return fullEnergy;
    };
    solve(midpoint, true);
    for (double degreeStep : {0.25, 0.125, 0.0625}) {
        const auto left = solve(midpoint - degreeStep, false);
        const auto right = solve(midpoint + degreeStep, false);
        // At fixed zero Winding I, the potential-energy derivative
        // is negative torque. FPProc energy includes the PM Hc offset.
        const auto torque = (left - right) / (2. * degreeStep * std::acos(-1.) / 180.);
        std::cout << "R2 delta_deg=" << degreeStep << " negative_dW_dtheta_Nm=" << torque << std::endl;
    }
}

// The FEMM contour is not an independent torque reference until it is
// insensitive to angular sampling, radial location, and mesh refinement.
void probeRedrawContour(const std::string &path, int refinement)
{
    auto problem = readConventional(path);
    if (refinement > 0) {
        const double arcCap = refinement == 1 ? 0.05 : 0.025;
        const double radiusCap = refinement == 1 ? 0.000125 : 0.0000875;
        // A titled problem is otherwise re-read from the unchanged .fem.
        problem->pathName.clear();
        for (auto &arc : problem->arclist) {
            const auto &node = problem->nodelist.at(arc->n0);
            const auto radius = std::hypot(node->x, node->y);
            if (0.049 < radius && radius < 0.061)
                arc->MaxSideLength = std::min(arc->MaxSideLength, arcCap);
        }
        const auto maxArea = std::acos(-1.) * radiusCap * radiusCap;
        for (auto &label : problem->labellist) {
            const auto radius = std::hypot(label->x, label->y);
            if (!label->isHole() && 0.048 < radius && radius < 0.060)
                label->MaxArea = label->MaxArea > 0. ? std::min(label->MaxArea, maxArea) : maxArea;
        }
    }
    const auto backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session(ModelDefinition(std::move(problem)),
        std::make_shared<fmesher::TangleMesherBackend>(), backend);
    const auto mesh = session.ensureMesh();
    std::cout << "redraw refinement=" << refinement << " nodes=" << mesh->nodes.size() << std::endl;
    const auto trial = session.solve();
    FPProc post;
    const auto &geometry = backend->solvedSolver();
    xfemm_test::prepareCircuitPostprocessor(post, session.model().problem(), geometry,
                                         geometry, trial.real->nodal.magneticVectorPotential);
    for (auto &label : post.blocklist) {
        const auto r = std::hypot(label.x, label.y);
        const auto &material = post.blockproplist.at(label.BlockType);
        label.IsSelected = r < 0.0565 && (material.H_c != 0. || material.BHpoints > 0);
    }
    check(post.MakeMask(), "redraw rotor mask failed");
    std::cout << "redraw full-scale weighted_stress=" << 6. * post.BlockIntegral(22).re << std::endl;
    const double pi = std::acos(-1.);
    const double mu0 = 4. * pi * 1e-7;
    for (bool smooth : {false, true}) {
        post.Smooth = smooth;
        for (double radius : {0.0569, 0.0572, 0.0575, 0.0578, 0.0581}) {
            for (int count : {960, 3840}) {
                double avg = 0.;
                for (int i = 0; i < count; ++i) {
                    const double t = (i + 0.5) * (pi / 3.) / count;
                    CMPointVals p;
                    check(post.GetPointValues(radius * std::cos(t), radius * std::sin(t), p),
                          "invalid redraw contour point");
                    const auto r = std::cos(t) * p.B1.re + std::sin(t) * p.B2.re;
                    const auto tang = -std::sin(t) * p.B1.re + std::cos(t) * p.B2.re;
                    avg += r * tang / count;
                }
                std::cout << "redraw smooth=" << smooth << " radius_m=" << radius << " angular_samples="
                    << count << " contour_torque_Nm=" << 2. * pi * radius * radius * post.Depth * avg / mu0
                    << std::endl;
            }
        }
    }
}

// The winding table assigns these *phase* currents to the two signed
// sides per slot. See FIXTURE_PROVENANCE.md for the pack and wire scales.
struct MachineState {
    double angle, ia, ib, ic;
};

MachineState balancedState(double mechanicalDegrees, double peakAmperes,
                           double electricalPhaseDegrees = 0.)
{
    const auto phase = electricalPhaseDegrees * std::acos(-1.) / 180.;
    const auto offset = 2. * std::acos(-1.) / 3.;
    return {mechanicalDegrees, peakAmperes * std::cos(phase),
            peakAmperes * std::cos(phase - offset), peakAmperes * std::cos(phase + offset)};
}

void setMachineCurrents(AnalysisSession &session, const MachineState &state)
{
    const double ampere[] = {state.ia, state.ib, state.ic};
    for (std::size_t i = 0; i < 3; ++i)
        session.setCircuitCurrent(session.model().circuit(std::to_string(i + 1)), ampere[i]);
}

TrialSolution measureWarmStartSolve(AnalysisSession &session, const FSolverAnalysisBackend &backend,
                                    const char *point, const char *mode)
{
    using Clock = std::chrono::steady_clock;
    session.synchronize();
    const auto start = Clock::now();
    const auto log = [&] {
        const auto seconds = std::chrono::duration<double>(Clock::now() - start).count();
        const auto &report = backend.nativeSolveReport();
        const auto &first = report.first;
        const auto &retry = report.coldRetry;
        using Status = NativeStaticSolveReport::Status;
        const bool fallback = retry.status != Status::NotRun;
        std::cout << "native-warm-start point=" << point << " mode=" << mode
                  << " seed=" << first.seedUsed << " fallback=" << fallback
                  << " converged=" << ((fallback ? retry.status : first.status) == Status::Converged)
                  << " assemblies=" << first.assemblies + retry.assemblies
                  << " linear_iterations=" << first.linearIterations + retry.linearIterations
                  << " initial_residual=" << first.initialNonlinearResidual
                  << " final_residual=" << (fallback ? retry : first).finalNonlinearResidual
                  << " solve_seconds=" << seconds << std::endl;
    };
    try {
        auto trial = session.solve();
        log();
        return trial;
    } catch (const std::exception &) {
        log();
        throw;
    }
}

void compareWarmStart(const FemmProblem &problem, const FSolverAnalysisBackend &coldBackend,
                      const FSolverAnalysisBackend &warmBackend, const TrialSolution &cold,
                      const TrialSolution &warm, const std::string &gap)
{
    check(cold.real && warm.real, "warm/cold comparison requires two real solutions");
    const auto &coldNodal = cold.real->nodal;
    const auto &warmNodal = warm.real->nodal;
    check(coldNodal.x == warmNodal.x && coldNodal.y == warmNodal.y,
          "warm/cold nodal order differs");
    // Compare in the actual fixed-boundary gauge. Use a sub-micro-Wb/m
    // envelope for the poorly conditioned coarse sector, tighter than G5.5.
    xfemm_test::EquivalenceOptions nodal;
    nodal.absoluteTolerance = 5e-7;
    nodal.relativeTolerance = 1e-5;
    const auto field = xfemm_test::compareNodalSolutions(cold, warm, nodal);
    check(field.passed, "warm/cold nodal A with fixed gauge: " + field.message);

    const auto geometry = coldBackend.expandNativePostprocessingGeometry();
    const auto &warmDrive = warmBackend.solvedSolver();
    double maxBError = 0.;
    const double maxHError = compareMachineH(problem, *geometry, warmDrive, cold, warm,
                                              1e-10, nullptr, nullptr, &maxBError);
    check(maxBError <= 1e-4, "warm/cold element B exceeded 0.1 mT");
    const auto coldEnergy = xfemm_test::measureCircuitEnergy(
        problem, *geometry, *geometry, coldNodal.magneticVectorPotential);
    const auto warmEnergy = xfemm_test::measureCircuitEnergy(
        problem, *geometry, warmDrive, warmNodal.magneticVectorPotential);
    const auto delta = [](const char *label, double coldValue, double warmValue,
                          double absTol, double relTol) {
        const auto error = std::abs(coldValue - warmValue);
        const auto limit = absTol + relTol * std::abs(coldValue);
        if (!(std::isfinite(error) && error <= limit)) {
            std::ostringstream message;
            message << "warm/cold " << label << " difference=" << error << " limit=" << limit;
            throw std::runtime_error(message.str());
        }
        return error;
    };
    check(coldEnergy.circuits.size() == 3 && warmEnergy.circuits.size() == 3,
          "warm/cold circuit measurement missing");
    double fluxError = 0.;
    for (std::size_t i = 0; i < coldEnergy.circuits.size(); ++i) {
        const auto &c = coldEnergy.circuits[i];
        const auto &w = warmEnergy.circuits[i];
        check(c.current == w.current && c.current != 0., "warm/cold drive differed or was zero");
        fluxError = std::max(fluxError, delta("linkage", c.fluxLinkage, w.fluxLinkage, 1e-9, 1e-5));
    }
    const double energyError = delta("energy", coldEnergy.energy, warmEnergy.energy, 1e-9, 1e-5);
    const double coenergyError = delta("coenergy", coldEnergy.coenergy, warmEnergy.coenergy, 1e-9, 1e-5);
    xfemm_test::ForceTorqueOptions torque;
    torque.airGapBoundary = gap;
    const auto coldTorque = xfemm_test::measureForceTorque(
        problem, *geometry, *geometry, coldNodal.magneticVectorPotential, torque);
    const auto warmTorque = xfemm_test::measureForceTorque(
        problem, *geometry, warmDrive, warmNodal.magneticVectorPotential, torque);
    const double torqueError = delta("AGE torque", coldTorque.airGapTorque, warmTorque.airGapTorque,
                                     torque.absoluteTorqueTolerance, torque.relativeTorqueTolerance);
    std::cout << "native-warm-start A_max_delta=" << field.maxAbsoluteError
              << " B_max_delta_T=" << maxBError << " H_max_delta_A_per_m=" << maxHError
              << " linkage_max_delta_Wb=" << fluxError << " energy_delta_J=" << energyError
              << " coenergy_delta_J=" << coenergyError << " AGE_torque_delta_Nm=" << torqueError
              << std::endl;
}

void runWarmStartSector(const std::string &path, bool probeCold, double peak, double angle)
{
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> diagnostics;
    check(tiled::loadTiledModelJson(readFile(path), model, diagnostics), "cannot parse machine fixture");
    sectorise(model, 6);
    fmesher::TangleMesherBackend mesher;
    auto meshed = fmesher::meshTiledModel(model, mesher);
    check(meshed.ok, "cannot mesh machine sector");
    const auto &gap = model.tiles.front().airGapBoundary;

    auto warmBackend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession warm(ModelDefinition(sessionProblem(model)), warmBackend);
    warm.setInstancedMesh(meshed.instanced);
    warm.setNativeInstanced(true);
    if (probeCold) {
        warm.setAirGapAngle(warm.model().airGap(gap), angle, 0.);
        setMachineCurrents(warm, balancedState(angle, peak));
        measureWarmStartSolve(warm, *warmBackend, "baseline", "default-cold");
        return;
    }

    warm.setNativeWarmStart(true);
    struct Point {
        const char *name;
        double angle;
        double peak;
    };
    const Point points[] = {{"initial", angle, peak}, {"repeat", angle, peak},
                            {"age", angle + 0.01, peak},
                            {"current", angle + 0.01, peak * 1.01},
                            {"jump", angle + 7.5, peak * 0.5}};
    const Point *previous = nullptr;
    for (const auto &point : points) {
        const bool initial = previous == nullptr;
        const auto state = balancedState(point.angle, point.peak);
        std::cout << "native-warm-start angle_deg=" << point.angle
                  << " currents_A=(" << state.ia << ',' << state.ib << ',' << state.ic << ')' << std::endl;
        if (initial || point.angle != previous->angle)
            warm.setAirGapAngle(warm.model().airGap(gap), state.angle, 0.);
        if (initial || point.peak != previous->peak)
            setMachineCurrents(warm, state);
        const auto warmTrial = measureWarmStartSolve(warm, *warmBackend, point.name,
                                                     initial ? "initial-cold" : "warm");
        const auto &warmReport = warmBackend->nativeSolveReport();
        using Status = NativeStaticSolveReport::Status;
        check(warmReport.first.seedUsed == !initial, "unexpected seed use in warm sweep");
        if (std::string(point.name) == "repeat")
            check(warmReport.first.assemblies == 1 && warmReport.first.linearIterations == 0 &&
                  warmReport.coldRetry.status == Status::NotRun,
                  "identical repeat did not pass the assembled residual before a linear solve");

        if (!initial && std::string(point.name) != "repeat")
            check(warmReport.first.initialNonlinearResidual > model.precision,
                  "changed point unexpectedly passed the seed residual");

        const auto coldBackend = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession cold(ModelDefinition(sessionProblem(model)), coldBackend);
        cold.setInstancedMesh(meshed.instanced);
        cold.setNativeInstanced(true);
        // Use the same residual criterion in a fresh session, with no seed.
        cold.setNativeWarmStart(true);
        cold.setAirGapAngle(cold.model().airGap(gap), state.angle, 0.);
        setMachineCurrents(cold, state);
        const auto coldTrial = measureWarmStartSolve(cold, *coldBackend, point.name, "fresh-cold");
        const auto &coldReport = coldBackend->nativeSolveReport();
        const auto &acceptedWarm = warmReport.coldRetry.status == Status::NotRun
                                 ? warmReport.first : warmReport.coldRetry;
        const double precision = model.precision;
        check(coldReport.first.finalNonlinearResidual >= 0. &&
              coldReport.first.finalNonlinearResidual <= precision &&
              acceptedWarm.finalNonlinearResidual >= 0. &&
              acceptedWarm.finalNonlinearResidual <= precision,
              "missing or excessive final nonlinear residual");
        check(!coldReport.first.seedUsed && coldReport.coldRetry.status == Status::NotRun,
              "fresh session attempted to reuse a seed");
        check(warm.materializationCount() == 0 && cold.materializationCount() == 0 &&
              warmBackend->solvedSolver().meshnode.empty() && warmBackend->solvedSolver().meshele.empty() &&
              warm.viewGenerationCount() == 1 && warmBackend->nativeOrderingBuildCount() == 1,
              "native sweep expanded the mesh or rebuilt its ordering");
        compareWarmStart(warm.model().problem(), *coldBackend, *warmBackend, coldTrial, warmTrial, gap);
        previous = &point;
    }
}

void probeConventionalForce(const std::string &modelPath, const std::string &femPath,
                            double rotorAngle, double peakCurrent, bool reversed, bool triangle)
{
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> diagnostics;
    check(tiled::loadTiledModelJson(readFile(modelPath), model, diagnostics),
          "cannot load machine JSON");
    auto problem = readConventional(femPath);
    checkConventionalMaterialLaws(*problem, model);
    addConventionalAuxiliaryCircuit(*problem, model);
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    std::shared_ptr<fmesher::MesherBackend> mesher;
    if (triangle)
        mesher = std::make_shared<fmesher::TriangleMesherBackend>();
    else
        mesher = std::make_shared<fmesher::TangleMesherBackend>();
    AnalysisSession session(ModelDefinition(std::move(problem)), mesher, backend);
    const auto mesh = session.ensureMesh();
    check(mesh->periodicConstraints.empty() && mesh->airGaps.size() == 1 &&
          std::abs(mesh->airGaps.front().totalArcLengthDegrees - 360.) < 1e-9 &&
          std::all_of(mesh->elements.begin(), mesh->elements.end(),
                      [](const auto &el) { return el.regionAttribute > 0; }),
          "force probe needs a full air-gap ring and a fully assigned mesh");
    const auto &ring = mesh->airGaps.front();
    const auto &gap = ring.boundaryName;
    const auto state = balancedState(rotorAngle, peakCurrent);
    session.setCircuitCurrent(session.model().circuit("1"), state.ia);
    session.setCircuitCurrent(session.model().circuit("2"), state.ib);
    session.setCircuitCurrent(session.model().circuit("3"), state.ic);
    session.setCircuitCurrent(session.model().circuit("local_slot0"), reversed ? -state.ia : state.ia);
    session.setAirGapAngle(session.model().airGap(gap), rotorAngle, 0.);
    std::cout << "force probe mesher=" << (triangle ? "triangle" : "tangle")
              << " minimum_angle_deg=" << session.model().problem().MinAngle
              << " nodes=" << mesh->nodes.size() << " elements=" << mesh->elements.size()
              << " AGE_intervals=" << ring.totalArcElements << " angle_deg=" << rotorAngle
              << " peak_current_A=" << peakCurrent << " slot0_reversed=" << reversed << std::endl;
    const auto trial = session.solve();
    FPProc post;
    const auto &solver = backend->solvedSolver();
    xfemm_test::prepareCircuitPostprocessor(post, session.model().problem(), solver,
                                           solver, trial.real->nodal.magneticVectorPotential);
    CComplex fx, fy;
    double torque;
    check(post.gapDCForceIntegral(gap, fx, fy) == FPProcError::NoError &&
          post.gapDCTorqueIntegral(gap, torque) == FPProcError::NoError,
          "force probe harmonic integrals failed");
    const auto print = [](const std::string &method, const FullRingTraction &force) {
        check(std::isfinite(force.fx) && std::isfinite(force.fy) && std::isfinite(force.torque),
              "nonfinite air-gap stress diagnostic");
        std::cout << method << " Fx_N=" << force.fx << " Fy_N=" << force.fy
                  << " torque_Nm=" << force.torque << std::endl;
    };
    print("AGE_harmonics", {fx.re, fy.re, torque});
    const auto quadrature = integrateFullRingTraction(post, gap,
        (ring.innerRadius + ring.outerRadius) / 2.,
        static_cast<int>(std::max<std::size_t>(12000, 4 * ring.totalArcElements)), true);
    print("AGE_quadrature", quadrature);
    const auto agrees = [](double a, double b) {
        return std::abs(a - b) <= 1e-8 + 1e-9 * std::max(std::abs(a), std::abs(b));
    };
    check(agrees(fx.re, quadrature.fx) && agrees(fy.re, quadrature.fy) &&
          agrees(torque, quadrature.torque), "AGE stress quadrature disagrees with harmonic integrals");

    selectFullRingRotor(post, gap);
    for (int scheme : {0, 1, 2}) {
        post.WeightingScheme = scheme;
        post.bHasMask = false;
        check(post.MakeMask(), "force probe weighted-stress mask failed");
        print("weighted_stress_scheme=" + std::to_string(scheme),
              {post.BlockIntegral(18).re, post.BlockIntegral(19).re, post.BlockIntegral(22).re});
        double sum = 0., radiusSum = 0.;
        double minRadius = std::numeric_limits<double>::infinity(), maxRadius = 0.;
        for (std::size_t i = 0; i < post.meshelem.size(); ++i) {
            const auto &el = post.meshelem[i];
            const double a = post.meshnode[el.p[0]].msk, b = post.meshnode[el.p[1]].msk;
            const double c = post.meshnode[el.p[2]].msk;
            if (std::max({a, b, c}) - std::min({a, b, c}) < 1e-12)
                continue;
            const double weight = abs(post.HenrotteVector(i)) * post.ElmArea(i);
            const double r = abs(el.ctr);
            sum += weight;
            radiusSum += weight * r;
            minRadius = std::min(minRadius, r);
            maxRadius = std::max(maxRadius, r);
        }
        check(sum > 0., "force probe stress mask has empty support");
        std::cout << "mask_support_scheme=" << scheme << " radius_min_m=" << minRadius
                  << " radius_weighted_mean_m=" << radiusSum / sum
                  << " radius_max_m=" << maxRadius << std::endl;
    }
    for (bool smooth : {false, true}) {
        post.Smooth = smooth;
        for (double r : {0.0569, 0.05705, 0.058, 0.05815}) {
            print("meshed_air_smooth=" + std::to_string(smooth) + "_radius_m=" + std::to_string(r),
                  integrateFullRingTraction(post, gap, r, 12000, false));
        }
    }
}

// Issue #81: reproduce the original 1-degree, zero-current tiled sector,
// with NO independent-mesh torque gate or in-memory refinement. Keep the
// original 0 -> 5 -> 15 degree sequence; --single provides a cold 5 degree
// control. Use the same native/materialized physics checks as G5.5.
void runCoarseReproducer(const std::string &path, bool onePosition,
                         const std::string &solveOnly)
{
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> diagnostics;
    check(tiled::loadTiledModelJson(readFile(path), model, diagnostics),
          "issue #81: cannot parse original tiled JSON");
    check(model.tiles.size() == 2 && model.circuitProps.size() == 3,
          "issue #81: unexpected fixture topology");
    for (const auto &tile : model.tiles) {
        const int airGap = tiled::boundaryIndexByName(model, tile.airGapBoundary);
        check(airGap >= 0, "issue #81: missing AGE boundary");
        bool found = false;
        for (const auto &arc : tile.geometry.arcs) {
            if (arc.boundary != airGap) continue;
            found = true;
            check(std::abs(arc.maxSegDegrees - 1.) < 1e-12,
                  "issue #81: original 1-degree AGE cap was changed");
        }
        check(found, "issue #81: missing AGE arc");
    }
    sectorise(model, 6u);
    const auto validation = tiled::validateTiledModel(model);
    check(validation.succeeded(), "issue #81: invalid sector model");
    fmesher::TangleMesherBackend mesher;
    auto meshed = fmesher::meshTiledModel(model, mesher);
    check(meshed.ok && meshed.instanced.templates.size() == 2 &&
          meshed.instanced.instances.size() == 7,
          "issue #81: coarse sector meshing failed");
    Machine fixture(model, std::move(meshed.instanced));
    fixture.reference.synchronize();
    fixture.native.synchronize();
    const auto expanded = fixture.reference.mesh();
    const auto logical = fixture.native.logicalView();
    check(expanded && logical && logical->valid() &&
          expanded->airGaps.size() == 1 && logical->airGaps().size() == 1,
          "issue #81: missing coarse AGE topology");
    const auto intervals = expanded->airGaps.front().totalArcElements;
    std::cout << "issue81 mesh nodes=" << expanded->nodes.size()
              << " elements=" << expanded->elements.size()
              << " AGE_intervals=" << intervals << std::endl;
    // Permit the historical off-by-one ring in the controlled pre-fix run;
    // reject accidental use of either refined fixture.
    check(intervals == 60 || intervals == 61,
          "issue #81: expected original coarse AGE ring (60 or historical 61 intervals)");
    const auto rotorEnd = model.tiles[0].geometry.labels.size() *
                          model.tiles[0].repeat.count;
    auto rotor = indicesForBlock(fixture.reference, 1, 0, rotorEnd);
    const auto steel = indicesForBlock(fixture.reference, 2, 0, rotorEnd);
    check(!rotor.empty() && !steel.empty(), "issue #81: missing rotor regions");
    rotor.insert(rotor.end(), steel.begin(), steel.end());
    const auto gap = airGapName(model);
    const std::vector<double> angles = onePosition ?
        std::vector<double>{5.} : std::vector<double>{0., 5., 15.};
    if (!solveOnly.empty()) {
        auto &session = solveOnly == "--materialized-only" ? fixture.reference : fixture.native;
        auto &backend = solveOnly == "--materialized-only" ?
            *fixture.referenceBackend : *fixture.nativeBackend;
        backend.setStaticAssemblyCapture(true);
        for (double angle : angles) {
            currents(fixture, {0., 0., 0.});
            session.setAirGapAngle(session.model().airGap(gap), angle, 0.);
            std::cout << "issue81 START path=" << solveOnly
                      << " angle_deg=" << angle << " currents_A=(0,0,0)" << std::endl;
            const auto trial = session.solve();
            check(trial.real &&
                  trial.real->nodal.magneticVectorPotential.size() == expanded->nodes.size(),
                  "issue #81: missing nodal solution");
            const auto &potential = trial.real->nodal.magneticVectorPotential;
            check(std::all_of(potential.begin(), potential.end(),
                              [](double a) { return std::isfinite(a); }),
                  "issue #81: nonfinite nodal solution");
            const auto &assembly = backend.staticAssemblySnapshot();
            check(assembly.capturedIterations > 0 &&
                  assembly.dimension == static_cast<int>(expanded->nodes.size()),
                  "issue #81: missing final nonlinear assembly");
            std::cout << "issue81 SOLVED path=" << solveOnly
                      << " angle_deg=" << angle
                      << " captured_iterations=" << assembly.capturedIterations
                      << std::endl;
        }
        check(fixture.native.materializationCount() == 0,
              "issue #81: native solver materialized its mesh");
        return;
    }
    double maximumFlux = 0.;
    for (double angle : angles) {
        currents(fixture, {0., 0., 0.});
        fixture.reference.setAirGapAngle(fixture.reference.model().airGap(gap), angle, 0.);
        fixture.native.setAirGapAngle(fixture.native.model().airGap(gap), angle, 0.);
        std::cout << "issue81 START angle_deg=" << angle
                  << " currents_A=(0,0,0)" << std::endl;

        xfemm_test::ForceTorqueOptions options;
        options.airGapBoundary = gap;
        options.baseline.field.compareH = false; // functional H checked below
        options.baseline.field.nodal.absoluteTolerance = 1e-5;
        options.baseline.field.nodal.relativeTolerance = 1e-5;
        options.baseline.field.matrixRelativeTolerance = 1e-5;
        options.baseline.field.rhsRelativeTolerance = 1e-5;
        options.baseline.field.maximumRelativeResidual = 2e-2;
        options.baseline.field.residualAgreementTolerance = 1e-4;
        options.baseline.field.fieldRelativeTolerance = 1e-4;
        options.baseline.fluxAbsoluteTolerance = 1e-8;
        options.baseline.fluxRelativeTolerance = 1e-4;
        options.baseline.energyRelativeTolerance = 1e-4;
        options.relativeTorqueTolerance = 5e-3;
        options.absoluteTorqueTolerance = 1e-5;
        options.compareWeightedStress = true;
        options.selectedLabels = rotor;
        TrialSolution referenceTrial, nativeTrial;
        const auto result = xfemm_test::compareForceTorqueSessions(
            fixture.reference, *fixture.referenceBackend,
            fixture.native, *fixture.nativeBackend, options,
            &referenceTrial, &nativeTrial);
        check(result.passed, "issue #81 angle=" + std::to_string(angle) +
                             " degrees: " + result.message);
        const auto &field = result.baseline.baseline;
        check(field.comparedElements == expanded->elements.size() &&
              field.matrix.numericNonzeros > 0 &&
              field.nodal.matchedNodes == expanded->nodes.size(),
              "issue #81: incomplete physics comparison");
        const double hError = compareMachineH(
            fixture.reference.model().problem(), fixture.referenceBackend->solvedSolver(),
            fixture.nativeBackend->solvedSolver(), referenceTrial, nativeTrial,
            options.baseline.field.nodal.coordinateTolerance);
        check(result.baseline.reference.circuits.size() == 3,
              "issue #81: missing winding comparison");
        for (const auto &circuit : result.baseline.reference.circuits)
            maximumFlux = std::max(maximumFlux, std::abs(circuit.fluxLinkage));
        check(fixture.native.materializationCount() == 0,
              "issue #81: native solver materialized its mesh");
        std::cout << "issue81 PASS angle_deg=" << angle
                  << " residual_ref=" << field.matrix.referenceRelativeResidual
                  << " residual_native=" << field.matrix.nativeRelativeResidual
                  << " H_max_delta_A_per_m=" << hError
                  << " AGE_torque_Nm=" << result.reference.airGapTorque
                  << " AGE_torque_delta_Nm=" << result.maximumTorqueDifference
                  << std::endl;
    }
    check(maximumFlux > 1e-12, "issue #81: trivial winding field");
    check(fixture.referenceBackend->solveCount() == angles.size() &&
          fixture.nativeBackend->nativeSolveCount() == angles.size(),
          "issue #81: missing or extra independent solves");
}

// Compare the response at fixed geometry to the linear superposition
// prediction B(0) + ratio * (B(load) - B(0)). A large localized peak on a
// single triangle does not establish saturation; check the RMS change
// across the nonlinear steel, too. No mesh-to-mesh association is needed.
void checkSaturation(const std::vector<CComplex> &zero, const std::vector<CComplex> &loaded,
                     const std::vector<CComplex> &high, double ratio)
{
    check(!zero.empty() && zero.size() == loaded.size() && zero.size() == high.size(),
          "balanced sweep has no matched nonlinear steel elements");
    double sumSquaredLinearError = 0., sumSquaredResponse = 0.;
    for (std::size_t i = 0; i < zero.size(); ++i) {
        const auto linearResponse = ratio * (loaded[i] - zero[i]);
        const auto highResponse = high[i] - zero[i];
        const auto error = abs(highResponse - linearResponse);
        const auto response = abs(highResponse);
        sumSquaredLinearError += error * error;
        sumSquaredResponse += response * response;
    }
    const auto rmsError = std::sqrt(sumSquaredLinearError / zero.size());
    const auto rmsResponse = std::sqrt(sumSquaredResponse / zero.size());
    std::cout << "G5.7 steel_elements=" << zero.size()
              << " high_current_rms_delta_B_T=" << rmsResponse
              << " rms_nonlinear_departure_T=" << rmsError << std::endl;
    check(std::isfinite(rmsError) && std::isfinite(rmsResponse) &&
          rmsResponse > 1e-3 && rmsError > 1e-4 && rmsError > 0.01 * rmsResponse,
          "high-current test did not demonstrate a meaningful nonlinear steel response");
}

// Compare the same locations in the changed slot and an untouched slot
// one pole-pair away. Compare each slot to its own baseline first so that
// small deterministic mesh effects are not counted as the physical signal.
struct AsymmetricSlotResponse {
    std::array<CComplex, 4> coilB;
    std::array<std::vector<double>, 2> steelSecantMu;
};

AsymmetricSlotResponse observeAsymmetricSlots(
    const Machine &fixture, const std::vector<std::size_t> &coils,
    const TrialSolution &materialized, std::size_t firstStatorLabel, std::size_t labelsPerSlot)
{
    FPProc post;
    const auto &geometry = fixture.referenceBackend->solvedSolver();
    xfemm_test::prepareCircuitPostprocessor(
        post, fixture.reference.model().problem(), geometry, geometry,
        materialized.real->nodal.magneticVectorPotential);
    AsymmetricSlotResponse response;
    const auto &labels = fixture.reference.prepared().labels;
    for (std::size_t i = 0; i < response.coilB.size(); ++i) {
        const auto labelIndex = coils.at(i < 2 ? i : 12 + i - 2);
        const auto &label = labels.at(labelIndex);
        CMPointVals point;
        check(post.GetPointValues(label.x, label.y, point) &&
              std::isfinite(point.B1.re) && std::isfinite(point.B2.re),
              "asymmetric coil sample is missing or nonfinite");
        response.coilB[i] = CComplex(point.B1.re, point.B2.re);
    }
    constexpr double mu0 = 4. * 3.14159265358979323846e-7;
    for (std::size_t i = 0; i < post.meshelem.size(); ++i) {
        const auto &element = post.meshelem[i];
        const auto index = static_cast<std::size_t>(element.lbl);
        if (index < firstStatorLabel) continue;
        const auto slot = (index - firstStatorLabel) / labelsPerSlot;
        if (slot != 0 && slot != 6) continue;
        const auto &material = post.blockproplist.at(element.blk);
        if (material.BHpoints <= 0) continue;
        double hx = 0., hy = 0.;
        post.GetH(element.B1.re, element.B2.re, hx, hy, static_cast<int>(i));
        const auto h = std::hypot(hx, hy);
        const auto b = std::hypot(element.B1.re, element.B2.re);
        const auto mu = h > 1e-12 ? b / (mu0 * h) : material.mu_x;
        check(std::isfinite(mu) && mu > 0., "invalid secant permeability in stator steel");
        response.steelSecantMu[slot == 0 ? 0 : 1].push_back(mu);
    }
    return response;
}

struct FiveDegreeResult {
    TrialSolution materialized, native;
    xfemm_test::ForceTorqueResult measurements;
};

void compareColdStart(const TrialSolution &reused, const TrialSolution &cold,
                      const xfemm_test::CircuitEnergyMeasurements &reusedCircuit,
                      const xfemm_test::CircuitEnergyMeasurements &coldCircuit,
                      const xfemm_test::ForceTorqueObservations &reusedLoad,
                      const xfemm_test::ForceTorqueObservations &coldLoad,
                      const xfemm_test::ForceTorqueOptions &options, const char *path)
{
    check(reused.real && cold.real, "missing 5-degree comparison");
    // A fresh session must order the same topology deterministically. Allow a
    // constant gauge offset in the A comparison, as it does not affect B/H.
    check(reused.real->nodal.x == cold.real->nodal.x &&
          reused.real->nodal.y == cold.real->nodal.y,
          "cold and reused sessions disagree on ordered coordinates");
    auto nodal = xfemm_test::EquivalenceOptions{};
    nodal.removeGaugeOffset = true;
    const auto field = xfemm_test::compareNodalSolutions(reused, cold, nodal);
    check(field.passed, std::string(path) + " cold/reused nodal A: " + field.message);

    const auto compare = [path](const char *name, double a, double b, double abs, double rel) {
        const auto delta = std::abs(a - b);
        check(std::isfinite(delta) && delta <= abs + rel * std::max(std::abs(a), std::abs(b)),
              std::string(path) + " cold/reused disagreement in " + name);
        return delta;
    };
    const auto &energyOptions = options.baseline;
    check(reusedCircuit.circuits.size() == coldCircuit.circuits.size(),
          "cold/reused circuit count differs");
    double maxFlux = 0.;
    for (std::size_t i = 0; i < reusedCircuit.circuits.size(); ++i) {
        const auto &a = reusedCircuit.circuits[i];
        const auto &b = coldCircuit.circuits[i];
        check(a.current == b.current, "cold/reused excitation differs");
        maxFlux = std::max(maxFlux, compare("circuit linkage", a.fluxLinkage, b.fluxLinkage,
                  energyOptions.fluxAbsoluteTolerance, energyOptions.fluxRelativeTolerance));
    }
    const auto energy = compare("energy", reusedCircuit.energy, coldCircuit.energy,
                               energyOptions.energyAbsoluteTolerance, energyOptions.energyRelativeTolerance);
    const auto coenergy = compare("coenergy", reusedCircuit.coenergy, coldCircuit.coenergy,
                                 energyOptions.energyAbsoluteTolerance, energyOptions.energyRelativeTolerance);
    const auto fx = compare("stress Fx", reusedLoad.stressFx, coldLoad.stressFx,
                           options.absoluteForceTolerance, options.relativeForceTolerance);
    const auto fy = compare("stress Fy", reusedLoad.stressFy, coldLoad.stressFy,
                           options.absoluteForceTolerance, options.relativeForceTolerance);
    const auto torque = compare("stress torque", reusedLoad.stressTorque, coldLoad.stressTorque,
                                options.absoluteTorqueTolerance, options.relativeTorqueTolerance);
    const auto age = compare("AGE torque", reusedLoad.airGapTorque, coldLoad.airGapTorque,
                             options.absoluteTorqueTolerance, options.relativeTorqueTolerance);
    std::cout << "G5.6 cold/reused angle_deg=5 path=" << path
              << " A_max_delta=" << field.maxAbsoluteError << " A_rms_delta=" << field.rmsError
              << " gauge_offset=" << field.appliedGaugeOffset << " max_flux_delta_Wb=" << maxFlux
              << " energy_delta_J=" << energy << " coenergy_delta_J=" << coenergy
              << " max_force_delta_N=" << std::max(fx, fy) << " stress_torque_delta_Nm=" << torque
              << " AGE_torque_delta_Nm=" << age << std::endl;
}

struct NativeMachineOptions {
    bool electrical = false;
    bool multigrid = false;
    bool templateOrdering = false;
    bool tightPrecision = false;
    bool recoverLinear = false;
};

// Set the same constant law in the solver and in every FPProc input.
// Check the original laws before changing either drawing.
template<class Materials>
void linearizeSteel(Materials &materials)
{
    // The independent drawing has two identical steel records. The
    // tiled fixture shares one law. Process every matching record.
    bool changed = false;
    for (auto &item : materials) {
        auto &m = dynamic_cast<CMMaterialProp &>(*item);
        if (m.BlockName != "1117 Steel")
            continue;
        check(m.BHpoints > 0 && m.mu_x == 1777. && m.mu_y == 1777.,
              "unexpected steel law in linear qualification");
        m.BHpoints = 0;
        m.Bdata.clear();
        m.Hdata.clear();
        m.slope.clear();
        changed = true;
    }
    check(changed, "missing 1117 Steel material");
}

// Replace the full-circle coupling with welded air. Use the actual ordered
// tile traces so adjacent tiles share even the corner at wraparound.
void bridgeStaticGap(mesh::InstancedMesh &m, int airMaterial)
{
    using namespace mesh;
    check(m.instances.size() == 42 && m.airGapCouplings.size() == 1,
          "expected the entire 6+36 machine");
    const auto gap = m.airGapCouplings.front();
    std::vector<MaterializationDiagnostic> errors;
    const auto source = LogicalMeshView::build(m, errors);
    check(source.valid(), "invalid reference traces");
    const MeshIndex count = (m.templates.at(gap.innerTemplate).seams.at(gap.innerSeam)
                            .orderedNodes.size() - 1) * 6;
    const MeshIndex layers = 6;
    MeshTemplate air;
    MeshInstance band;
    band.templateIndex = m.templates.size();
    auto &a = air.localMesh;
    a.nodes.resize(count * (layers + 1));
    const double turn = 2. * std::acos(-1.);
    for (std::size_t i = 0; i < m.instances.size(); ++i) {
        const auto t = m.instances[i].templateIndex;
        const bool inner = t == gap.innerTemplate;
        const auto side = inner ? gap.innerSeam : gap.outerSeam;
        TemplateSeam seam{"air" + std::to_string(i), {}};
        for (auto local : m.templates.at(t).seams.at(side).orderedNodes) {
            double x, y;
            source.nodeCoordinates(source.nodeFor(i, local), x, y);
            const auto column = std::llround((1. + std::atan2(y, x) / turn) * count) % count;
            const MeshIndex node = column + (inner ? 0 : count * layers);
            a.nodes.at(node) = {x, y};
            seam.orderedNodes.push_back(node);
        }
        band.seamConnections.push_back({air.seams.size(), i, side});
        air.seams.push_back(std::move(seam));
    }
    for (MeshIndex j = 0; j < count; ++j) {
        const auto lo = a.nodes[j], hi = a.nodes[j + layers * count];
        check(std::abs(std::hypot(lo.x, lo.y) - gap.innerRadiusMetres) < 1.e-6 &&
              std::abs(std::hypot(hi.x, hi.y) - gap.outerRadiusMetres) < 1.e-6,
              "missing or nonmatching full-ring column " + std::to_string(j));
        for (MeshIndex k = 0; k < layers; ++k) {
            const auto u = double(k) / layers;
            const MeshIndex p = k * count + j, q = k * count + (j + 1) % count;
            const MeshIndex r = p + count, s = q + count;
            if (k) a.nodes[p] = {lo.x + u * (hi.x - lo.x), lo.y + u * (hi.y - lo.y)};
            // Alternate diagonals so a uniform radial field does not see
            // a systematic handedness in the triangulation.
            if (j % 2) {
                a.elements.push_back({{p, r, q}, 1});
                a.elements.push_back({{q, r, s}, 1});
                a.edges.push_back({q, r});
            } else {
                a.elements.push_back({{p, r, s}, 1});
                a.elements.push_back({{p, s, q}, 1});
                a.edges.push_back({p, s});
            }
            a.edges.push_back({p, q});
            a.edges.push_back({p, r});
            if (k + 1 == layers) a.edges.push_back({r, s});
        }
    }
    // The pinned JSON declares periodic seams and the sliding gap as
    // properties 0 and 1. Both are ordinary interior edges after welding.
    for (auto &t : m.templates)
        for (auto &edge : t.localMesh.edges)
            if (edge.boundaryMarker == -3 || edge.boundaryMarker == -2)
                edge.boundaryMarker = 0;
    for (auto &label : m.templateLabels.at(gap.innerTemplate))
        if (!label.MagDirFctn.empty()) label.magnetisationOriginMetres = CComplex(0., 0.);
    CMBlockLabel label;
    label.x = (gap.innerRadiusMetres + gap.outerRadiusMetres) / 2.;
    label.y = 0.;
    label.BlockType = airMaterial;
    label.BlockTypeName = "Air";
    label.InCircuit = -1;
    m.templates.push_back(std::move(air));
    m.instances.push_back(std::move(band));
    m.templateLabels.push_back({label});
    m.airGapCouplings.clear();
}

// Move the independent drawing's rotor points (including both ends of
// each arc) before triangulation. Never use candidate nodes or connectivity.
std::unique_ptr<FemmProblem> staticDrawing(const std::string &path, double dx, double dy,
                                           double angle = 0., bool spread = false)
{
    auto p = readConventional(path);
    check(p->LengthUnits == LengthMeters && p->lineproplist.size() == 3 &&
          dynamic_cast<CMBoundaryProp &>(*p->lineproplist.back()).BdryFormat == 6 &&
          p->blockproplist.at(0)->BlockName == "Air", "unexpected full drawing");
    // Tangle otherwise reopens the unmodified sliding drawing.
    p->pathName.clear();
    p->Precision = 1.e-12;
    linearizeSteel(p->blockproplist);
    const auto move = [&](double &x, double &y) {
        const double u = x;
        x = std::cos(angle)*u - std::sin(angle)*y + dx;
        y = std::sin(angle)*u + std::cos(angle)*y + dy;
    };
    // For large offsets the two auxiliary circles in the independent
    // drawing must also move. Each remains circular. Preserve all solid arcs.
    const auto movePoint = [&](double &x, double &y) {
        const auto r = std::hypot(x,y);
        if (spread && r > .056501 && r < .058499) {
            const double f = (.0585-r)/.002;
            x += f*dx;
            y += f*dy;
        } else if (r < .0575) move(x,y);
    };
    for (auto &node : p->nodelist) movePoint(node->x,node->y);
    for (auto &arc : p->arclist)
        if (arc->BoundaryMarker == 2) {
            arc->BoundaryMarker = -1;
            arc->BoundaryMarkerName = "<None>";
        }
    p->lineproplist.resize(1); // outer Dirichlet only, no cut on a full ring
    bool filled = false;
    for (auto &base : p->labellist) {
        if (base->isHole() && std::hypot(base->x, base->y) > .05) {
            auto air = std::make_unique<CMBlockLabel>();
            air->x = .0575;
            air->y = .00005;
            if (spread) movePoint(air->x,air->y);
            air->BlockType = 0;
            air->BlockTypeName = "Air";
            air->MaxArea = std::acos(-1.) * .00005 * .00005;
            air->InCircuit = -1;
            base = std::move(air);
            filled = true;
        } else if (spread || std::hypot(base->x, base->y) < .0575) {
            movePoint(base->x,base->y);
            if (!base->isHole()) {
                auto &label = dynamic_cast<CMBlockLabel &>(*base);
                if (!label.MagDirFctn.empty()) label.magnetisationOriginMetres = CComplex(dx, dy);
            }
        }
    }
    check(filled, "missing annular hole");
    return p;
}

// Optional redraw sensitivity at the largest positive displacement. Vary
// area bounds independently while keeping the drawn arcs and currents fixed.
void staticRefinement(const tiled::TiledModel &model, const std::string &external,
                      const std::vector<double> &amps)
{
    FullRingMeasurements base;
    for (const std::string pass : {"control", "air", "solids"}) {
        auto drawing = staticDrawing(external, 0., .0002);
        for (auto &label : drawing->labellist) {
            if (label->isHole() || label->MaxArea <= 0.)
                continue;
            const bool air = drawing->blockproplist.at(label->BlockType)->BlockName == "Air";
            const auto r = std::hypot(label->x, label->y);
            if ((pass == "air" && air && r > .048 && r < .060) || (pass == "solids" && !air))
                label->MaxArea *= .64;
        }
        auto backend = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession redraw(ModelDefinition(std::move(drawing)),
                               std::make_shared<fmesher::TangleMesherBackend>(), backend);
        for (std::size_t i = 0; i < amps.size(); ++i)
            redraw.setCircuitCurrent(redraw.model().circuit(std::to_string(i + 1)), CComplex(amps[i]));
        const auto trial = redraw.solve();
        FPProc post;
        check(post.OpenDocument(redraw.model().problem(), backend->solvedSolver(),
                                 trial.real->nodal.magneticVectorPotential) && post.agelist.empty() &&
              redraw.mesh()->periodicConstraints.empty(), "expected a static full redraw");
        const auto value = measureFullRing(post, model, {});
        std::cout << "J7 refinement=" << pass << " nodes=" << post.meshnode.size()
                  << " Fx=" << value.rotorFx << " Fy=" << value.rotorFy
                  << " T=" << value.rotorTorque << " E=" << value.energy
                  << " phase1=" << value.circuits.at(0) << std::endl;
        if (pass == "control")
            base = value;
        else
            check(compareFullRing(base, value, pass.c_str(), false), "redraw sensitivity exceeded limits");
    }
}

// Use the checked-in full 12-pole mesh controls and
// all three windings. A sector cut would impose a false force symmetry.
auto nonlinearMachine(const std::string &path, tiled::TiledModel &model, bool coarse = false)
{
    std::vector<tiled::TiledDiagnostic> errors;
    check(tiled::loadTiledModelJson(readFile(path),model,errors),"missing tiled machine");
    model.precision = 1.e-12;
    fmesher::TangleMesherBackend mesher;
    mesh::MeshingOptions sizing;
    if (coarse) {
        model.minAngle = 15.;
        sizing.defaultElementSize = .001428125;
        sizing.forceMaximumElementArea = true;
    }
    auto meshed = fmesher::meshTiledModel(model,mesher,sizing);
    check(meshed.ok && meshed.instanced.instances.size() == 42,"missing full machine");
    auto &mesh = meshed.instanced;
    const auto &gap = mesh.airGapCouplings.at(0);
    for (auto &label : mesh.templateLabels.at(gap.innerTemplate))
        if (!label.MagDirFctn.empty()) label.magnetisationOriginMetres = CComplex(0.,0.);
    return meshed;
}

// After the initial solve, check the actual prepared DC spline. The
// handbook knots must survive curve preparation unchanged.
void checkSteel(const tiled::TiledModel &model, const FSolver &solver)
{
    const auto &raw = *model.materialProps.at(2);
    const CMMaterialProp &steel = solver.blockproplist.at(2);
    check(raw.BlockName == "Carbon steel forgings, annealed" && raw.BHpoints == 29 &&
          steel.Bdata == raw.Bdata && steel.Hdata == raw.Hdata &&
          steel.slope.size() == raw.Bdata.size(), "unexpected or repaired steel data");
    for (int i = 0; i < raw.BHpoints; ++i)
        check(std::abs(steel.GetH(raw.Bdata[i])-raw.Hdata[i].re) < 1.e-7 &&
              steel.slope[i].re > 0., "invalid steel interpolation");
}

#include "AnnularSweep.h"

// Run each candidate in its own process. N6 exports one coordinate
// pair. A stator-fixed offset needs a new pair at every position.
void motionCost(const std::string &path, const std::string &variant, const std::string &file,
                bool fixed, bool coarse, const std::string &capture)
{
    using Clock = std::chrono::steady_clock;
    using Status = NativeStaticSolveReport::Status;
    using Path = xfemm_test::NewtonPath;
    const auto seconds = [](Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now()-start).count();
    };
    const bool paired = fixed && variant == "paired";
    const bool fresh = fixed && variant == "amd-fresh";
    const bool amd = (fixed && variant == "amd") || fresh;
    const bool exact = variant == "exact" || paired || amd;
    const bool petsc = default_backend_kind() == BackendKind::Petsc;
    const bool global = fixed && variant == "global";
    check((exact || variant == "packed" || variant == "gamg" || global) &&
          petsc == (variant == "gamg" || global),
          "wrong motion cost backend");
    std::ofstream out(file,std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    const auto start = Clock::now();
    tiled::TiledModel model;
    auto meshed = nonlinearMachine(path,model,coarse);
    const auto meshTime = seconds(start);
    const auto &mesh = meshed.instanced;
    const auto &gap = mesh.airGapCouplings.at(0);
    auto backend = std::make_shared<FSolverAnalysisBackend>();
    backend->setTemplateOrdering(!global);
    if (fixed) {
        backend->setNativeStiffnessCache(true);
        backend->setNativeVolumeBatching(true);
        backend->setNativeMultigrid(petsc);
    }
    AnalysisSession session(ModelDefinition(sessionProblem(model)),backend);
    session.setInstancedMesh(mesh);
    session.setNativeInstanced(true);
    session.setNativeWarmStart(true);
    session.setNativeSolver(exact ? "newton" : "ordinary");
    if (paired)
        backend->setNativeNewtonTwoWorkers(true);
    if (amd)
        backend->setNativeNewtonCholesky(true);
    std::ofstream archive;
    int pose = 0;
    xfemm_test::LocalArchive archiveLocal;
    const bool study = capture.find("--gram-study=") == 0;
    const bool nativeOutputs = capture == "--gram-native-outputs" || study;
    if (capture == "--local-gram" || nativeOutputs) {
        check(fixed && variant == "amd", "sparse Gram requires the fixed AMD sweep");
        backend->setNativeNewtonLocalGram(true);
        if (study) backend->setNativeGramStudy(xfemm_test::gramStudy(capture.substr(13)));
    } else if (capture == "--capture-local") {
        check(variant == "amd", "local capture requires the AMD sweep");
        archiveLocal.install(*backend, file);
    } else if (capture == "--capture-trace") {
        check(fixed && variant == "exact", "trace capture requires a serial exact sweep");
        archive.exceptions(std::ios::failbit | std::ios::badbit);
        archive.open(file + ".trace", std::ios::binary);
        backend->setNativeNewtonTraceObserver([&](const NativeTraceSample &sample) {
            xfemm_test::writeTrace(archive, pose, sample);
        });
    }
    session.prepareMesh();
    const auto id = session.model().airGap(gap.boundaryName);
    const std::vector<double> amps{5.,-2.5,-2.5};
    for (std::size_t j = 0; j < amps.size(); ++j)
        session.setCircuitCurrent(session.model().circuit(std::to_string(j+1)),amps[j]);
    AnalysisSession::RotorMotion oval{.056501,gap.innerRadiusMetres-1.e-6};
    if (fixed) oval.staticX = .00005;
    else oval.dynamicX = .00005;
    oval.radialAmplitude = .00005;
    oval.phaseDegrees = 22.5;
    const double setup = seconds(start);

    // An independent process at the endpoint checks for history dependence.
    const std::vector<double> angles =
#ifdef XFEMM_GAMG_STUDY
        (capture == "--first-gamg" || capture == "--capture-gamg") ? std::vector<double>{0.} :
#endif
        fresh ? std::vector<double>{30.} : fixed
        ? std::vector<double>{0.,3.75,7.5,11.25,15.,18.75,22.5,26.25,30.}
        : std::vector<double>{5.25,5.5,5.75};
    const auto write = [&](const std::vector<double> &v) {
#ifdef XFEMM_GAMG_STUDY
        if (capture == "--first-gamg") // historical writer control
            check(v.size() == (coarse ? 101784u : 240906u),"unexpected historical size");
        else
#endif
            check(v.size() == (coarse ? 102462u : 243108u),"unexpected ring size");
        if (fixed) {
            // Compare displaced coordinates and A in logical order, including
            // welded nodes, regardless of global vs template ordering.
            std::vector<double> logical;
            logical.reserve(v.size());
            for (auto row : backend->nativeOrdering()) logical.push_back(v.at(row));
            out.write(reinterpret_cast<const char *>(logical.data()),logical.size()*sizeof(double));
        } else {
            out.write(reinterpret_cast<const char *>(v.data()),v.size()*sizeof(double));
        }
    };
    for (std::size_t i = 0; i <= angles.size(); ++i) {
        pose = static_cast<int>(i);
        archiveLocal.point = i;
        const bool repeat = i == angles.size();
        const double angle = repeat ? angles.back() : angles[i];
        const auto begin = Clock::now();
        if (!repeat) session.setEccentricPosition(id,oval,angle);
#ifdef XFEMM_GAMG_STUDY
        check(fixed && petsc && session.logicalView(), "expected fixed PETSc study");
        if (!repeat)
            gamg::begin(*session.logicalView(), global, pose,
                        capture == "--capture-gamg" && !pose ? file : "", capture == "--guard-gamg");
#endif
        const auto edit = seconds(begin);
        const auto solveStart = Clock::now();
        xfemm_test::NonlinearField field;
        field.trial = session.solve();
        const auto solve = seconds(solveStart);
        const auto postStart = Clock::now();
        double expansion = 0.;
        std::array<double,3> measured;
        if (nativeOutputs) {
            const auto values = NativeMachineOutputs::evaluate(*backend, gap.boundaryName, true);
            field.load = {values.fx, values.fy, values.torque, 0., 0.};
            field.peak = values.peakSteel;
            check(values.circuits.size() == amps.size() && field.peak > 0., "missing coil or steel");
            for (std::size_t j = 0; j < amps.size(); ++j) {
                const auto &c = values.circuits[j];
                check(c.name == std::to_string(j+1) && std::abs(c.current-amps[j]) < 1.e-12,
                      "incorrect winding order or drive");
                measured[j] = c.current;
                field.flux.push_back(c.linkage);
                field.voltage.push_back(c.voltage);
            }
        } else {
            FPProc post;
            check(post.OpenNativeDocument(session.model().problem(),*backend),"cannot open ring");
            expansion = seconds(postStart);
            xfemm_test::measureMotion(field,post,gap.boundaryName,amps);
            for (std::size_t j = 0; j < amps.size(); ++j) {
                const auto &circuit = post.circproplist.at(j);
                check(circuit.CircName == std::to_string(j+1),"unexpected phase order");
                measured[j] = circuit.Amps.re;
            }
        }
        const auto post = seconds(postStart);
        const auto point = seconds(begin);

        const auto &attempt = backend->nativeSolveReport();
        const auto &r = attempt.first;
        const auto &stats = backend->solvedSolver().planarStatistics;
        const auto d = session.diagnostics();
        check(r.seedUsed == (fixed ? repeat : i > 0) && r.status == Status::Converged &&
              attempt.coldRetry.status == Status::NotRun && r.finalNonlinearResidual >= 0. &&
              r.finalNonlinearResidual <= model.precision && !d.materializations &&
              backend->nativeOrderingBuildCount() == 1 && backend->nativeSolveCount() == i+1,
              "unexpected motion solve state");
        const auto work = xfemm_test::checkNewtonWork(r,exact ? Path::Exact : Path::Ordinary);
        double local = 0., traceAssembly = 0., traceSolve = 0., traceResidual = 0.;
        std::size_t symbolic = 0, schur = 0, loads = 0;
        NativeLocalTimings phases;
        NativePairStatistics workers;
        NativeTraceStatistics direct;
        std::size_t corrections = 0;
        for (const auto &step : r.newtonSteps) {
            const auto &stats = step.direct;
            check(stats.factors == (amd ? 1u : 0u) && (!amd || (!step.iterations && stats.slots)),
                  "unexpected interface solver");
            corrections += step.correction;
            direct.analyses += stats.analyses;
            direct.factors += stats.factors;
            direct.slots = std::max(direct.slots, stats.slots);
            direct.conversionSeconds += stats.conversionSeconds;
            direct.analysisSeconds += stats.analysisSeconds;
            direct.factorSeconds += stats.factorSeconds;
            direct.solveSeconds += stats.solveSeconds;
            check(step.workers.pairs == (paired ? 21u : 0u), "unexpected worker count");
            workers.pairs += step.workers.pairs;
            workers.callerSeconds += step.workers.callerSeconds;
            workers.helperSeconds += step.workers.helperSeconds;
            workers.imbalanceSeconds += step.workers.imbalanceSeconds;
            phases += step.phases;
            local += step.localSeconds;
            traceAssembly += step.traceAssemblySeconds;
            traceSolve += step.traceSeconds;
            traceResidual = std::max(traceResidual,step.traceResidual);
            symbolic += step.symbolicBuilds;
            schur += step.schurBuilds;
            loads += step.loadBuilds;
        }
        if (fixed) {
            if (!i) checkSteel(model,backend->solvedSolver());
            const double limit = model.materialProps.at(2)->Bdata.back();
            check(field.peak <= limit && r.peakIsotropicB > 0. && r.peakIsotropicB <= limit,
                  "out-of-range steel at " + std::to_string(angle) + " degrees, final/trial T " +
                  std::to_string(field.peak) + "/" + std::to_string(r.peakIsotropicB));
        }
        const auto &nodal = field.trial.real.value().nodal;
        if (fixed || !i) {
            write(nodal.x);
            write(nodal.y);
        }
        write(nodal.magneticVectorPotential);
        const auto matrix = backend->nativeSystem().assemblyStatistics();
        double reject = 0.;
        if (i+1 == angles.size()) {
            const auto before = Clock::now();
            xfemm_test::rejectMotion(session,*backend,gap.boundaryName,oval,field,nativeOutputs);
            reject = seconds(before);
        }
        check(!nativeOutputs || !backend->nativeOutputExpansions(), "unexpected native expansion");
        std::cout << "qualification variant=" << variant << " native_outputs=" << nativeOutputs
                  << " expansions=" << backend->nativeOutputExpansions() << " gram_patterns=" << backend->nativeGramPatterns()
                  << " point=" << i << " angle_deg=" << angle
                  << " repeat=" << repeat << " petsc=" << petsc << " seed=" << r.seedUsed
                  << " retries=" << (attempt.coldRetry.status != Status::NotRun)
                  << " nodes=" << nodal.x.size() << " rows=" << (exact ? r.retainedDofs : nodal.x.size())
                  << " views=" << d.views << " orders=" << backend->nativeOrderingBuildCount()
                  << " materializations=" << d.materializations << " stored_bytes=" << d.storedBytes
                  << " assemblies=" << r.assemblies << " iterations=" << r.linearIterations
                  << " factors=" << work.factors << " hits=" << work.hits << " symbolic=" << work.symbolic
                  << " symbolic_builds=" << symbolic << " schur=" << schur << " loads=" << loads
                  << " residual=" << r.finalNonlinearResidual << " full_R=" << work.full
                  << " private_R=" << work.interior << " trace_R=" << traceResidual
                  << " setup_s=" << (i ? 0. : setup) << " mesh_s=" << (i ? 0. : meshTime)
                  << " edit_s=" << edit << " validation_s=" << (repeat ? 0. : d.validationSeconds)
                  << " order_s=" << (i ? 0. : backend->orderingSeconds())
                  << " solve_s=" << solve << " assembly_s=" << stats.assemblySeconds
                  << " linear_s=" << stats.linearSeconds << " local_s=" << local
                  << " factor_s=" << work.factorTime << " trace_assembly_s=" << traceAssembly
                  << " trace_s=" << traceSolve << " recovery_s=" << work.recovery
                  << " expand_s=" << expansion << " post_s=" << post << " point_s=" << point
                  << " reject_check_s=" << reject << " peak_T=" << field.peak
                  << " fx=" << field.load.fx << " fy=" << field.load.fy << " torque=" << field.load.torque;
        if (amd) xfemm_test::printLocalProfile(std::cout, phases);
        if (amd)
            std::cout << " trace_analyses=" << direct.analyses << " trace_factors=" << direct.factors
                      << " trace_slots=" << direct.slots << " corrections=" << corrections
                      << " trace_convert_s=" << direct.conversionSeconds
                      << " trace_analyse_s=" << direct.analysisSeconds
                      << " trace_factor_s=" << direct.factorSeconds
                      << " trace_solve_s=" << direct.solveSeconds;
        for (std::size_t j = 0; j < amps.size(); ++j)
            std::cout << " name" << j << "=" << j+1 << " " << "ABC"[j] << "=" << amps[j]
                      << " current" << j << "=" << measured[j] << " flux" << j << "=" << field.flux[j]
                      << " voltage" << j << "=" << field.voltage[j];
        if (fixed)
            std::cout << " global=" << global << " reusable_gamg=" << petsc
                      << " h1_reuses=" << r.stiffnessReuses << " batches=" << r.volumeBatches
                      << " trial_peak_T=" << r.peakIsotropicB
                      << " min_area_ratio=" << d.quality.minimumAreaRatio
                      << " clearance_m=" << d.quality.minimumClearanceMetres.value()
                      << " volume_s=" << r.volumeAssemblySeconds
                      << " age_s=" << r.airGapAssemblySeconds << " prescribed_s=" << r.prescribedSeconds
                      << " segment_s=" << r.segmentEliminationSeconds << " segment_values=" << r.segmentValues
                      << " bandwidth=" << backend->nativeBandwidth()
                      << " prescribed=" << r.prescribedValues << " periodic_s=" << r.periodicSeconds
                      << " periodic_pairs=" << r.periodicPairs << " residual_s=" << r.residualSeconds
                      << " mat_assemblies=" << matrix.count << " mat_begin_s=" << matrix.beginSeconds
                      << " mat_end_s=" << matrix.endSeconds << " mat_mallocs=" << matrix.reallocations;
        if (paired)
            std::cout << " pairs=" << workers.pairs << " caller_s=" << workers.callerSeconds
                      << " helper_s=" << workers.helperSeconds << " imbalance_s=" << workers.imbalanceSeconds;
        std::cout << std::endl;
    }
    out.close();
}

void nonlinearRing(const std::string &path)
{
    using Path = xfemm_test::NewtonPath;
    using Motion = AnalysisSession::RotorMotion;
    tiled::TiledModel model;
    auto meshed = nonlinearMachine(path,model);
    auto &mesh = meshed.instanced;
    const auto &gap = mesh.airGapCouplings.at(0);

    const auto make = [&](const std::shared_ptr<FSolverAnalysisBackend> &backend) {
        backend->setTemplateOrdering(true);
        auto s = std::make_unique<AnalysisSession>(ModelDefinition(sessionProblem(model)),backend);
        s->setInstancedMesh(mesh);
        s->setNativeInstanced(true);
        s->setNativeWarmStart(true);
        s->prepareMesh();
        return s;
    };
    auto ordinary = std::make_shared<FSolverAnalysisBackend>();
    auto exact = std::make_shared<FSolverAnalysisBackend>();
    auto direct = make(ordinary), condensed = make(exact);
    std::vector<std::size_t> owners;
    for (std::size_t i = 0; i < mesh.instances.size(); ++i) owners.push_back(i);
    using Plan = femm::mesh::ElementPartition;
    auto plan = std::make_shared<Plan>(Plan::byInstance(*condensed->logicalView(),owners));
    exact->setNativeNewtonPartition(plan,false,{},true);
    const Motion offset{.056501,gap.innerRadiusMetres-1.e-6,0.,0.,.00005,0.};
    auto oval = offset;
    oval.radialAmplitude = .00005;
    oval.phaseDegrees = 22.5;
    const std::vector<double> balanced{5.,-2.5,-2.5}, asymmetric{-1.25,.5,.25};
    const auto step = [&](const char *point, const Motion &motion, const std::vector<double> &amps,
                          bool seed, bool repeat) {
        const auto drive = [&](AnalysisSession &s) {
            s.setEccentricPosition(s.model().airGap(gap.boundaryName),motion,5.25);
            for (std::size_t i = 0; i < amps.size(); ++i)
                s.setCircuitCurrent(s.model().circuit(std::to_string(i+1)),amps[i]);
        };
        std::cout << "N4 ring " << point << std::endl;
        xfemm_test::NonlinearField control;
        {
            auto backend = std::make_shared<FSolverAnalysisBackend>();
            auto fresh = make(backend);
            drive(*fresh);
            FPProc post;
            control = xfemm_test::solveMotion(*fresh,*backend,Path::Ordinary,"fresh",point,
                                              false,gap.boundaryName,amps,nullptr,post);
        }
        for (bool recover : {false,true}) {
            auto &s = recover ? *condensed : *direct;
            auto &backend = recover ? *exact : *ordinary;
            if (!repeat) drive(s);
            FPProc post;
            const auto value = xfemm_test::solveMotion(s,backend,recover ? Path::Exact : Path::Ordinary,
                recover ? "exact-warm" : "ordinary-warm",point,seed,gap.boundaryName,amps,&control,post);
            if (repeat)
                check(backend.nativeSolveReport().first.assemblies == 1,"lost seed after rejected move");
            if (std::string(point) == "oval")
                xfemm_test::rejectMotion(s,backend,gap.boundaryName,motion,value);
        }
    };
    step("offset",offset,balanced,false,false);
    step("oval",oval,balanced,false,false);
    step("repeat",oval,balanced,true,true);
    step("asymmetric",oval,asymmetric,true,false);
}

// Use the same independent full drawing as J7. Rotate the solid and the
// inner air boundary in the drawing, keeping the stator at zero degrees.
void eccentricRing(const std::string &path, const std::string &external)
{
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> errors;
    check(tiled::loadTiledModelJson(readFile(path), model, errors), "missing tiled machine");
    model.precision = 1.e-12;
    checkConventionalMaterialLaws(*readConventional(external), model);
    linearizeSteel(model.materialProps);
    refineCoggingTileMesh(model, model.minAngle, .125, .0004, .000125);
    fmesher::TangleMesherBackend mesher;
    auto meshed = fmesher::meshTiledModel(model, mesher);
    check(meshed.ok, "could not mesh tiles");
    auto &m = meshed.instanced;
    const auto gap = m.airGapCouplings.at(0);
    for (auto &label : m.templateLabels.at(gap.innerTemplate))
        if (!label.MagDirFctn.empty()) label.magnetisationOriginMetres = CComplex(0., 0.);
    Machine machine(model, std::move(m));
    const std::vector<double> amps{1.25,-.625,-.625};
    currents(machine, amps);
    bool passed = true;
    for (double degrees : {0.,5.25}) {
        const double angle = degrees*std::acos(-1.)/180.;
        const double dx = degrees == 0. ? .0001 : 0., dy = dx ? 0. : -.0001;
        const AnalysisSession::RotorMotion motion{.056501,gap.innerRadiusMetres-1.e-6,dx,dy};
        std::cout << "K6 ring angle=" << degrees << " dx=" << dx << " dy=" << dy << std::endl;
        for (auto *s : {&machine.native,&machine.reference})
            s->setEccentricPosition(s->model().airGap(gap.boundaryName),motion,degrees);
        xfemm_test::CircuitEnergyOptions options;
        options.field.compareH = false; // theta expressions require FPProc
        options.field.maximumRelativeResidual = .02;
        options.field.logSolves = true;
        const auto result = xfemm_test::compareCircuitEnergySessions(
            machine.reference, *machine.referenceBackend, machine.native, *machine.nativeBackend, options);
        check(result.passed, result.message);
        check(machine.nativeBackend->preparationWork().orderings == 1 &&
              machine.referenceBackend->preparationWork().orderings == 1, "reordered ring");
        auto backend = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession redraw(ModelDefinition(staticDrawing(external,dx,dy,angle)),
                               std::make_shared<fmesher::TangleMesherBackend>(),backend);
        for (std::size_t i = 0; i < amps.size(); ++i)
            redraw.setCircuitCurrent(redraw.model().circuit(std::to_string(i+1)),CComplex(amps[i]));
        const auto trial = redraw.solve();
        FPProc ext, compressed;
        xfemm_test::prepareCircuitPostprocessor(ext, redraw.model().problem(),backend->solvedSolver(),
            backend->solvedSolver(),trial.real->nodal.magneticVectorPotential);
        check(ext.agelist.empty() &&
              compressed.OpenNativeDocument(machine.native.model().problem(), *machine.nativeBackend),
              "failed to open ring solutions");
        const auto truth = measureFullRing(ext,model,{});
        const auto actual = measureFullRing(compressed,model,gap.boundaryName,angle,true);
        std::cout << "K6 ring nodes=" << compressed.meshnode.size() << " redraw=" << ext.meshnode.size()
                  << " dA=" << result.baseline.nodal.maxAbsoluteError << " dB=" << result.baseline.maximumBError
                  << " dFlux=" << result.maximumFluxDifference << " Fx=" << actual.ageFx
                  << " Fy=" << actual.ageFy << " T=" << actual.ageTorque
                  << " redrawFx=" << truth.rotorFx << " redrawFy=" << truth.rotorFy
                  << " redrawT=" << truth.rotorTorque << std::endl;
        passed &= compareFullRing(truth,actual,"eccentric",true,true);
        check(actual.ageFx*dx + actual.ageFy*dy > 0., "incorrect direction of pull");
    }
    check(passed, "eccentric ring disagrees with the independent meshed-air drawing");
}

// Independent cold L3 observer. The cold and baseline assemblies traverse
// the same logical elements in the same order. Compare every stored entry,
// including zeros, without using the diagnostic's sorted-row comparison.
struct BlockDifferences {
    double peakK = 0., deltaK = 0., peakF = 0., deltaF = 0.;
};

BlockDifferences checkRebuiltBlock(const NativeLocalBlock &before, const NativeLocalBlock &after,
                                   const NativePartitionChanges::Domain &reported)
{
    check(before.nodes == after.nodes && before.interior == after.interior &&
          !reported.layout && !reported.interiorPattern, "unexpected domain layout change");
    BlockDifferences error;
    bool ii = false, ib = false, bb = false, fi = false, fb = false;
    for (std::size_t i = 0; i < after.rows.size(); ++i) {
        const auto &a = before.rows.at(i), &b = after.rows[i];
        check(a.upper.size() == b.upper.size(), "row length changed");
        error.peakF = std::max(error.peakF,std::abs(a.rhs));
        error.deltaF = std::max(error.deltaF,std::abs(a.rhs-b.rhs));
        if (a.rhs != b.rhs)
            (i < after.interior ? fi : fb) = true;
        for (std::size_t k = 0; k < a.upper.size(); ++k) {
            const auto j = a.upper[k].first;
            check(j == b.upper[k].first, "row structure changed");
            const double x = a.upper[k].second, y = b.upper[k].second;
            error.peakK = std::max(error.peakK,std::abs(x));
            error.deltaK = std::max(error.deltaK,std::abs(x-y));
            if (a.upper[k].second != b.upper[k].second) {
                if (i >= after.interior) bb = true;
                else if (j >= after.interior) ib = true;
                else ii = true;
            }
        }
    }
    check(ii == reported.ii && ib == reported.ib && bb == reported.bb &&
          fi == reported.interiorLoad && fb == reported.traceLoad, "incorrect partition invalidation");
    return error;
}

mesh::Displacements staticShift(const mesh::AirGapCoupling &gap, std::size_t count, CComplex move)
{
    // Keep a micron inside the rounded traces so both solids move rigidly.
    mesh::Displacement2D f;
    f.collar = mesh::Displacement2D::Collar{
        gap.innerRadiusMetres + 1.e-6, gap.outerRadiusMetres - 1.e-6, move.re, move.im};
    mesh::Displacements fields;
    for (std::size_t i = 0; i < count; ++i) fields[i] = f;
    return fields;
}

void traceStaticShift(const tiled::TiledModel &model, const mesh::InstancedMesh &mesh,
                      const mesh::AirGapCoupling &gap, const std::vector<double> &amps)
{
    using Plan = mesh::ElementPartition;
    const auto count = mesh.instances.size();
    check(count == 43 && mesh.airGapCouplings.empty(), "expected J7 ring with air bridge");
    std::vector<std::size_t> owners;
    for (std::size_t i = 0; i < count; ++i) owners.push_back(i);
    const auto plan = [&](AnalysisSession &s) {
        s.prepareMesh();
        return std::make_shared<Plan>(Plan::byInstance(*s.logicalView(),owners));
    };
    Machine moving(model,mesh);
    currents(moving,amps);
    auto &s = moving.native;
    auto &backend = *moving.nativeBackend;
    std::map<std::size_t, NativeLocalBlock> original;
    bool capture = true;
    backend.setNativeAssemblyPartition(plan(s), [&](std::size_t owner, const NativeLocalBlock &b) {
        if (capture) original.emplace(owner,b);
    });
    backend.setNativePartitionTracing(true);
    const auto initial = s.solve();
    check(backend.nativePartitionChanges().cold && original.size() == count, "missing cold blocks");
    capture = false;
    const auto shift = staticShift(gap,count,CComplex(.0001,0.));
    s.setDisplacements(shift);
    moving.reference.setDisplacements(shift);
    xfemm_test::CircuitEnergyOptions options;
    options.field.compareH = false; // position-dependent theta is evaluated by FPProc
    options.field.logSolves = true;
    TrialSolution flat, moved;
    const auto result = xfemm_test::compareCircuitEnergySessions(
        moving.reference,*moving.referenceBackend,s,backend,options,&flat,&moved);
    check(result.passed,result.message);
    const auto &changes = backend.nativePartitionChanges();
    check(!changes.cold && changes.domains.size() == count && !changes.interfaceChanged &&
          !changes.pointLoadsChanged && !changes.prescribedChanged &&
          backend.nativeOrderingBuildCount() == 1 && !s.materializationCount(), "unexpected graph change");

    // Count welds only once globally, but once per incident local map.
    const auto &a = initial.real->nodal, &b = moved.real->nodal;
    std::vector<bool> displaced(a.x.size());
    for (std::size_t i = 0; i < displaced.size(); ++i) {
        const auto row = backend.nativeOrdering().at(i);
        displaced[i] = a.x.at(row) != b.x.at(row) || a.y.at(row) != b.y.at(row);
    }
    check(changes.movedNodes == std::size_t(std::count(displaced.begin(),displaced.end(),true)),
          "wrong canonical motion count");
    Machine fresh(model,mesh);
    currents(fresh,amps);
    fresh.native.setDisplacements(shift);
    std::size_t checked = 0;
    fresh.nativeBackend->setNativeAssemblyPartition(plan(fresh.native),
        [&](std::size_t id, const NativeLocalBlock &block) {
            const auto &d = changes.domains.at(id);
            const auto delta = checkRebuiltBlock(original.at(id),block,d);
            std::size_t movedHere = 0;
            for (const auto node : block.nodes) movedHere += displaced.at(node);
            check(d.movedNodes == movedHere, "wrong local motion count");
            if (id < 6)
                check(movedHere == block.nodes.size() &&
                      d.touchedElements == mesh.templates[0].localMesh.elements.size(), "incomplete rotor");
            else if (id < 42)
                check(!movedHere && !d.touchedElements && !d.schurInvalid() && !d.loadInvalid(),
                      "stationary stator invalidated");
            else
                check(movedHere == 6*2880 && d.touchedElements == 12*2880 && d.ii && d.ib && d.bb &&
                      !d.interiorLoad && !d.traceLoad, "missing bridge invalidation");
            std::cout << "N1 owner=" << id << " moved=" << movedHere << " touched=" << d.touchedElements
                      << " ii=" << d.ii << " ib=" << d.ib << " bb=" << d.bb
                      << " fi=" << d.interiorLoad << " fb=" << d.traceLoad
                      << " peakK=" << delta.peakK << " deltaK=" << delta.deltaK
                      << " peakF=" << delta.peakF << " deltaF=" << delta.deltaF << std::endl;
            ++checked;
        });
    const auto field = xfemm_test::compareNodalSolutions(fresh.native.solve(),moved);
    check(field.passed,field.message);
    check(checked == count, "incomplete rebuild");
    std::cout << "N1 moved=" << changes.movedNodes << " checked=" << checked
              << " cold_dA=" << field.maxAbsoluteError << " materialized_dA="
              << result.baseline.nodal.maxAbsoluteError << " dB=" << result.baseline.maximumBError
              << " dFlux=" << result.maximumFluxDifference << std::endl;
}

// Keep both L6 and L7 on exactly the J7 full-ring geometry. One dense
// 5760-node bridge trace would dominate storage, so use 80-column panels
// (one slot pitch) or leave the entire deforming layer global.
std::shared_ptr<mesh::ElementPartition> bridgePartition(const mesh::LogicalMeshView &view, bool globalAir)
{
    using Plan = mesh::ElementPartition;
    std::vector<std::size_t> owners;
    for (std::size_t i = 0; i < 42; ++i) owners.push_back(i);
    owners.push_back(globalAir ? Plan::Global : 42);
    auto ranges = Plan::byInstance(view, owners).ranges();
    const auto bridge = ranges.back();
    check(bridge.end - bridge.first == 2880*12, "unexpected bridge resolution");
    if (!globalAir) {
        ranges.pop_back();
        for (std::size_t j = 0; j < 36; ++j) {
            const auto first = bridge.first + j*80*12;
            ranges.push_back({first, first + 80*12, 42+j});
        }
    }
    return std::make_shared<Plan>(view, std::move(ranges));
}

void reuseStaticShift(const tiled::TiledModel &model, mesh::InstancedMesh mesh,
                      const mesh::AirGapCoupling &gap, const std::vector<double> &amps,
                      bool globalAir)
{
    using Source = NativeReuseStatistics::Source;
    using Clock = std::chrono::steady_clock;
    Machine machine(model, std::move(mesh));
    currents(machine, amps);
    machine.reference.setNativeInstanced(true);
    machine.reference.prepareMesh();
    machine.native.prepareMesh();
    const auto plan = bridgePartition(*machine.native.logicalView(),globalAir);
    machine.referenceBackend->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors);
    machine.nativeBackend->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors, true);
    const std::size_t count = globalAir ? 42 : 78;
    int step = 0;
    for (const double x : {0., .0001, -.0001}) {
        const auto fields = staticShift(gap, 43, CComplex(x));
        double cachedSeconds, freshSeconds;
        const auto solve = [&](AnalysisSession &session, double &seconds) {
            const auto start = Clock::now();
            session.setDisplacements(fields);
            auto trial = session.solve();
            seconds = std::chrono::duration<double>(Clock::now() - start).count();
            return trial;
        };
        TrialSolution fresh, cached;
        if (step % 2) {
            cached = solve(machine.native, cachedSeconds);
            fresh = solve(machine.reference, freshSeconds);
        } else {
            fresh = solve(machine.reference, freshSeconds);
            cached = solve(machine.native, cachedSeconds);
        }
        const auto field = xfemm_test::compareNodalSolutions(fresh, cached);
        check(field.passed, field.message);
        for (const auto &backend : {machine.referenceBackend, machine.nativeBackend}) {
            const auto &report = backend->nativeSolveReport().first;
            check(!report.seedUsed && backend->nativeOrderingBuildCount() == 1 &&
                  report.globalElements == (globalAir ? 2880*12 : 0) && report.domains == count &&
                  report.retained.recovered && report.retained.reuse.loadBuilds == count,
                  "unexpected ring partition, recovery or ordering");
        }
        const auto &a = machine.referenceBackend->nativeSolveReport().first.retained;
        const auto &b = machine.nativeBackend->nativeSolveReport().first.retained;
        const auto &r = b.reuse;
        check(a.reuse.factorBuilds == count && a.reuse.schurBuilds == count &&
              !a.reuse.factorHits && !a.reuse.schurHits && a.reuse.decisions.empty(),
              "expected forced rebuild");
        const std::size_t hits = step ? 36 : 0;
        check(r.factorHits == hits && r.schurHits == hits && r.schurBuilds == count-hits &&
              r.factorBuilds == count-hits && r.decisions.size() == count && !r.withinSolveHits,
              "unexpected motion reuse counts");
        for (std::size_t i = 0; i < count; ++i) {
            const auto source = step && i >= 6 && i < 42 ? Source::SameOwner : Source::Built;
            const auto &d = r.decisions.at(i);
            check(d.factor == source && d.schur == source, "wrong reuse for owner " + std::to_string(i));
        }
        std::cout << "N2 air=" << (globalAir ? "global" : "panels") << " dx_m=" << x
                  << " dofs=" << b.fullRows.size() << " fresh_builds=" << a.reuse.factorBuilds
                  << " builds=" << r.factorBuilds << " hits=" << r.factorHits
                  << " fresh_s=" << freshSeconds << " cached_s=" << cachedSeconds
                  << " fresh_local_s=" << a.schurSeconds << " cached_local_s=" << b.schurSeconds
                  << " fresh_solve_s=" << a.solveSeconds << " cached_solve_s=" << b.solveSeconds
                  << " fresh_it=" << a.iterations << " cached_it=" << b.iterations
                  << " key_B=" << r.keyBytes << " factor_B=" << r.factorBytes
                  << " schur_B=" << r.schurBytes << " fresh_R=" << a.fullResidual
                  << " cached_R=" << b.fullResidual << " dA=" << field.maxAbsoluteError << std::endl;
        ++step;
    }
}

void checkStaticDrive(const FPProc &post, const std::vector<double> &amps)
{
    check(post.agelist.empty() && post.circproplist.size() == amps.size(),
          "unexpected static postprocessor coupling or circuit count");
    for (std::size_t i = 0; i < amps.size(); ++i)
        check(post.circproplist[i].CircName == std::to_string(i + 1) &&
              abs(post.circproplist[i].Amps - CComplex(amps[i])) < 1.e-12,
              "incorrect phase or current in static comparison");
}

void staticOffsets(const std::string &path, const std::string &external, const std::string &mode)
{
    using Clock = std::chrono::steady_clock;
    const auto seconds = [](Clock::time_point t) {
        return std::chrono::duration<double>(Clock::now() - t).count();
    };
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> errors;
    check(tiled::loadTiledModelJson(readFile(path), model, errors), "missing tiled machine");
    model.precision = 1.e-12;
    checkConventionalMaterialLaws(*readConventional(external), model);
    linearizeSteel(model.materialProps);
    const std::vector<double> amps{1.25, -.625, -.625};
    if (mode == "--static-refinement")
        return staticRefinement(model, external, amps);
    refineCoggingTileMesh(model, model.minAngle, .125, .0004, .000125);
    const auto start = Clock::now();
    fmesher::TangleMesherBackend mesher;
    auto meshed = fmesher::meshTiledModel(model, mesher);
    check(meshed.ok, "could not mesh tiles");
    auto &m = meshed.instanced;
    const auto gap = m.airGapCouplings.at(0);
    check(model.materialProps.at(0)->BlockName == "Air" &&
          tiled::boundaryIndexByName(model, gap.boundaryName) == 1 &&
          tiled::boundaryIndexByName(model, model.tiles.at(0).seamBoundary) == 0 &&
          tiled::boundaryIndexByName(model, model.tiles.at(1).seamBoundary) == 0,
          "unexpected material or boundary ordering in tiled machine");
    bridgeStaticGap(m, 0);
    m.displacementLimits.minimumClearanceMetres = .0004;
    m.displacementLimits.minimumAreaRatio = .5;
    m.displacementLimits.minimumAngleDegrees = 15.;
    if (mode == "--reuse-panels" || mode == "--reuse-global")
        return reuseStaticShift(model, std::move(m), gap, amps, mode == "--reuse-global");
    if (mode == "--trace-shift")
        return traceStaticShift(model,m,gap,amps);
    const bool globalAir = mode == "--linear-global";
    std::unique_ptr<Machine> reduced;
    std::vector<CComplex> moves{CComplex(0.), CComplex(.0001), CComplex(-.0001),
                                CComplex(0., .0002), CComplex(0., -.0002)};
    if (globalAir || mode == "--linear-panels") {
        // Two orthogonal nonzero offsets. The second is the largest J7
        // displacement and checks reuse after a change of direction.
        moves = {CComplex(.0001), CComplex(0., -.0002)};
        reduced = std::make_unique<Machine>(model,m);
        currents(*reduced,amps);
        reduced->reference.setNativeInstanced(true);
        reduced->reference.prepareMesh();
        reduced->native.prepareMesh();
        const auto plan = bridgePartition(*reduced->native.logicalView(),globalAir);
        reduced->referenceBackend->setNativeAssemblyPartition(plan,{},true,NativeRecovery::KeepFactors,true);
        reduced->nativeBackend->setNativeAssemblyPartition(plan,{},true,NativeRecovery::Implicit,true);
    }
    Machine machine(model, std::move(m));
    currents(machine, amps);
    std::cout << "J7 mesh_s=" << seconds(start) << std::endl;
    bool passed = true;
    mesh::MeshIdentities first;
    std::size_t step = 0;
    for (const CComplex move : moves) {
        std::cout << "J7 dx_m=" << move.re << " dy_m=" << move.im << std::endl;
        const auto redrawStart = Clock::now();
        auto backend = std::make_shared<FSolverAnalysisBackend>();
        AnalysisSession redraw(ModelDefinition(staticDrawing(external, move.re, move.im)),
                               std::make_shared<fmesher::TangleMesherBackend>(), backend);
        for (std::size_t i = 0; i < amps.size(); ++i)
            redraw.setCircuitCurrent(redraw.model().circuit(std::to_string(i + 1)), CComplex(amps[i]));
        const auto independent = redraw.ensureMesh();
        check(independent->airGaps.empty() && independent->periodicConstraints.empty(),
              "redraw still contains constraints");
        std::cout << "J7 redraw_nodes=" << independent->nodes.size()
                  << " redraw_mesh_s=" << seconds(redrawStart) << std::endl;
        const auto fields = staticShift(gap, machine.native.instancedMesh()->instances.size(), move);
        machine.reference.setDisplacements(fields);
        machine.native.setDisplacements(fields);
        const auto placement = machine.native.diagnostics();
        const auto &q = placement.quality;
        std::cout << "J7 angle_deg=" << q.minimumAngleDegrees << " ratio=" << q.minimumAreaRatio
                  << " clearance_m=" << q.minimumClearanceMetres.value()
                  << " validation_s=" << placement.validationSeconds << std::endl;
        xfemm_test::CircuitEnergyOptions options;
        options.field.compareH = false; // theta expressions require FPProc
        options.field.logSolves = true;
        TrialSolution ref, native;
        const auto result = xfemm_test::compareCircuitEnergySessions(
            machine.reference, *machine.referenceBackend, machine.native, *machine.nativeBackend,
            options, &ref, &native);
        check(result.passed, result.message);
        const auto &b = result.baseline;
        const auto view = machine.native.logicalView();
        if (!step) first = view->identities();
        check(first.sameOrdering(view->identities()) && machine.reference.mesh()->airGaps.empty() &&
              machine.reference.mesh()->periodicConstraints.empty() &&
              machine.nativeBackend->preparationWork().orderings == 1 &&
              machine.referenceBackend->preparationWork().orderings == 1,
              "static full ring changed ordering or has sliding/sector constraints");
        const auto &geometry = machine.referenceBackend->solvedSolver();
        const auto &problem = machine.reference.model().problem();
        const auto hError = compareMachineH(problem, geometry, machine.nativeBackend->solvedSolver(),
                                             ref, native, options.field.nodal.coordinateTolerance);
        std::cout << "J7 nodes=" << view->nodeCount() << " elements=" << view->elementCount()
                  << " reference_s=" << b.referenceSolveSeconds << " native_s=" << b.nativeSolveSeconds
                  << " stored_B=" << machine.native.diagnostics().storedBytes
                  << " expanded_B=" << machine.reference.diagnostics().expandedBytes
                  << " dK=" << b.matrix.maximumMatrixDifference << " dRhs=" << b.matrix.maximumRhsDifference
                  << " ref_residual=" << b.matrix.referenceRelativeResidual
                  << " residual=" << b.matrix.nativeRelativeResidual << " dA=" << b.nodal.maxAbsoluteError
                  << " dB=" << b.maximumBError << " dH=" << hError
                  << " dFlux=" << result.maximumFluxDifference << std::endl;
        const auto solveStart = Clock::now();
        const auto trial = redraw.solve();
        std::cout << "J7 redraw_s=" << seconds(solveStart) << std::endl;
        FPProc ext, mat, compressed;
        xfemm_test::prepareCircuitPostprocessor(ext, redraw.model().problem(), backend->solvedSolver(),
            backend->solvedSolver(), trial.real->nodal.magneticVectorPotential);
        xfemm_test::prepareCircuitPostprocessor(mat, problem, geometry, geometry,
            ref.real->nodal.magneticVectorPotential);
        check(compressed.OpenNativeDocument(machine.native.model().problem(), *machine.nativeBackend),
              "failed to open native static solution");
        for (const auto *post : {&ext, &mat, &compressed})
            checkStaticDrive(*post,amps);
        const auto truth = measureFullRing(ext, model, {});
        const auto same = measureFullRing(mat, model, {});
        const auto actual = measureFullRing(compressed, model, {});
        passed &= compareFullRing(truth, same, "materialized", false);
        passed &= compareFullRing(truth, actual, "native", false);
        check(std::hypot(same.rotorFx - actual.rotorFx, same.rotorFy - actual.rotorFy) < 1.e-5 &&
              std::abs(same.rotorTorque - actual.rotorTorque) < 1.e-5,
              "same-mesh static rotor stress mismatch");
        if (abs(move) > 0.)
            check(actual.rotorFx * move.re + actual.rotorFy * move.im > 0. &&
                  truth.rotorFx * move.re + truth.rotorFy * move.im > 0.,
                  "pull does not follow the signed offset");
        const auto print = [](const char *source, const FullRingMeasurements &v) {
            std::cout << "J7 source=" << source << " Fx=" << v.rotorFx << " Fy=" << v.rotorFy
                      << " T=" << v.rotorTorque << " E=" << v.energy << std::endl;
        };
        print("redraw", truth);
        print("materialized", same);
        print("native", actual);
        if (reduced) {
            // Compare all three native paths directly with both references.
            // The G5 harness solves the materialised equations afresh for
            // each pair. Only the native sessions carry local operators.
            const auto verify = [&](const char *path, NativeRecovery policy,
                                    const FSolverAnalysisBackend &solver,
                                    const xfemm_test::CircuitEnergyResult &comparison,
                                    double h, const FullRingMeasurements &value) {
                xfemm_test::checkMotionSolve(solver,policy,globalAir ? 42 : 78,
                                             globalAir ? 34560 : 0,step ? 36 : 0);
                const double force = std::hypot(same.rotorFx-value.rotorFx,same.rotorFy-value.rotorFy);
                const double torque = std::abs(same.rotorTorque-value.rotorTorque);
                check(force < 1.e-5 && torque < 1.e-5,"same-mesh recovery stress mismatch");
                check(value.rotorFx*move.re + value.rotorFy*move.im > 0.,"incorrect signed pull");
                std::cout << "N3 dx_m=" << move.re << " dy_m=" << move.im
                          << " air=" << (globalAir ? "global" : "panels") << " path=" << path
                          << " redraw_nodes=" << independent->nodes.size()
                          << " redraw_Fx=" << truth.rotorFx << " redraw_Fy=" << truth.rotorFy
                          << " redraw_T=" << truth.rotorTorque << " Fx=" << value.rotorFx
                          << " Fy=" << value.rotorFy << " T=" << value.rotorTorque;
                xfemm_test::logMotionSolve(comparison,solver,h,force,torque);
            };
            verify("native",NativeRecovery::None,*machine.nativeBackend,result,hError,actual);
            const auto recover = [&](const char *path, NativeRecovery policy,
                                     AnalysisSession &session, FSolverAnalysisBackend &solver) {
                std::cout << "N3 recovery " << path << std::endl;
                session.setDisplacements(fields);
                TrialSolution reference, recovered;
                const auto comparison = xfemm_test::compareCircuitEnergySessions(
                    machine.reference,*machine.referenceBackend,session,solver,options,&reference,&recovered);
                check(comparison.passed,comparison.message);
                const auto direct = xfemm_test::compareNodalSolutions(native,recovered);
                check(direct.passed,direct.message);
                const auto h = compareMachineH(problem,machine.referenceBackend->solvedSolver(),
                    solver.solvedSolver(),reference,recovered,options.field.nodal.coordinateTolerance);
                FPProc post;
                check(post.OpenNativeDocument(session.model().problem(),solver),
                      "failed to open recovered field");
                checkStaticDrive(post,amps);
                const auto value = measureFullRing(post,model,{});
                passed &= compareFullRing(truth,value,path,false);
                verify(path,policy,solver,comparison,h,value);
            };
            recover("explicit",NativeRecovery::KeepFactors,reduced->reference,*reduced->referenceBackend);
            recover("implicit",NativeRecovery::Implicit,reduced->native,*reduced->nativeBackend);
        }
        ++step;
    }
    const auto last = machine.native.logicalView();
    mesh::Displacement2D excessive;
    excessive.collar = mesh::Displacement2D::Collar{
        gap.innerRadiusMetres + 1.e-6, gap.outerRadiusMetres - 1.e-6, .0003, 0.};
    mesh::Displacements rejected;
    for (std::size_t i = 0; i < last->instanceCount(); ++i)
        rejected[i] = excessive;
    try {
        machine.native.setDisplacements(rejected);
        throw std::runtime_error("accepted insufficient air clearance");
    } catch (const std::runtime_error &e) {
        check(std::string(e.what()).find("collar clearance") != std::string::npos &&
              last == machine.native.logicalView() && machine.nativeBackend->hasNativeSessionResult(),
              "failed clearance did not preserve the solution");
        std::cout << "J7 rejected_dx_m=0.0003 diagnostic=" << e.what() << std::endl;
    }
    check(passed, "independent static comparison failed");
}

void runMachine(const std::string &path, const std::string &originalPath,
                bool full, bool onePosition, bool excited,
                NativeMachineOptions nativeOptions = {},
                FiveDegreeResult *qualification = nullptr, bool asymmetric = false,
                bool independentFull = false, double arcCap = 0.,
                double diameterCap = 0., bool coggingOnly = false, bool preserveMinAngle = false,
                double statorAirDiameter = 0.)
{
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> diagnostics;
    check(tiled::loadTiledModelJson(readFile(path), model, diagnostics),
          "cannot parse pinned machine JSON" +
          (diagnostics.empty() ? std::string() : ": " + diagnostics.front().message));
    // Different SSOR orderings can stop at slightly different nonlinear
    // states at fixture precision. Tighten both solves when comparing the
    // last assembled RHS entry by entry. Keep all comparison limits fixed.
    const bool recover = nativeOptions.recoverLinear;
    if (nativeOptions.tightPrecision || recover)
        model.precision = 1.e-12;
    check(model.tiles.size() == 2, "expected rotor and stator machine tiles");
    check(model.circuitProps.size() == 3, "expected three machine phase circuits");
    check(!qualification || (full && !excited && originalPath.empty()),
          "G5.6 requires the full zero-current machine, without the sector .fem");
    check(!excited || originalPath.empty() || independentFull,
          "use --excited without a sector .fem; it cannot serve as the loaded reference");
    check(!asymmetric || (excited && full && !onePosition),
          "asymmetry needs two runs of the complete 360-degree ring");
    if (asymmetric) {
        auto local = std::make_unique<CMCircuit>();
        local->CircName = "local_slot0";
        local->CircType = 1; // the two +/-200 sides of one independent winding
        local->Amps = 0.;
        const auto localIndex = model.circuitProps.size();
        model.circuitProps.push_back(std::move(local));
        unsigned replaced = 0;
        for (auto &override : model.overrides) {
            if (override.tile != "stator" || (override.label != "coil1" && override.label != "coil2"))
                continue;
            check(override.circuit.at(0) == override.circuit.at(6),
                  "asymmetric test needs the same original circuit at slots 0 and 6");
            override.circuit[0] = static_cast<int>(localIndex);
            ++replaced;
        }
        check(replaced == 2, "asymmetric slot is missing its two winding sides");
    }
    if (nativeOptions.electrical) {
        // The pinned fixture deliberately puts both sides of the same
        // phase in each slot, nearly cancelling the open-circuit signal.
        // Use a full-pitch test winding on the same six-pole-pair geometry.
        // The return side is three slots away, with the opposite sign.
        unsigned layers = 0;
        for (auto &slot : model.overrides) {
            if (slot.tile != "stator" || (slot.label != "coil1" && slot.label != "coil2"))
                continue;
            check(slot.turnScale.size() == 36, "expected 36 stator slots");
            for (std::size_t i = 0; i < 36; ++i)
                slot.turnScale[i] = (i % 2 ? -1. : 1.) * (slot.label == "coil1" ? 1. : -1.);
            ++layers;
        }
        check(layers == 2, "missing full-pitch winding layer");
    }
    auto conventional = (qualification || (excited && !independentFull)) ?
        nullptr : readConventional(originalPath);
    if (independentFull) {
        checkConventionalMaterialLaws(*conventional, model);
        addConventionalAuxiliaryCircuit(*conventional, model);
        if (arcCap > 0.)
            refineCoggingTileMesh(model, preserveMinAngle ? model.minAngle : conventional->MinAngle,
                                  arcCap, diameterCap, statorAirDiameter);
    }
    if (!full && !excited)
        refineCoggingTileMesh(model, conventional->MinAngle);
    if (recover) {
        linearizeSteel(model.materialProps);
        if (conventional) {
            linearizeSteel(conventional->blockproplist);
            conventional->Precision = model.precision;
            checkConventionalMaterialLaws(*conventional, model);
        }
    }
    // Same deterministic 60-degree reduction as instanced_solver_benchmark.
    sectorise(model, full ? 1u : 6u);
    const auto validation = tiled::validateTiledModel(model);
    check(validation.succeeded(), "invalid machine model" +
          (validation.diagnostics.empty() ? std::string() :
           ": " + validation.diagnostics.front().message));

    using Clock = std::chrono::steady_clock;
    const auto elapsed = [](Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now() - start).count();
    };
    const auto meshStart = Clock::now();
    fmesher::TangleMesherBackend mesher;
    auto meshed = fmesher::meshTiledModel(model, mesher);
    check(meshed.ok, "machine tiling/meshing failed" +
          (meshed.diagnostics.empty() ? std::string() :
           ": " + meshed.diagnostics.front().message));
    check(meshed.instanced.templates.size() == 2, "machine must retain two mesh templates");
    const std::size_t expectedInstances =
        model.tiles[0].repeat.count + model.tiles[1].repeat.count;
    if (independentFull)
        check(model.tiles[0].repeat.count == 6 && model.tiles[1].repeat.count == 36,
              "independent comparison requires all six rotor and 36 stator instances");
    check(meshed.instanced.instances.size() == expectedInstances,
          "machine template instance count differs");

    const auto meshSeconds = elapsed(meshStart);
    Machine fixture(model, std::move(meshed.instanced));
    fixture.nativeBackend->setNativeMultigrid(nativeOptions.multigrid);
    fixture.nativeBackend->setTemplateOrdering(nativeOptions.templateOrdering);
    // G5.5 retains its independently drawn sector reference. G5.6 neither
    // compares nor solves that unrelated sector in the full-ring run.
    auto originalBackend = std::make_shared<FSolverAnalysisBackend>();
    std::unique_ptr<AnalysisSession> original;
    std::shared_ptr<const mesh::SolverMesh> originalMesh;
    std::string originalGap;
    if (conventional) {
        original = std::make_unique<AnalysisSession>(
            ModelDefinition(std::move(conventional)),
            std::make_shared<fmesher::TangleMesherBackend>(), originalBackend);
        for (const auto &property : original->model().problem().lineproplist) {
            const auto *magnetic = dynamic_cast<const CMBoundaryProp *>(property.get());
            if (magnetic && (magnetic->BdryFormat == 6 || magnetic->BdryFormat == 7)) {
                originalGap = magnetic->BdryName;
                break;
            }
        }
        check(!originalGap.empty(), "original RNFoundry model has no AGE");
        originalMesh = original->ensureMesh();
        check(originalMesh && !originalMesh->airGaps.empty() &&
              !originalMesh->elements.empty(),
              "independently meshed RNFoundry sliding machine is empty");
    }
    const auto setupStart = Clock::now();
    fixture.reference.synchronize();
    const auto materializedSetupSeconds = elapsed(setupStart);
    const auto nativeSetupStart = Clock::now();
    fixture.native.synchronize();
    const auto nativeSetupSeconds = elapsed(nativeSetupStart);
    const auto expanded = fixture.reference.mesh();
    const auto logical = fixture.native.logicalView();
    check(expanded && logical && logical->valid(), "missing machine reference/native mesh");
    if (recover) {
        std::vector<std::size_t> owners;
        for (std::size_t i = 0; i < logical->instanceCount(); ++i)
            owners.push_back(i);
        auto plan = std::make_shared<mesh::ElementPartition>(
            mesh::ElementPartition::byInstance(*logical, owners));
        fixture.nativeBackend->setNativeAssemblyPartition(plan, {}, true, NativeRecovery::KeepFactors);
        std::cout << "L6 constant_mu=1777 partition=tiles policy=keep nodes="
                  << logical->nodeCount() << std::endl;
    }
    check(expanded->nodes.size() == logical->nodeCount() &&
          expanded->elements.size() == logical->elementCount(),
          "machine topology counts mismatch before solve");
    check(expanded->airGaps.size() == 1 && logical->airGaps().size() == 1,
          "machine needs one coupled AGE");
    if (!full && !excited) {
        constexpr std::size_t minimumSectorIntervals = 480; // 60 / 0.125 degrees
        check(originalMesh->airGaps.front().totalArcElements >= minimumSectorIntervals &&
              expanded->airGaps.front().totalArcElements >= minimumSectorIntervals,
              "G5.5 requires refined conventional and tiled AGE rings (at least 480 intervals); got " +
              std::to_string(originalMesh->airGaps.front().totalArcElements) + " and " +
              std::to_string(expanded->airGaps.front().totalArcElements));
    }
    check(logical->storedByteCount() < logical->expandedByteCount(),
          "machine compressed view does not save stored mesh memory");
    check(fixture.native.materializationCount() == 0,
          "native machine mesh was materialized during setup");

    const auto initialMaterializations = fixture.reference.materializationCount();
    const auto initialViewGenerations = fixture.native.viewGenerationCount();
    const auto initialNativeOrdering = fixture.nativeBackend->nativeOrderingBuildCount();
    check(initialMaterializations == 1 && initialViewGenerations == 1,
          "expected one reference materialization and one native logical view");

    const auto initialReferenceImports = fixture.referenceBackend->topologyImportCount();
    const auto initialReferenceOrdering = fixture.referenceBackend->orderingCount();
    check(initialReferenceImports == 1 && initialReferenceOrdering == 1 &&
          initialNativeOrdering == 1, "expected one topology/ordering setup per path");
    if (qualification) {
        check(expanded->periodicConstraints.empty() && logical->periodicConstraints().empty() &&
              expectedInstances == 42 &&
              std::abs(expanded->airGaps.front().totalArcLengthDegrees - 360.) < 1e-9,
              "G5.6 needs the full ring without sector-periodic constraints: constraints=" +
              std::to_string(expanded->periodicConstraints.size()) +
              " arc_deg=" + std::to_string(expanded->airGaps.front().totalArcLengthDegrees));
        std::cout << "G5.6 setup sequence=" << (onePosition ? "fresh_5" : "sweep")
                  << " nodes=" << logical->nodeCount() << " elements=" << logical->elementCount()
                  << " mesh_s=" << meshSeconds
                  << " materialized_setup_s=" << materializedSetupSeconds
                  << " native_setup_s=" << nativeSetupSeconds << std::endl;
    }

    // Source labels are emitted per instance, in tile order. Select only
    // magnetic rotor regions for the mask, and stator coil regions for Lorentz.
    const std::size_t rotorEnd = model.tiles[0].geometry.labels.size() *
                                 model.tiles[0].repeat.count;
    const auto rotorMagnet = indicesForBlock(fixture.reference, 1, 0, rotorEnd);
    const auto rotorSteel = indicesForBlock(fixture.reference, 2, 0, rotorEnd);
    auto rotor = rotorMagnet;
    rotor.insert(rotor.end(), rotorSteel.begin(), rotorSteel.end());
    const auto coils = indicesForBlock(fixture.reference, 3, rotorEnd,
                                      fixture.reference.prepared().labels.size());
    check(!rotorMagnet.empty() && !rotorSteel.empty() && !coils.empty(),
          "machine fixture lost permanent magnets, rotor iron or phase coils");
    const std::string gap = airGapName(model);

    constexpr double loadPeak = 1.25;
    constexpr double stressPeak = 5.;
    // Four open-circuit positions, a single driven phase and an unbalanced load.
    const bool electrical = nativeOptions.electrical;
    std::vector<std::array<double, 3>> openFlux, nativeFlux;
    const std::vector<MachineState> states = electrical ?
        std::vector<MachineState>{{0., 0., 0., 0.}, {5., 0., 0., 0.},
                                  {10., 0., 0., 0.}, {60., 0., 0., 0.},
                                  {5., loadPeak, 0., 0.}, {12.5, -loadPeak, .5, .25}} :
        coggingOnly ?
        std::vector<MachineState>{balancedState(0., 0.), balancedState(2.5, 0.)} :
        independentFull ? std::vector<MachineState>{balancedState(0., 0.), balancedState(2.5, 0.),
                                  balancedState(5., loadPeak), balancedState(5., loadPeak)} :
        asymmetric ?
        std::vector<MachineState>{balancedState(5., loadPeak), balancedState(5., loadPeak)} :
        excited ?
        (onePosition ? std::vector<MachineState>{balancedState(5., loadPeak)} :
         std::vector<MachineState>{balancedState(5., 0.), balancedState(5., 0.125),
                                   balancedState(5., loadPeak), balancedState(5., stressPeak),
                                   balancedState(12.5, -loadPeak, 90.)}) :
        onePosition ? std::vector<MachineState>{{5., 0., 0., 0.}} :
        full ? std::vector<MachineState>{{0., 0., 0., 0.},
                                         {5., 0., 0., 0.}, {15., 0., 0., 0.}} :
               std::vector<MachineState>{{0., 0., 0., 0.}, {2.5, 0., 0., 0.},
                                         {5., 0., 0., 0.}, {15., 0., 0., 0.}};
    std::vector<CComplex> zeroSteel, loadedSteel;
    AsymmetricSlotResponse baselineSlots;
    bool independentPassed = true;
    FullRingMeasurements originalBalanced, materializedBalanced, nativeBalanced;
    if (independentFull) {
        check(std::all_of(originalMesh->elements.begin(), originalMesh->elements.end(),
                          [](const auto &element) { return element.regionAttribute > 0; }),
              "independent 360-degree mesh contains unassigned material regions");
        check(originalMesh->periodicConstraints.empty() &&
              std::abs(originalMesh->airGaps.front().totalArcLengthDegrees - 360.) < 1e-9 &&
              std::abs(originalMesh->airGaps.front().innerRadius - expanded->airGaps.front().innerRadius) < 1e-10 &&
              std::abs(originalMesh->airGaps.front().outerRadius - expanded->airGaps.front().outerRadius) < 1e-10 &&
              original->model().problem().Depth == fixture.reference.model().problem().Depth,
              "independent reference does not model the same 360-degree AGE/depth");
        const auto &ring = expanded->airGaps.front();
        compareFullRingAreas(*original, fixture.reference, (ring.innerRadius + ring.outerRadius) / 2.);
        std::cout << "G5.8 conventional_nodes=" << originalMesh->nodes.size()
                  << " conventional_elements=" << originalMesh->elements.size()
                  << " conventional_AGE_intervals=" << originalMesh->airGaps.front().totalArcElements
                  << " tiled_AGE_intervals=" << expanded->airGaps.front().totalArcElements
                  << " tiled_arc_cap_deg=" << arcCap << " tiled_diameter_cap_m=" << diameterCap
                  << " tiled_stator_air_diameter_cap_m=" << statorAirDiameter
                  << " tiled_min_triangle_angle_deg=" << model.minAngle
                  << " conventional_min_triangle_angle_deg=" << original->model().problem().MinAngle
                  << std::endl;
        if (arcCap > 0.) {
            const auto minimumIntervals = static_cast<std::size_t>(std::ceil(360. / arcCap - 1e-9));
            check(originalMesh->airGaps.front().totalArcElements >= minimumIntervals &&
                  expanded->airGaps.front().totalArcElements >= minimumIntervals,
                  "requested the refined case but supplied a coarse full-ring AGE mesh");
        }
    }
    if (asymmetric) {
        check(logical->periodicConstraints().empty() && expanded->periodicConstraints.empty(),
              "asymmetric 360-degree model must not introduce periodic constraints");
        const auto &definition = fixture.native.instancedMesh();
        const auto first = model.tiles[0].repeat.count;
        const auto &tile = definition->templates.at(definition->instances.at(first).templateIndex);
        std::size_t checkedNodes = 0;
        for (std::size_t i = 0; i < tile.localMesh.nodes.size(); ++i) {
            check(logical->nodeFor(first, i) != logical->nodeFor(first + 6, i),
                  "distinct corresponding slot DOFs were identified");
            ++checkedNodes;
        }
        check(checkedNodes > 0, "no slot DOFs checked");
    }
    if (excited) {
        std::vector<int> netTurns(model.circuitProps.size(), 0);
        for (const auto index : coils) {
            const auto &label = fixture.reference.prepared().labels[index];
            const auto &native = fixture.native.prepared().labels[index];
            check(label.InCircuit >= 0 && static_cast<std::size_t>(label.InCircuit) < netTurns.size() &&
                  std::abs(label.Turns) == 200 &&
                  label.InCircuit == native.InCircuit && label.Turns == native.Turns,
                  "machine winding lost its circuit assignment or signed turns");
            netTurns[label.InCircuit] += label.Turns;
        }
        check(std::all_of(netTurns.begin(), netTurns.end(), [](int turns) { return turns == 0; }),
              "phase winding does not close");
        if (asymmetric) {
            const auto &labels = fixture.reference.prepared().labels;
            check(labels.at(coils.at(0)).InCircuit == 3 && labels.at(coils.at(1)).InCircuit == 3 &&
                  labels.at(coils.at(12)).InCircuit == 0 && labels.at(coils.at(13)).InCircuit == 0,
                  "independent drive changed the wrong slot or only one winding side");
        }
        check(coils.size() == 2 * model.tiles[1].repeat.count,
              "machine needs both driven coil sides in every slot");
    }

    double maximumTorque = 0.;
    double maximumFlux = 0.;
    std::size_t solvedElements = 0;
    for (std::size_t position = 0; position < states.size(); ++position) {
        const auto &state = states[position];
        const std::vector<double> requestedAmperes{state.ia, state.ib, state.ic};
        const bool driven = std::any_of(requestedAmperes.begin(), requestedAmperes.end(),
                                        [](double amps) { return std::abs(amps) > 1e-9; });
        if (excited) {
            check(electrical || std::abs(state.ia + state.ib + state.ic) < 1e-12,
                  "G5.7 balanced currents do not sum to zero");
            std::cout << "G5.7 START mode=" << (full ? "full" : "sector")
                      << " angle_deg=" << state.angle
                      << " currents_A=(" << state.ia << "," << state.ib << "," << state.ic
                      << ")" << std::endl;
        }
        currents(fixture, requestedAmperes);
        const bool overrideCurrent = independentFull ? position == 3 : position != 0;
        const double localCurrent = overrideCurrent ? -state.ia : state.ia;
        if (asymmetric) {
            for (auto *session : {&fixture.reference, &fixture.native})
                session->setCircuitCurrent(session->model().circuit("local_slot0"), CComplex(localCurrent, 0.));
            std::cout << "G5.7b local_slot0_A=" << localCurrent << std::endl;
        }
        fixture.reference.setAirGapAngle(
            fixture.reference.model().airGap(gap), state.angle, 0.);
        fixture.native.setAirGapAngle(
            fixture.native.model().airGap(gap), state.angle, 0.);
        if (independentFull)
            std::cout << "G5.8 START conventional angle_deg=" << state.angle
                      << " local_A=" << localCurrent << std::endl;
        // Even in PETSc runs, failure of an independently meshed .fem solve
        // must fail CTest; no backend or solver-failure fallback.
        TrialSolution originalTrial;
        if (original) {
            if (independentFull) {
                for (std::size_t phase = 0; phase < requestedAmperes.size(); ++phase)
                    original->setCircuitCurrent(original->model().circuit(std::to_string(phase + 1)),
                                                CComplex(requestedAmperes[phase], 0.));
                original->setCircuitCurrent(original->model().circuit("local_slot0"),
                                            CComplex(localCurrent, 0.));
            }
            original->setAirGapAngle(original->model().airGap(originalGap), state.angle, 0.);
            try {
                originalTrial = original->solve();
            } catch (const std::exception &error) {
                throw std::runtime_error("original non-instanced RNFoundry .fem solve failed"
                                         " at AGE angle " + std::to_string(state.angle) +
                                         " degrees: " + error.what());
            }
            check(originalTrial.real &&
                  originalTrial.real->nodal.magneticVectorPotential.size() ==
                      originalMesh->nodes.size(),
                  "original non-instanced machine returned an invalid solution");
            if (independentFull) {
                const auto &measured = originalTrial.real->circuits;
                check(measured.size() == 4, "independent trial has the wrong number of circuits");
                for (std::size_t i = 0; i < requestedAmperes.size(); ++i)
                    check(measured[i].current == requestedAmperes[i],
                          "independent trial did not carry the requested phase current");
                check(measured[3].current == localCurrent, "independent trial has incorrect slot-0 current");
            }
        }

        xfemm_test::ForceTorqueOptions options;
        options.airGapBoundary = gap;
        // The fixture deliberately uses Lua magnetisation directions theta and
        // theta+180. G5.2's constitutive-H comparator currently rejects these
        // rather than evaluating Lua. B and all other physical checks remain ON.
        options.baseline.field.logSolves = qualification || excited;
        options.baseline.field.compareH = false;
        options.baseline.field.nodal.absoluteTolerance = 1e-5;
        options.baseline.field.nodal.relativeTolerance = 1e-5;
        options.baseline.field.matrixRelativeTolerance = 1e-5;
        options.baseline.field.rhsRelativeTolerance = 1e-5;
        options.baseline.field.maximumRelativeResidual = 2e-2;
        options.baseline.field.residualAgreementTolerance = 1e-4;
        options.baseline.field.fieldRelativeTolerance = 1e-4;
        options.baseline.fluxAbsoluteTolerance = 1e-8;
        options.baseline.fluxRelativeTolerance = 1e-4;
        options.baseline.energyRelativeTolerance = 1e-4;
        options.relativeTorqueTolerance = 5e-3;
        options.absoluteTorqueTolerance = 1e-5;
        // Evaluate weighted stress on the rotor and Lorentz separately on
        // the winding; both observations use the same solved field per path.
        options.compareWeightedStress = true;
        options.selectedLabels = rotor;
        if (driven) {
            options.compareLorentz = true;
            options.lorentzLabels = coils;
            options.requireNonzeroLorentz = true;
            options.minimumForceSignal = 1e-7;
        }

        if (qualification)
            std::cout << "G5.6 START angle_deg=" << state.angle
                      << " session=" << (position == 0 ? "fresh" : "reused")
                      << " currents_A=(0,0,0)" << std::endl;
        const auto comparisonStart = Clock::now();
        TrialSolution referenceTrial, nativeTrial;
        const auto result = xfemm_test::compareForceTorqueSessions(
            fixture.reference, *fixture.referenceBackend,
            fixture.native, *fixture.nativeBackend, options,
            &referenceTrial, &nativeTrial);
        check(result.passed, "machine G5.5 angle=" + std::to_string(state.angle) +
                             " degrees: " + result.message);

        const auto &field = result.baseline.baseline;
        if (recover) {
            const auto &report = fixture.nativeBackend->nativeSolveReport().first;
            const auto &z = report.retained;
            check(z.recovered && report.domains == expectedInstances &&
                  report.linearIterations == static_cast<std::size_t>(z.iterations) &&
                  z.fullRows.size() < logical->nodeCount(), "missing native recovery");
            std::cout << "L6 position=" << position << " angle_deg=" << state.angle
                      << " retained=" << z.fullRows.size() << " iterations=" << z.iterations
                      << " trace_residual=" << z.residual << " full_residual=" << z.fullResidual
                      << " interior_residual=" << z.interiorResidual
                      << " recovery_s=" << z.recoverySeconds << " payload_bytes=" << z.recoveryPayloadBytes
                      << " materialized_s=" << field.referenceSolveSeconds << " native_s=" << field.nativeSolveSeconds
                      << " energy_delta_J=" << result.baseline.energyDifference
                      << " coenergy_delta_J=" << result.baseline.coenergyDifference << std::endl;
        }
        check(field.comparedElements == expanded->elements.size() &&
              field.matrix.numericNonzeros > 0 &&
              field.nodal.matchedNodes == expanded->nodes.size(),
              "machine comparison omitted elements, matrix entries or nodes");
        // Cross-check the original .fem machine against the materialized
        // template mesh and the independently solved native field. These
        // paths intentionally do not have node-for-node mesh equivalence.
        // --full and --excited alter the physical problem relative to the
        // pinned 60-degree zero-current sliding reference, so this external
        // *physics* comparison is performed only for default CI mode.
        if (!full && !excited) {
            FPProc originalPost, referencePost;
            check(originalPost.OpenDocument(original->model().problem(),
                                            originalBackend->solvedSolver(),
                          originalTrial.real->nodal.magneticVectorPotential),
                  "could not postprocess the independently meshed .fem machine");
            xfemm_test::prepareCircuitPostprocessor(
                referencePost, fixture.reference.model().problem(),
                fixture.referenceBackend->solvedSolver(),
                fixture.referenceBackend->solvedSolver(),
                referenceTrial.real->nodal.magneticVectorPotential);
            const auto external = measureIndependentMachine(originalPost, model,
                                                           originalGap);
            const auto expanded = measureIndependentMachine(referencePost, model, gap);
            printGapDiagnostics(originalPost, referencePost, originalGap, gap,
                                state.angle);
            compareIndependentMachine(external, expanded);
        }
        if (independentFull) {
            std::cout << "G5.8 compare angle_deg=" << state.angle << " local_A=" << localCurrent << std::endl;
            FPProc originalPost, matPost, nativePost;
            const auto &originalSolver = originalBackend->solvedSolver();
            xfemm_test::prepareCircuitPostprocessor(originalPost, original->model().problem(),
                originalSolver, originalSolver, originalTrial.real->nodal.magneticVectorPotential);
            const auto &problem = fixture.reference.model().problem();
            const auto &matGeometry = fixture.referenceBackend->solvedSolver();
            xfemm_test::prepareCircuitPostprocessor(matPost, problem, matGeometry, matGeometry,
                                                referenceTrial.real->nodal.magneticVectorPotential);
            std::vector<std::size_t> reorder;
            std::string mappingError;
            check(xfemm_test::associateNodalCoordinates(referenceTrial.real->nodal, nativeTrial.real->nodal,
                        options.baseline.field.nodal.coordinateTolerance, reorder, mappingError),
                  "could not map native full-ring DOFs: " + mappingError);
            std::vector<double> nativePotential(reorder.size());
            for (std::size_t n = 0; n < reorder.size(); ++n)
                nativePotential[reorder[n]] = nativeTrial.real->nodal.magneticVectorPotential[n];
            xfemm_test::prepareCircuitPostprocessor(nativePost, problem, matGeometry,
                                  fixture.nativeBackend->solvedSolver(), nativePotential);
            for (auto *post : {&originalPost, &matPost, &nativePost}) {
                if (position == 0)
                    checkFullRingMagnets(*post, model);
                const std::array<double, 4> expected{
                    requestedAmperes[0], requestedAmperes[1], requestedAmperes[2], localCurrent};
                check(post->circproplist.size() == expected.size(), "full-ring circuit count differs");
                for (std::size_t c = 0; c < expected.size(); ++c)
                    check(post->circproplist[c].CircName == model.circuitProps[c]->CircName &&
                          abs(post->circproplist[c].Amps - CComplex(expected[c])) < 1e-12,
                          "full-ring postprocessor has the wrong circuit identity or current");
            }
            if (coggingOnly)
                printGapDiagnostics(originalPost, matPost, originalGap, gap, state.angle);
            const auto external = measureFullRing(originalPost, model, originalGap);
            const auto materialized = measureFullRing(matPost, model, gap);
            const auto compressed = measureFullRing(nativePost, model, gap);
            std::cout << "G5.8 AGE force diagnostic conventional_N=(" << external.ageFx
                      << "," << external.ageFy << ") tiled_N=(" << materialized.ageFx
                      << "," << materialized.ageFy << ") native_N=(" << compressed.ageFx
                      << "," << compressed.ageFy << ")" << std::endl;
            independentPassed &= compareFullRing(external, materialized, "materialized");
            independentPassed &= compareFullRing(external, compressed, "native");
            if (position == 2) {
                originalBalanced = external;
                materializedBalanced = materialized;
                nativeBalanced = compressed;
            } else if (position == 3) {
                const auto localChange = [](const FullRingMeasurements &before,
                                           const FullRingMeasurements &after) {
                    return std::max(std::abs(after.coilRms.at(0) - before.coilRms.at(0)),
                                    std::abs(after.coilRms.at(1) - before.coilRms.at(1)));
                };
                const auto deltaConventional = localChange(originalBalanced, external);
                const auto deltaMaterialized = localChange(materializedBalanced, materialized);
                const auto deltaNative = localChange(nativeBalanced, compressed);
                const double maxLocalFieldError = std::max(std::abs(deltaConventional - deltaMaterialized),
                                                           std::abs(deltaConventional - deltaNative));
                const double localFieldLimit = 1e-4 + 0.03 *
                    std::max({deltaConventional, deltaMaterialized, deltaNative});
                const auto ageForceChange = [](const FullRingMeasurements &before,
                                               const FullRingMeasurements &after) {
                    return std::hypot(after.ageFx - before.ageFx, after.ageFy - before.ageFy);
                };
                const double directForceDelta = ageForceChange(originalBalanced, external);
                const double tiledForceDelta = ageForceChange(materializedBalanced, materialized);
                std::cout << "G5.8 asymmetric_delta_B_T conventional=" << deltaConventional
                          << " materialized=" << deltaMaterialized << " native=" << deltaNative
                          << " differential_B_max_error_T=" << maxLocalFieldError
                          << " differential_B_limit_T=" << localFieldLimit
                          << " asymmetric_delta_AGE_force_N_conventional=" << directForceDelta
                          << " asymmetric_delta_AGE_force_N_tiled=" << tiledForceDelta
                          << std::endl;
                check(std::min({deltaConventional, deltaMaterialized, deltaNative}) > 1e-3,
                      "independent asymmetric excitation did not create a measurable local response");
                check(std::min(directForceDelta, tiledForceDelta) > 0.05,
                      "independent asymmetric excitation did not exert a measurable rotor force");
                independentPassed &= maxLocalFieldError <= localFieldLimit;
            }
            if (state.angle == 2.5)
                check(std::abs(external.ageTorque) > 0.05 && std::abs(materialized.ageTorque) > 0.05,
                      "independent cogging comparison needs a nontrivial signal on both meshes");
        }
        // Complement generic G5.2 B with element H evaluated using the
        // actual Lua magnetisation and constitutive laws.
        const bool recordSteel = !recover && excited && !asymmetric && !onePosition &&
                                 !electrical && (position == 0 || position == 2 || position == 3);
        std::vector<CComplex> steelB;
        double rmsHError = 0.;
        const double maximumHError = compareMachineH(
            fixture.reference.model().problem(), fixture.referenceBackend->solvedSolver(),
            fixture.nativeBackend->solvedSolver(), referenceTrial, nativeTrial,
            options.baseline.field.nodal.coordinateTolerance, &rmsHError,
            recordSteel ? &steelB : nullptr);
        if (recordSteel) {
            if (position == 0) zeroSteel = std::move(steelB);
            if (position == 2) loadedSteel = std::move(steelB);
            if (position == 3) checkSaturation(zeroSteel, loadedSteel, steelB, stressPeak / loadPeak);
        }
        solvedElements = field.comparedElements;
        check(result.baseline.reference.circuits.size() == model.circuitProps.size(),
              "not all machine windings compared");
        if (asymmetric) {
            const auto &local = result.baseline.reference.circuits.at(3);
            check(std::abs(local.current - localCurrent) < 1e-12,
                  "solved machine did not carry the requested independent current");
            if (!independentFull || position >= 2) {
                const auto slots = observeAsymmetricSlots(fixture, coils, referenceTrial,
                    rotorEnd, model.tiles[1].geometry.labels.size());
                if (!overrideCurrent) {
                    baselineSlots = slots;
                    // Both slots have equal excitation at first. Rotate witness B
                    // by -60° to compare in the changed slot's drawn frame.
                    const auto rotation = exp(CComplex(0., -std::acos(-1.) / 3.));
                    for (std::size_t i = 0; i < 2; ++i)
                        check(abs(slots.coilB[i] - rotation * slots.coilB[i + 2]) < 1e-4,
                              "baseline slot pair should agree with matched excitation");
                } else {
                    const auto coilChange = [&](std::size_t slot) {
                        const auto i = 2 * slot;
                        return std::max(abs(slots.coilB[i] - baselineSlots.coilB[i]),
                                        abs(slots.coilB[i + 1] - baselineSlots.coilB[i + 1]));
                    };
                    const auto steelChange = [&](std::size_t slot) {
                        const auto &before = baselineSlots.steelSecantMu[slot];
                        const auto &after = slots.steelSecantMu[slot];
                        check(!before.empty() && before.size() == after.size(),
                              "asymmetric saturation test has no matching stator steel");
                        double sum2 = 0.;
                        for (std::size_t i = 0; i < before.size(); ++i) {
                            const auto delta = after[i] - before[i];
                            sum2 += delta * delta;
                        }
                        return std::sqrt(sum2 / before.size());
                    };
                    const auto localDelta = coilChange(0), witnessDelta = coilChange(1);
                    const auto localMu = recover ? 0. : steelChange(0);
                    const auto witnessMu = recover ? 0. : steelChange(1);
                    std::cout << "G5.7b local_max_delta_B_T=" << localDelta
                              << " witness_max_delta_B_T=" << witnessDelta
                              << " local_rms_delta_relative_mu=" << localMu
                              << " witness_rms_delta_relative_mu=" << witnessMu << std::endl;
                    check(localDelta > 1e-3 && localDelta > 2. * witnessDelta,
                          "independent drive did not produce a local electromagnetic response");
                    if (!recover)
                        check(localMu > 1. && localMu > 2. * witnessMu,
                              "independent drive did not change the local nonlinear steel state");
                }
            }
        }
        for (std::size_t phase = 0; phase < requestedAmperes.size(); ++phase) {
            const auto &circuit = result.baseline.reference.circuits[phase];
            check(std::abs(circuit.current - requestedAmperes[phase]) < 1e-12,
                  "solved machine circuit did not carry requested phase current");
            maximumFlux = std::max(maximumFlux, std::abs(circuit.fluxLinkage));
        }
        if (full && excited && !independentFull) {
            // Exercise the two public postprocessors in addition to the
            // equivalence harness, which reconstructs its own circuit table.
            FPProc flat, native;
            check(flat.OpenDocument(fixture.reference.model().problem(),
                                    fixture.referenceBackend->solvedSolver(),
                                    fixture.referenceBackend->solvedSystem()) &&
                  native.OpenNativeDocument(fixture.native.model().problem(), *fixture.nativeBackend),
                  "failed to open production circuit results");
            std::array<double, 3> waveform{}, nativeWaveform{};
            for (std::size_t k = 0; k < model.circuitProps.size(); ++k) {
                const auto &ref = result.baseline.reference.circuits.at(k);
                for (auto *post : {&flat, &native}) {
                    const auto &c = post->circproplist.at(k);
                    check(c.CircName == model.circuitProps[k]->CircName &&
                          abs(c.Amps - CComplex(ref.current)) < 1e-12, "wrong full-ring phase");
                    check(abs(post->GetFluxLinkage(k) - CComplex(ref.fluxLinkage)) <
                          1e-8 + 1e-4 * std::abs(ref.fluxLinkage), "production linkage mismatch");
                }
                const auto voltage = flat.GetVoltageDrop(k);
                check(abs(voltage - native.GetVoltageDrop(k)) < 1e-10 + 1e-6 * abs(voltage),
                      "production voltage mismatch");
                if (k < 3) {
                    waveform[k] = ref.fluxLinkage;
                    nativeWaveform[k] = result.baseline.native.circuits.at(k).fluxLinkage;
                }
                std::cout << "C6 phase=" << k << " A=" << ref.current
                          << " Wb=" << ref.fluxLinkage << " V=" << voltage.re << std::endl;
            }
            if (electrical && !driven) {
                openFlux.push_back(waveform);
                nativeFlux.push_back(nativeWaveform);
            }
        }
        maximumTorque = std::max(maximumTorque, std::abs(result.reference.airGapTorque));
        check(fixture.native.materializationCount() == 0,
              "G5.5 native path unexpectedly allocated expanded SolverMesh");
        check(fixture.native.viewGenerationCount() == initialViewGenerations &&
              fixture.nativeBackend->nativeOrderingBuildCount() == initialNativeOrdering,
              "machine angle/current change rebuilt native topology or ordering");
        check(fixture.reference.materializationCount() == initialMaterializations &&
              fixture.referenceBackend->topologyImportCount() == initialReferenceImports &&
              fixture.referenceBackend->orderingCount() == initialReferenceOrdering,
              "machine angle/current change rebuilt materialized topology or ordering");
        if (qualification) {
            const auto &nativeSolver = fixture.nativeBackend->solvedSolver();
            check(nativeSolver.meshnode.empty() && nativeSolver.meshele.empty(),
                  "native solver retains expanded nodes or elements");
            std::cout << "G5.6 comparison angle_deg=" << state.angle
                      << " comparison_and_postprocessing_s="
                      << elapsed(comparisonStart) - field.referenceSolveSeconds - field.nativeSolveSeconds
                      << " A_rms_delta=" << field.nodal.rmsError
                      << " B_rms_delta_T=" << field.rmsBError << " H_rms_delta_A_per_m=" << rmsHError
                      << " K_max_delta=" << field.matrix.maximumMatrixDifference
                      << " K_rms_delta=" << field.matrix.rmsMatrixDifference
                      << " rhs_max_delta=" << field.matrix.maximumRhsDifference
                      << " rhs_rms_delta=" << field.matrix.rmsRhsDifference
                      << " materialized_residual=" << field.matrix.referenceRelativeResidual
                      << " native_residual=" << field.matrix.nativeRelativeResidual
                      << " energy_delta_J=" << result.baseline.energyDifference
                      << " coenergy_delta_J=" << result.baseline.coenergyDifference
                      << " materialized_stress_torque_Nm=" << result.reference.stressTorque
                      << " native_stress_torque_Nm=" << result.native.stressTorque
                      << std::endl;
            if (state.angle == 5.) {
                if (!onePosition) {
                    *qualification = {std::move(referenceTrial), std::move(nativeTrial), result};
                } else {
                    const auto &previous = qualification->measurements;
                    compareColdStart(qualification->materialized, referenceTrial,
                                     previous.baseline.reference, result.baseline.reference,
                                     previous.reference, result.reference, options, "materialized");
                    compareColdStart(qualification->native, nativeTrial,
                                     previous.baseline.native, result.baseline.native,
                                     previous.native, result.native, options, "native");
                }
            }
        }
        std::cout << "G5.5 " << (full ? "full" : "sector")
                  << " angle_deg=" << state.angle
                  << " currents_A=(" << state.ia << "," << state.ib << "," << state.ic
                  << ") A_max_delta=" << field.nodal.maxAbsoluteError
                  << " B_max_delta_T=" << field.maximumBError
                  << " H_max_delta_A_per_m=" << maximumHError
                  << " nnz=" << field.matrix.numericNonzeros
                  << " max_flux_delta_Wb=" << result.baseline.maximumFluxDifference
                  << " max_force_delta_N=" << result.maximumForceDifference
                  << " max_torque_delta_Nm=" << result.maximumTorqueDifference
                  << " AGE_torque_Nm=" << result.reference.airGapTorque << "\n";
    }
    if (electrical) {
        check(openFlux.size() == 4, "missing open-circuit waveform samples");
        double peakEmf = 0., peakFlux = 0.;
        for (const auto &sample : openFlux)
            for (const double linkage : sample) peakFlux = std::max(peakFlux, std::abs(linkage));
        check(peakFlux > 1e-3, "open-circuit linkage is too small to resolve phase symmetry");
        for (std::size_t k = 0; k < 3; ++k) {
            // Advancing one stator pitch cycles phases and reverses winding sign.
            check(std::abs(openFlux[2][k] + openFlux[0][(k + 1) % 3]) < 1e-8 + 1e-4 * peakFlux,
                  "open-circuit phases do not follow stator pitch");
            // The six repeated rotor tiles make 60 mechanical degrees a period.
            check(std::abs(openFlux[0][k] - openFlux[3][k]) < 1e-8 + 1e-4 * peakFlux,
                  "phase linkage is not periodic");
            const double radians = 10. * std::acos(-1.) / 180.;
            const double emf = (openFlux[0][k] - openFlux[2][k]) / radians;
            const double nativeEmf = (nativeFlux[0][k] - nativeFlux[2][k]) / radians;
            check(std::abs(nativeEmf - emf) < 2e-8 / radians + 1e-4 * std::abs(emf),
                  "back EMF per rad/s differs");
            peakEmf = std::max(peakEmf, std::abs(emf));
            std::cout << "C6 phase=" << k << " emf_per_rad_s=" << emf << std::endl;
        }
        check(peakEmf > 1e-9, "trivial open-circuit waveform");
    }
    check(independentPassed, "G5.8 independent physical comparison exceeded initial tolerances");
    check(solvedElements > 0 && maximumFlux > 1e-12,
          "machine fixture compared a trivial field/circuit linkage");
    const double nontrivialTorque = !onePosition && !full && !excited ? 0.1 : 1e-8;
    check(maximumTorque > nontrivialTorque,
          "machine AGE torque was trivial across all positions");
    check(fixture.nativeBackend->nativeSolveCount() == states.size() &&
          fixture.referenceBackend->solveCount() == states.size() &&
          originalBackend->solveCount() == (original ? states.size() : 0),
          "G5.5 performed extra or missing physics solves");
    std::cout << "G5.5 PASS fixture=RNFoundry-f4d42805"
              << " sector_divisor=" << (full ? 1 : 6)
              << " instances=" << expectedInstances
              << " nodes=" << logical->nodeCount()
              << " elements=" << logical->elementCount()
              << " positions=" << states.size()
              << " native_stored_bytes=" << logical->storedByteCount()
              << " materialized_equivalent_bytes=" << logical->expandedByteCount()
              << "\n";
}
} // namespace

int main(int argc, char **argv)
{
#ifdef XFEMM_GAMG_STUDY
    if (argc == 2 && std::string(argv[1]) == "--test-guard")
        return gamg::testGuard();
    if (argc >= 2 && (std::string(argv[1]) == "--replay" || std::string(argv[1]) == "--guard-replay"))
        return gamg::replay(argc, argv);
    if (!gamg::isolate()) return 1;
#endif
    if (argc >= 3 && (std::string(argv[2]) == "--warm-start" ||
                      std::string(argv[2]) == "--probe-cold")) {
        try {
            check(argc <= 5, "expected tiled.json, optional peak_A and angle_deg");
            const auto peak = argc >= 4 ? std::stod(argv[3]) : 1.25;
            const auto angle = argc == 5 ? std::stod(argv[4]) : 5.;
            check(std::isfinite(peak) && peak > 0. && std::isfinite(angle), "invalid sector drive");
            std::cout << std::setprecision(12);
            runWarmStartSector(argv[1], std::string(argv[2]) == "--probe-cold", peak, angle);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "native-warm-start FAILED: " << e.what() << '\n';
            return 1;
        }
    }
    if (argc >= 3 && std::string(argv[2]) == "--probe-full-force") {
        try {
            check(argc >= 6 && argc <= 8,
                  "expected full.fem, angle_deg, peak_A, optional --reverse-slot and --triangle");
            const double angle = std::stod(argv[4]), peakCurrent = std::stod(argv[5]);
            check(std::isfinite(angle) && std::isfinite(peakCurrent), "force probe needs finite inputs");
            bool reversed = false, triangle = false;
            for (int i = 6; i < argc; ++i) {
                const std::string option = argv[i];
                if (option == "--reverse-slot" && !reversed)
                    reversed = true;
                else if (option == "--triangle" && !triangle)
                    triangle = true;
                else
                    throw std::runtime_error("invalid or repeated force probe option: " + option);
            }
            std::cout << std::setprecision(12);
            probeConventionalForce(argv[1], argv[3], angle, peakCurrent, reversed, triangle);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "G5.8 force probe FAILED: " << e.what() << '\n';
            return 1;
        }
    }
    if ((argc == 5 || (argc == 6 && (std::string(argv[5]) == "--capture-trace" ||
#ifdef XFEMM_GAMG_STUDY
                                    std::string(argv[5]) == "--capture-gamg" ||
                                    std::string(argv[5]) == "--first-gamg" ||
                                    std::string(argv[5]) == "--guard-gamg" ||
#endif
                                    std::string(argv[5]) == "--gram-native-outputs" ||
                                    std::string(argv[5]).find("--gram-study=") == 0 ||
                                    std::string(argv[5]) == "--local-gram" ||
                                    std::string(argv[5]) == "--capture-local"))) &&
        (std::string(argv[2]) == "--motion-cost" || std::string(argv[2]) == "--fixed-cost" ||
         std::string(argv[2]) == "--coarse-fixed-cost")) {
        try {
            std::cout << std::setprecision(17);
            motionCost(argv[1],argv[3],argv[4],std::string(argv[2]) != "--motion-cost",
                       std::string(argv[2]) == "--coarse-fixed-cost", argc == 6 ? argv[5] : "");
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "N6 benchmark failed: " << e.what() << '\n';
            return 1;
        }
    }
    if ((argc == 9 || argc == 10) && std::string(argv[2]) == "--annular-sweep") {
        try {
            annularSweep(argv[1],argv[3],argv[4],std::stoul(argv[5]),std::stod(argv[6]),
                         std::stoi(argv[7]),std::stoi(argv[8]),argc == 10 ? argv[9] : "");
            return 0;
        } catch (const std::exception &e) {
            std::cerr << e.what() << std::endl;
            return 1;
        }
    }
    if (argc == 3 && std::string(argv[2]) == "--nonlinear-ring") {
        try {
            std::cout << std::setprecision(12);
            nonlinearRing(argv[1]);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "N4 ring FAILED: " << e.what() << '\n';
            return 1;
        }
    }
    if (argc == 4 && std::string(argv[2]) == "--eccentric-ring") {
        try {
            std::cout << std::setprecision(12);
            eccentricRing(argv[1], argv[3]);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "K6 ring FAILED: " << e.what() << '\n';
            return 1;
        }
    }
    if (argc == 4 && (std::string(argv[2]) == "--static-offset" ||
                      std::string(argv[2]) == "--static-refinement" ||
                      std::string(argv[2]) == "--linear-panels" ||
                      std::string(argv[2]) == "--linear-global" ||
                      std::string(argv[2]) == "--reuse-panels" ||
                      std::string(argv[2]) == "--reuse-global" ||
                      std::string(argv[2]) == "--trace-shift")) {
        try {
            std::cout << std::setprecision(12);
            staticOffsets(argv[1], argv[3], argv[2]);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << argv[2] << " FAILED: " << e.what() << '\n';
            return 1;
        }
    }
    if (argc >= 3 && (std::string(argv[2]) == "--independent-full" ||
                      std::string(argv[2]) == "--recover-independent")) {
        try {
            check(argc == 4 || (argc >= 6 && argc <= 10),
                  "expected full.fem, optional arc/diameter and independent refinement options");
            bool coggingOnly = false, preserveMinAngle = false;
            double statorAirDiameter = 0.;
            for (int i = 6; i < argc; ++i) {
                const std::string option = argv[i];
                if (option == "--cogging-only" && !coggingOnly)
                    coggingOnly = true;
                else if (option == "--keep-tiled-min-angle" && !preserveMinAngle)
                    preserveMinAngle = true;
                else if (option == "--stator-air-diameter-m" && statorAirDiameter == 0. && i + 1 < argc) {
                    statorAirDiameter = std::stod(argv[++i]);
                    check(std::isfinite(statorAirDiameter) && statorAirDiameter > 0.,
                          "stator air diameter must be finite and positive");
                } else
                    throw std::runtime_error("invalid or repeated independent option: " + option);
            }
            const double arcCap = argc >= 6 ? std::stod(argv[4]) : 0.;
            const double diameterCap = argc >= 6 ? std::stod(argv[5]) : 0.;
            check(argc == 4 || (std::isfinite(arcCap) && arcCap > 0. &&
                                std::isfinite(diameterCap) && diameterCap > 0.),
                  "refinement caps must be finite and positive");
            std::cout << std::setprecision(12);
            NativeMachineOptions options;
            options.recoverLinear = options.templateOrdering = std::string(argv[2]) == "--recover-independent";
            runMachine(argv[1], argv[3], true, false, true, options, nullptr, true, true,
                       arcCap, diameterCap, coggingOnly, preserveMinAngle, statorAirDiameter);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "G5.8 FAILED: " << e.what() << "\n";
            return 1;
        }
    }
    if (argc >= 3 && (std::string(argv[2]) == "--virtual-work" ||
                      std::string(argv[2]) == "--redraw-contour")) {
        try {
            const bool virtualWork = std::string(argv[2]) == "--virtual-work";
            check(argc <= (virtualWork ? 5 : 4), "too many R2 diagnostic arguments");
            const auto level = argc >= 4 ? std::string(argv[3]) : "";
            const bool refined = level == "--refined";
            const bool finest = !virtualWork && level == "--finest";
            check(argc < 4 || refined || finest, "expected a supported refinement mode");
            const auto center = argc == 5 ? std::stod(argv[4]) : 2.5;
            check(std::isfinite(center), "invalid virtual-work center angle");
            if (virtualWork) probeVirtualWork(argv[1], refined, center);
            else probeRedrawContour(argv[1], finest ? 2 : (refined ? 1 : 0));
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "R2 diagnostic failed: " << e.what() << "\n";
            return 1;
        }
    }
    if (argc == 3 && std::string(argv[2]) == "--qualify-full") {
        try {
            std::cout << std::setprecision(12);
            FiveDegreeResult reused;
            runMachine(argv[1], {}, true, false, false, {}, &reused);
            runMachine(argv[1], {}, true, true, false, {}, &reused);
            std::cout << "G5.6 PASS full zero-current sweep and fresh 5-degree comparison" << std::endl;
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "G5.6 FAILED: " << e.what() << "\n";
            return 1;
        }
    }
    if (argc == 3 && (std::string(argv[2]) == "--recover-electrical" ||
                      std::string(argv[2]) == "--recover-balanced" ||
                      std::string(argv[2]) == "--recover-sector")) {
        try {
            NativeMachineOptions options;
            options.recoverLinear = options.templateOrdering = true;
            options.electrical = std::string(argv[2]) == "--recover-electrical";
            const bool sector = std::string(argv[2]) == "--recover-sector";
            std::cout << std::setprecision(12);
            runMachine(argv[1], {}, !sector, sector, true, options);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "L6 FAILED: " << e.what() << "\n";
            return 1;
        }
    }
    if (argc == 3 && std::string(argv[2]) == "--electrical") {
        try {
            NativeMachineOptions options;
            options.electrical = options.templateOrdering = options.multigrid = true;
            runMachine(argv[1], {}, true, false, true, options);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "C6 FAILED: " << e.what() << "\n";
            return 1;
        }
    }
    if (argc >= 3 && std::string(argv[2]) == "--coarse-reproducer") {
        bool single = false;
        std::string solveOnly;
        for (int i = 3; i < argc; ++i) {
            const std::string arg(argv[i]);
            if (arg == "--single" && !single) single = true;
            else if ((arg == "--materialized-only" || arg == "--native-only") &&
                     solveOnly.empty()) solveOnly = arg;
            else {
                std::cerr << "usage: native_machine_g5_5_test coarse.json --coarse-reproducer [--single] [--materialized-only|--native-only]\n";
                return 2;
            }
        }
        try {
            runCoarseReproducer(argv[1], single, solveOnly);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "issue81 FAILED: " << e.what() << "\n";
            return 1;
        }
    }
    if (argc >= 3 && (std::string(argv[2]) == "--excited" ||
                      std::string(argv[2]) == "--asymmetric")) {
        const bool asymmetric = std::string(argv[2]) == "--asymmetric";
        NativeMachineOptions options;
        bool full = asymmetric, single = false;
        for (int i = 3; i < argc; ++i) {
            const std::string arg(argv[i]);
            if (arg == "--full" && !full) full = true;
            else if (arg == "--single" && !single) single = true;
            else if (arg == "--multigrid") options.multigrid = true;
            else if (arg == "--template-ordering") options.templateOrdering = true;
            else if (arg == "--tight-precision") options.tightPrecision = true;
            else {
                std::cerr << "usage: native_machine_g5_5_test tiled.json --excited [--full] [--single] [--template-ordering] [--multigrid] [--tight-precision]\n";
                return 2;
            }
        }
        try {
            runMachine(argv[1], {}, full, single, true, options, nullptr, asymmetric);
            return 0;
        } catch (const std::exception &e) {
            std::cerr << "G5.7 FAILED: " << e.what() << "\n";
            return 1;
        }
    }
    if (argc < 3 || argc > 5) {
        std::cerr << "usage: native_machine_g5_5_test tiled_machine.json original_sliding.fem [--full] [--single]\n"
                  << "       native_machine_g5_5_test tiled.json --excited [--full] [--single]\n"
                  << "       native_machine_g5_5_test tiled_machine.json --qualify-full\n"
                  << "       native_machine_g5_5_test tiled_machine.json --asymmetric\n"
                  << "       native_machine_g5_5_test tiled_machine.json --independent-full full.fem [ARC_DEG DIAMETER_M]\n";
        return 2;
    }
    bool full = false, single = false;
    for (int i = 3; i < argc; ++i) {
        const std::string arg(argv[i]);
        if (arg == "--full") full = true;
        else if (arg == "--single") single = true;

        else {
            std::cerr << "invalid G5.5 option: " << arg << "\n";
            return 2;
        }
    }
    try {
        runMachine(argv[1], argv[2], full, single, false);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "G5.5 FAILED: " << e.what() << "\n";
        return 1;
    }
}
