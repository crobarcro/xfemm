/*
   Native compressed magnetostatic assembly for xfemm.

   This file assembles a planar, static magnetostatic problem directly from a
   compact mesh::LogicalMeshView. It mirrors the physics of FSolver::Static2D in
   static2d.cpp, but iterates logical instances instead of a materialised element
   list, so it never stores the fully expanded mesh. The materialised Static2D
   path remains the oracle used by the equivalence tests.

   Scope of the native path (Milestone G):
     - planar coordinates;
     - linear anisotropic and nonlinear isotropic materials (B-H curve), including the
       lamination types handled by Static2D;
     - constant and position-dependent Lua magnetisation directions;
     - prescribed-current circuits, point currents, and line boundary
       conditions 0 and 2;
     - ordinary periodic constraints and air-gap elements.

   Analyses using a previous solution (incremental/frozen permeability),
   harmonic problems, and axisymmetric coordinates are outside this path.
   This entry point rejects them and does not select another solver.

   Per-logical-element permeability (mu1, mu2, v12) and element coordinates are
   solver working state, not part of the stored mesh; the stored topology stays
   compressed in the LogicalMeshView.
*/

#include "femmconstants.h"
#include "femmcomplex.h"
#include "fsolver.h"
#include "FSolverAnalysisBackend.h"
#include "NativeDofPartition.h"
#include "NativePartitionChanges.h"
#include "NativeLocalBlock.h"
#include "linsolve/LinearSystemBackend.h"
#include "lua.h"
#include "LuaInstance.h"
#include "mesh/LogicalMeshView.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <deque>
#include <limits>
#include <sstream>
#include <tuple>
#include <vector>

using femm::mesh::MeshIndex;
using NativeStatus = femm::NativeStaticSolveReport::Status;

namespace {

// Complete signed local equations in oriented triangle order, before
// global constraints. Keep indices in the existing connectivity arrays so
// linear H2 replay still stores just nine doubles per cached triangle.
struct ElementContribution {
    double upper[6]; // 00, 01, 02, 11, 12, 22
    double rhs[3];
};

void scatterElement(femm::LinearSystemBackend<double> &system,
                    const std::array<int, 3> &nodes, const ElementContribution &local,
                    femm::NativeRetainedSystem *retained = nullptr)
{
    int index = 0;
    for (int j = 0; j < 3; ++j) {
        for (int k = j; k < 3; ++k) {
            const double value = local.upper[index++];
            system.add_to(value, nodes[j], nodes[k]);
            if (retained)
                retained->add(nodes[j], nodes[k], value);
        }
        system.rhs()[nodes[j]] += local.rhs[j];
        if (retained)
            retained->addLoad(nodes[j], local.rhs[j]);
    }
}

// L3 diagnostic path only. Keep each domain's interior first and trace
// second. Rows contain sparse upper entries in this local numbering.
// The ordinary solver receives the entire system, without elimination.
class LocalAssembly {
    using Plan = femm::mesh::ElementPartition;
    using Block = femm::NativeLocalBlock;

public:
    LocalAssembly(const femm::mesh::LogicalMeshView &view, const Plan &plan,
                  const std::vector<femm::CMPointProp> &points,
                  const std::vector<femm::CMBoundaryProp> &lines,
                  femm::NativeStaticSolveReport &report, bool traceGlobal)
        : view(view), plan(plan), dofs(view, plan, points, lines), report(report), traceGlobal(traceGlobal)
    {
        report.retainedDofs = dofs.retainedCount();
        for (const auto &range : plan.ranges()) {
            if (range.owner == Plan::Global && !traceGlobal)
                continue;
            auto &nodes = blocks[range.owner].nodes;
            for (auto e = range.first; e < range.end; ++e) {
                const auto corners = view.elementNodes(e);
                nodes.insert(nodes.end(), corners.begin(), corners.end());
            }
        }
        report.domains = blocks.size() - blocks.count(Plan::Global);
        std::size_t privateRows = 0;
        for (auto &item : blocks) {
            auto &block = item.second;
            auto &nodes = block.nodes;
            std::sort(nodes.begin(), nodes.end());
            nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
            const auto split = std::stable_partition(nodes.begin(), nodes.end(), [&](MeshIndex n) {
                const auto owner = dofs.owner(n);
                if (owner != Plan::Global && owner != item.first)
                    throw std::logic_error("cross-domain interior edge");
                return owner != Plan::Global && owner == item.first;
            });
            block.interior = split - nodes.begin();
            privateRows += block.interior;
            block.rows.resize(nodes.size());
        }
        if (privateRows != dofs.interiorCount())
            throw std::logic_error("incomplete partition interior");
    }

    // Return false only for explicitly uncondensed elements.
    bool accumulate(MeshIndex e, const ElementContribution &local)
    {
        const auto owner = plan.owner(e);
        if (owner == Plan::Global) {
            ++report.globalElements;
            if (!traceGlobal)
                return false;
        } else {
            ++report.localElements;
        }
        auto &block = blocks.at(owner);
        auto nodes = view.elementNodes(e);
        for (auto &node : nodes)
            node = block.index(node, dofs.owner(node) == Plan::Global);
        int index = 0;
        for (int j = 0; j < 3; ++j) {
            block.rows[nodes[j]].rhs += local.rhs[j];
            for (int k = j; k < 3; ++k) {
                const auto pair = std::minmax(nodes[j], nodes[k]);
                block.rows[pair.first].add(pair.second, local.upper[index++]);
            }
        }
        return owner != Plan::Global;
    }

    template<typename Mapping>
    std::vector<int> retainedRows(const Mapping &mapped) const
    {
        std::vector<int> rows;
        rows.reserve(dofs.retainedCount());
        for (MeshIndex i = 0; i < view.nodeCount(); ++i)
            if (dofs.owner(i) == Plan::Global)
                rows.push_back(mapped(i));
        return rows;
    }

    template<typename Mapping>
    void scatter(femm::LinearSystemBackend<double> &system, const Mapping &mapped,
                 const femm::NativeBlockObserver &observe, femm::NativeRetainedSystem *retained) const
    {
        if (report.localElements + report.globalElements != view.elementCount())
            throw std::logic_error("incomplete local assembly");
        for (const auto &item : blocks) {
            // Global elements already went directly to the ordinary and
            // retained systems. Their optional mirror is diagnostic only.
            if (item.first == Plan::Global) continue;
            const auto &block = item.second;
            if (observe)
                observe(item.first, block);
            if (retained) {
                std::vector<int> trace;
                for (auto i = block.interior; i < block.nodes.size(); ++i)
                    trace.push_back(mapped(block.nodes[i]));
                std::vector<int> privateRows;
                if (retained->recovering()) {
                    privateRows.reserve(block.interior);
                    for (std::size_t i = 0; i < block.interior; ++i)
                        privateRows.push_back(mapped(block.nodes[i]));
                }
                retained->addBlock(item.first, block, trace, std::move(privateRows));
            }
            for (std::size_t i = 0; i < block.rows.size(); ++i) {
                const int row = mapped(block.nodes[i]);
                system.rhs()[row] += block.rows[i].rhs;
                for (const auto &entry : block.rows[i].upper) {
                    system.add_to(entry.second, row, mapped(block.nodes[entry.first]));
                    if (i >= block.interior)
                        ++report.bbEntries;
                    else if (entry.first >= block.interior)
                        ++report.ibEntries;
                    else
                        ++report.iiEntries;
                }
            }
        }
    }

    void release(femm::detail::NativePartitionSnapshot &snapshot)
    {
        snapshot.blocks = std::move(blocks);
    }

private:
    const femm::mesh::LogicalMeshView &view;
    const Plan &plan;
    femm::NativeDofPartition dofs;
    femm::NativeStaticSolveReport &report;
    bool traceGlobal;
    std::map<std::size_t, Block> blocks;
};

// Mx + My is the Gram matrix of the shape gradients scaled by signed
// area. Rigid rotations preserve it. Check the actual welded geometry once
// per occurrence, since a seam may be accepted with a small displacement.
struct IsotropicStiffness {
    double m[3][3] = {};
    bool initialized = false;

    bool matches(const double p[3], const double q[3], double area)
    {
        const double scale = -1. / (4. * area);
        for (int j = 0; j < 3; ++j) {
            for (int k = j; k < 3; ++k) {
                const double value = scale * p[j] * p[k] + scale * q[j] * q[k];
                if (!std::isfinite(value))
                    return false;
                if (!initialized)
                    m[j][k] = m[k][j] = value;
                else if (std::abs(value - m[j][k]) > 1e-12 * std::max(1., std::abs(value)))
                    return false;
            }
        }
        initialized = true;
        return true;
    }
};

double nativePower(double x, int y)
{
    return std::pow(x, static_cast<double>(y));
}

/** Build the solver-side AGE list from a logical view's remapped AGE topology. */
std::vector<femmsolver::CAirGapElement>
buildAirGapElements(const femm::mesh::LogicalMeshView &view)
{
    std::vector<femmsolver::CAirGapElement> ages;
    ages.reserve(view.airGaps().size());
    for (const auto &source : view.airGaps()) {
        if (source.quadraturePoints.size() != source.totalArcElements + 1)
            return {};
        femmsolver::CAirGapElement age;
        age.BdryName = source.boundaryName;
        age.BdryFormat =
            source.periodicity == femm::mesh::SolverMesh::Periodicity::Antiperiodic ? 1 : 0;
        age.InnerAngle = source.innerAngleDegrees;
        age.OuterAngle = source.outerAngleDegrees;
        age.ri = source.innerRadius * 100.0;
        age.ro = source.outerRadius * 100.0;
        age.totalArcLength = source.totalArcLengthDegrees;
        age.agc = CComplex(source.centerX * 100.0, source.centerY * 100.0);
        age.totalArcElements = static_cast<int>(source.totalArcElements);
        age.InnerShift = source.innerShift;
        age.OuterShift = source.outerShift;
        for (const auto &sourcePoint : source.quadraturePoints) {
            femm::CQuadPoint point;
            point.n0 = static_cast<int>(sourcePoint.nodes[0]);
            point.n1 = static_cast<int>(sourcePoint.nodes[1]);
            point.n2 = static_cast<int>(sourcePoint.nodes[2]);
            point.n3 = static_cast<int>(sourcePoint.nodes[3]);
            point.w0 = sourcePoint.weights[0];
            point.w1 = sourcePoint.weights[1];
            point.w2 = sourcePoint.weights[2];
            point.w3 = sourcePoint.weights[3];
            age.quadNode.push_back(point);
        }
        for (const auto &ringPoint : source.innerRing) {
            femm::CQuadPoint point;
            point.n0 = static_cast<int>(ringPoint.node);
            point.w0 = ringPoint.elementPosition;
            point.w1 = ringPoint.weight;
            age.innerRingTopology.push_back(point);
        }
        for (const auto &ringPoint : source.outerRing) {
            femm::CQuadPoint point;
            point.n0 = static_cast<int>(ringPoint.node);
            point.w0 = ringPoint.elementPosition;
            point.w1 = ringPoint.weight;
            age.outerRingTopology.push_back(point);
        }
        for (auto index : source.nodeIndices)
            age.nodeNums.push_back(static_cast<int>(index));
        ages.push_back(std::move(age));
    }
    return ages;
}

// Reposition the transient quadrature without touching the logical mesh.
void applyAirGapPositions(
    std::vector<femmsolver::CAirGapElement> &ages,
    const std::map<std::string, std::pair<double, double>> &positions)
{
    for (auto &age : ages) {
        const auto requested = positions.find(age.BdryName);
        if (requested != positions.end())
            age.positionRings(requested->second.first, requested->second.second);
    }
}

// At the assembly iterate u, the Newton system is J(u) x = J(u) u - F(u).
// Evaluating J(u) u - rhs after constraints therefore measures F(u), including
// current sources, periodic constraints and the AGE at its current position.
double relativeEquationResidual(femm::LinearSystemBackend<double> &system,
                                std::vector<double> &correctionRhs,
                                femm::NativeRetainedResult *recovery = nullptr)
{
    const auto &u = system.solution();
    const auto &rhs = system.rhs();
    correctionRhs.assign(rhs.begin(), rhs.end());
    system.for_each_matrix_entry([&](int row, int col, double value) {
        correctionRhs[row] -= value * u[col];
        if (row != col)
            correctionRhs[col] -= value * u[row];
    });
    double residual2 = 0., rhs2 = 0.;
    for (std::size_t i = 0; i < correctionRhs.size(); ++i) {
        residual2 += correctionRhs[i] * correctionRhs[i];
        rhs2 += rhs[i] * rhs[i];
    }
    if (!std::isfinite(residual2) || !std::isfinite(rhs2))
        return std::numeric_limits<double>::infinity();
    const auto scale = rhs2 > 0. ? std::sqrt(rhs2) : 1.;
    if (recovery) {
        // Use the same scale for private rows, even for unloaded interiors.
        for (int row : recovery->fullRows)
            correctionRhs[row] = 0.;
        double private2 = 0.;
        for (double value : correctionRhs)
            private2 += value * value;
        recovery->interiorResidual = std::sqrt(private2) / scale;
    }
    return std::sqrt(residual2) / scale;
}

// Maximum component discrepancy in internal units, scaled as in L5.
double checkNewtonSolution(const femm::LinearSystemBackend<double> &field,
                           const std::vector<double> &reference)
{
    double worst = 0.;
    for (std::size_t i = 0; i < reference.size(); ++i) {
        const double error = std::abs(field.solution()[i] - reference[i]) / (1. + std::abs(reference[i]));
        if (!(error <= 1.e-7)) {
            std::ostringstream message;
            message << "Newton step differs from ordinary solution at row " << i
                    << ", scaled error " << error << ", reference " << reference[i];
            throw std::runtime_error(message.str());
        }
        worst = std::max(worst, error);
    }
    return worst;
}

} // namespace

std::vector<femmsolver::CAirGapElement>
femm::FSolverAnalysisBackend::nativeOutputAirGaps() const
{
    auto gaps = buildAirGapElements(*m_nativeView);
    if (gaps.size() != m_nativeView->airGaps().size())
        throw std::logic_error("invalid native output air gap");
    applyAirGapPositions(gaps, m_nativeAirGapPositions);
    return gaps;
}

int FSolver::Static2DNative(const femm::mesh::LogicalMeshView &view,
                            const std::vector<std::size_t> &instanceLabelBase,
                            femm::LinearSystemBackend<double> &L,
                            const std::map<std::string, std::pair<double, double>>
                                &airGapPositions,
                            const std::vector<std::size_t> &nodePermutation,
                            femm::NativeStaticSolveReport *diagnostics,
                            bool checkNonlinearResidual, const std::vector<double> *seed,
                            bool cacheIsotropicStiffness, bool batchVolume,
                            const femm::mesh::ElementPartition *partition,
                            const femm::NativeBlockObserver &observe,
                            femm::LinearSystemBackend<double> *retainedBackend,
                            femm::NativeRecovery recovery, femm::NativeBlockCache *blockCache,
                            bool qualifyLinear, const femm::NativeNewtonCondensation *newton,
                            femm::detail::NativePartitionSnapshot *snapshot)
{
    if (snapshot && (!partition || newton))
        throw std::invalid_argument("partition trace requires a linear partition");
    if (newton && (!partition || (!newton->lagged && !newton->createTrace) || retainedBackend || observe ||
                   ((newton->twoWorkers || newton->cholesky) && (newton->hybrid || newton->lagged)) ||
                   (newton->lagged && (newton->symbolic || newton->hybrid)) ||
                   blockCache || (seed && !checkNonlinearResidual) || qualifyLinear ||
                   newton->warmAssemblyLimit < 1 ||
                   newton->warmAssemblyLimit > femm::NativeNewtonCondensation::DefaultWarmLimit ||
                   recovery != femm::NativeRecovery::None))
        throw std::invalid_argument("invalid Newton condensation configuration");
    if (blockCache && recovery != femm::NativeRecovery::KeepFactors && recovery != femm::NativeRecovery::Implicit)
        throw std::invalid_argument("operator reuse requires kept factors");
    const bool recover = recovery != femm::NativeRecovery::None;
    if (recover && !retainedBackend)
        throw std::invalid_argument("recovery requires a retained backend");
    femm::NativeStaticSolveReport localReport;
    auto &report = diagnostics ? *diagnostics : localReport;
    report = {};
    report.status = NativeStatus::SetupFailure;
    if ((observe || retainedBackend) && !partition)
        throw std::invalid_argument("local diagnostics require a partition");
    if (ProblemType != femm::PLANAR)
        return 0;
    if (Frequency != 0)
        return 0;
    if (!previousSolutionFile.empty())
        return 0;

    const std::size_t elementCount = view.elementCount();
    const std::size_t nodeCount = view.nodeCount();
    if (NumNodes != static_cast<int>(nodeCount) || NumEls != static_cast<int>(elementCount))
        return 0;

    // Optional Cuthill-McKee permutation: nodePermutation[old] is the new
    // degree-of-freedom index. An empty permutation keeps global node order.
    const bool permuted = !nodePermutation.empty();
    if (permuted && nodePermutation.size() != nodeCount)
        return 0;
    const auto mapped = [&](std::size_t index) -> int {
        return static_cast<int>(permuted ? nodePermutation[index] : index);
    };

    const double c = PI * 4.e-05;
    const double units[] = {2.54, 0.1, 1., 100., 0.00254, 1.e-04};

    int defaultLabel = -1;
    for (int i = 0; i < NumBlockLabels; ++i) {
        GetFillFactor(i);
        if (labellist[i].IsDefault)
            defaultLabel = i;
    }

    // Deque growth keeps pointers stable as later local elements are visited.
    // Reflected triangles have their final two basis functions exchanged.
    using TemplateFrame = std::pair<std::size_t, bool>;
    std::map<TemplateFrame, std::deque<IsotropicStiffness>> byTemplate;
    std::vector<IsotropicStiffness *> stiffness(cacheIsotropicStiffness ? elementCount : 0);
    std::size_t eligible = 0;

    // Series circuits have already been split by signed turns. Index by the
    // resolved circuit, never the original circuit name. Functional directions
    // still use each element's independently evaluated angle.
    struct Batch {
        std::vector<ElementContribution> linear;
        std::vector<std::size_t> elements;
        double density = 0.;
        double cosine = 0., sine = 0.;
        bool functional = false;
    };
    using BatchKey = std::tuple<std::size_t, int, int, int, double>;
    std::map<BatchKey, std::size_t> batchIndex;
    std::vector<Batch> batches;

    // Resolve the solver label, block property, and side markers of every
    // logical element once. Side markers use the same encoding as LoadMesh.
    std::vector<int> elementLabel(elementCount, -1);
    std::vector<int> elementBlock(elementCount, -1);
    std::vector<std::array<int, 3>> elementSides(elementCount);
    bool nonlinear = false;
    bool isotropicNonlinear = true;
    for (std::size_t e = 0; e < elementCount; ++e) {
        const femm::mesh::ElementProvenance provenance = view.elementProvenance(e);
        const std::int32_t attribute = view.elementRegionAttribute(e);
        int label = attribute - 1;
        if (attribute > 0 && provenance.instanceIndex + 1 < instanceLabelBase.size())
            label = static_cast<int>(instanceLabelBase[provenance.instanceIndex] + attribute) - 1;
        if (label < 0)
            label = defaultLabel;
        if (label < 0 || label >= NumBlockLabels)
            return 0;
        elementLabel[e] = label;
        elementBlock[e] = labellist[label].BlockType;
        if (elementBlock[e] < 0 || elementBlock[e] >= NumBlockProps)
            return 0;

        const auto &material = blockproplist[elementBlock[e]];
        if (batchVolume) {
            const auto &region = labellist[label];
            const bool functional = !region.MagDirFctn.empty();
            const double angle = functional || material.H_c == 0. ? 0. : region.MagDir;
            if (!std::isfinite(angle))
                return 0;
            const BatchKey key{provenance.templateIndex, elementBlock[e], region.InCircuit,
                               functional ? label : -1, angle};
            const auto entry = batchIndex.emplace(key, batches.size());
            if (entry.second) {
                batches.emplace_back();
                auto &batch = batches.back();
                batch.functional = functional;
                batch.cosine = std::cos(angle * PI / 180.);
                batch.sine = std::sin(angle * PI / 180.);
            }
            batches[entry.first->second].elements.push_back(e);
        }
        if (cacheIsotropicStiffness && material.LamType == 0 && material.mu_x == material.mu_y) {
            auto &entries = byTemplate[{provenance.templateIndex,
                                        view.instanceReflected(provenance.instanceIndex)}];
            if (entries.size() <= provenance.localElement)
                entries.resize(provenance.localElement + 1);
            stiffness[e] = &entries[provenance.localElement];
            ++eligible;
        }
        if (material.BHpoints > 0) {
            nonlinear = true;
            if (checkNonlinearResidual || newton) {
                isotropicNonlinear &= material.LamType == 0 && material.LamFill == 1. &&
                                      material.mu_x == material.mu_y;
            }
        }
        const auto markers = view.elementEdgeMarkers(e);
        for (std::size_t j = 0; j < 3; ++j) {
            const int side = markers[j] < 0 ? -(markers[j] + 2) : -1;
            elementSides[e][j] = (side >= 0 && side < NumLineProps) ? side : -1;
        }
    }

    if (qualifyLinear && (nonlinear || PrevType != 0 || (partition && !recover)))
        throw std::invalid_argument("linear qualification requires a linear full or recovered solve");
    if (partition && nonlinear && !newton)
        throw std::invalid_argument("partition verification requires linear materials");

    std::vector<std::size_t> newtonOwners;
    std::unique_ptr<femm::NativeLaggedNewton> lagged;
    femm::NativeBlockCache hybridBlocks; // never survives this attempt
    if (newton) {
        if (!nonlinear || !isotropicNonlinear || PrevType != 0)
            throw std::invalid_argument("Newton condensation requires checked isotropic B-H materials");
        const femm::NativeDofPartition dofs(view, *partition, nodeproplist, lineproplist);
        newtonOwners.resize(nodeCount);
        for (std::size_t i = 0; i < nodeCount; ++i)
            newtonOwners.at(mapped(i)) = dofs.owner(i);
        constexpr auto global = femm::mesh::ElementPartition::Global;
        for (const auto &range : partition->ranges()) {
            if (range.owner == global) {
                report.globalElements += range.end - range.first;
                continue;
            }
            if (!newton->hybrid)
                continue;
            // Use resolved occurrence materials, including overrides. Even
            // the cold linearised step must leave all B-H corners global.
            for (auto e = range.first; e < range.end; ++e) {
                if (!blockproplist[elementBlock[e]].BHpoints)
                    continue;
                ++report.globalElements;
                for (auto node : view.elementNodes(e))
                    newtonOwners.at(mapped(node)) = global;
            }
        }
        report.localElements = elementCount - report.globalElements;
        report.retainedDofs = std::count(newtonOwners.begin(), newtonOwners.end(), global);
        if (report.retainedDofs == nodeCount || !report.retainedDofs)
            throw std::invalid_argument("Newton condensation needs private and retained rows");
    }

    // Element coordinates and permuted connectivity are computed once and
    // reused across Newton iterations instead of re-querying the view.
    std::vector<std::array<double, 3>> elementX(elementCount);
    std::vector<std::array<double, 3>> elementY(elementCount);
    std::vector<std::array<int, 3>> elementNodes(elementCount);
    std::vector<double> canonicalX, canonicalY;
    view.allNodeCoordinates(canonicalX, canonicalY);
    // Match materialization's first welded-node representative exactly.
    // Using each instance's independently transformed seam coordinates can
    // perturb the stiffness of very small elements despite identical topology.
    // Cache these shared coordinates once, not once per element/Newton step.
    for (std::size_t e = 0; e < elementCount; ++e) {
        const auto nodes = view.elementNodes(e);
        for (int k = 0; k < 3; ++k) {
            elementX[e][k] = canonicalX[nodes[k]] * 100.0;
            elementY[e][k] = canonicalY[nodes[k]] * 100.0;
            elementNodes[e][k] = mapped(nodes[k]);
        }
    }

    // Circuit preprocessing: derive Case/J/dV from the prescribed currents.
    std::vector<double> circuitInt1(NumCircProps, 0.0);
    std::vector<double> circuitInt2(NumCircProps, 0.0);
    std::vector<double> circuitInt3(NumCircProps, 0.0);
    for (std::size_t e = 0; e < elementCount; ++e) {
        const int label = elementLabel[e];
        if (label < 0 || labellist[label].InCircuit < 0)
            continue;
        const double *x = elementX[e].data();
        const double *y = elementY[e].data();
        const double p0 = y[1] - y[2];
        const double p1 = y[2] - y[0];
        const double q0 = x[2] - x[1];
        const double q1 = x[0] - x[2];
        const double area = (p0 * q1 - p1 * q0) / 2.0;
        double cduct = blockproplist[elementBlock[e]].Cduct;
        if (labellist[label].bIsWound)
            cduct = 0;
        const int circuit = labellist[label].InCircuit;
        circuitInt1[circuit] += area;
        circuitInt2[circuit] += area * cduct;
        circuitInt3[circuit] += blockproplist[elementBlock[e]].J.re * area * 100.;
    }
    for (int i = 0; i < NumCircProps; ++i) {
        if (circproplist[i].CircType == 0) {
            if (circuitInt2[i] == 0) {
                circproplist[i].Case = 1;
                circproplist[i].J = circuitInt1[i] == 0.
                    ? 0.
                    : 0.01 * (circproplist[i].Amps.re - circuitInt3[i]) / circuitInt1[i];
            } else {
                circproplist[i].Case = 0;
                circproplist[i].dV =
                    -0.01 * (circproplist[i].Amps.re - circuitInt3[i]) / circuitInt2[i];
            }
        } else {
            circproplist[i].Case = 0;
            circproplist[i].dV = circproplist[i].dVolts.re;
        }
    }

    const auto currentDensity = [&](int label, int block) {
        double t = 0.;
        const int circuit = labellist[label].InCircuit;
        if (circuit >= 0) {
            if (circproplist[circuit].Case == 1)
                t = circproplist[circuit].J.Re();
            if (circproplist[circuit].Case == 0)
                t = -circproplist[circuit].dV.Re() * blockproplist[block].Cduct;
        }
        return blockproplist[block].J.re + t;
    };
    report.volumeBatches = batches.size();
    for (auto &batch : batches) {
        const auto e = batch.elements.front();
        // A linear batch in a mixed model has a fixed local matrix and load
        // throughout Newton iteration. Only retain these for this attempt.
        if (nonlinear && blockproplist[elementBlock[e]].BHpoints == 0)
            batch.linear.resize(batch.elements.size());
        batch.density = currentDensity(elementLabel[e], elementBlock[e]);
    }

    // Magnetisation direction per element. A functional direction is evaluated
    // once from the element centroid; it depends only on position, so this is
    // equivalent to Static2D's per-iteration evaluation.
    std::vector<double> elementMagDir(elementCount, 0.0);
    for (std::size_t e = 0; e < elementCount; ++e) {
        const int label = elementLabel[e];
        double direction = labellist[label].MagDir;
        const std::string &function = labellist[label].MagDirFctn;
        if (!function.empty()) {
            CComplex centroid = 0;
            for (int j = 0; j < 3; ++j)
                centroid += CComplex(elementX[e][j], elementY[e][j]);
            centroid = centroid / units[LengthUnits] / 3.;
            centroid = labellist[label].expressionPoint(centroid, femm::LengthConvMeters[LengthUnits]);
            char magbuff[4096];
            SNPRINTF(magbuff, sizeof magbuff,
                     "x=%.17g\ny=%.17g\nr=x\nz=y\ntheta=%.17g\nR=%.17g\nreturn %s",
                     centroid.re, centroid.im, arg(centroid) * 180 / PI, abs(centroid),
                     function.c_str());
            std::string source = magbuff;
            lua_State *lua = theLua->getLuaState();
            const int top1 = lua_gettop(lua);
            const int error =
                theLua->doString(source, femm::LuaInstance::LuaStackMode::Unsafe);
            if (error != 0)
                return 0;
            if (lua_gettop(lua) != top1) {
                source = lua_tostring(lua, -1);
                if (source.empty())
                    return 0;
                direction = Re(lua_tonumber(lua, -1));
                lua_pop(lua, 1);
            }
        }
        elementMagDir[e] = direction;
    }

    // Air-gap element contributions. Positions are applied to the quadrature
    // nodes without rebuilding the stored coupling topology.
    std::vector<femmsolver::CAirGapElement> ages = buildAirGapElements(view);
    if (ages.size() != view.airGaps().size())
        return 0;
    applyAirGapPositions(ages, airGapPositions);

    // One attempt-local state per logical (occurrence, local element).
    // H1 can share geometry and H2 can reorder evaluation. Neither owns
    // the B-H response, even for identical materials and rigid placements.
    struct ConstitutiveState {
        double mu1 = 1., mu2 = 1., v12 = 0.;
    };
    std::vector<ConstitutiveState> constitutive(elementCount);
    std::vector<double> vOld(nodeCount, 0.0);

    const bool verifyResidual = (checkNonlinearResidual || newton) && PrevType == 0 &&
                                nonlinear && isotropicNonlinear;
    const bool seeded = verifyResidual && seed && seed->size() == nodeCount;
    // Linear qualification uses the existing seed lifetime, but never
    // enters nonlinear tangent evaluation or the nonlinear stopping test.
    const bool linearSeed = qualifyLinear && checkNonlinearResidual && seed && seed->size() == nodeCount;
    report.seedUsed = seeded || linearSeed;
    if (report.seedUsed) {
        if (!std::all_of(seed->begin(), seed->end(), [](double x) { return std::isfinite(x); })) {
            report.status = NativeStatus::NonFinite;
            return 0;
        }
        std::copy(seed->begin(), seed->end(), L.solution().begin());
    }
    // Bound the warm attempt so a stalled Newton iteration can restart cold.
    const int warmAssemblyLimit = newton ? newton->warmAssemblyLimit
                                         : femm::NativeNewtonCondensation::DefaultWarmLimit;
    constexpr int coldAssemblyLimit = 100;
    const int assemblyLimit = seeded ? warmAssemblyLimit : coldAssemblyLimit;

    bool linearFlag = true;
    int iteration = 0;
    double relax = Relax;
    double residual = 0.0;
    double lastResidual = 0.0;
    bool smallUpdate = false;
    bool lastStepWasCorrection = false;
    std::vector<double> correctionRhs;
    std::vector<std::pair<int, double>> segmentValues;

    using Timer = std::chrono::steady_clock;
    const auto nonlinearStart = Timer::now();
    do {
        if (verifyResidual && iteration == assemblyLimit) {
            report.status = NativeStatus::IterationLimit;
            return 0;
        }
        const auto assemblyStart = Timer::now();
        if (iteration > 0)
            L.wipe();

        // A separate diagnostic system leaves the full control and its
        // externally visible ordering, field and post-processing untouched.
        std::unique_ptr<LocalAssembly> blocks;
        std::unique_ptr<femm::NativeRetainedSystem> retained;
        if (partition && !newton) {
            blocks = std::make_unique<LocalAssembly>(view, *partition, nodeproplist, lineproplist,
                                                     report, snapshot != nullptr);
            if (retainedBackend)
                retained = std::make_unique<femm::NativeRetainedSystem>(
                    nodeCount, blocks->retainedRows(mapped), recovery, blockCache);
        }

        const auto gapStart = Timer::now();
        // Air-gap element contributions.
        for (std::size_t i = 0; i < ages.size(); ++i) {
            double MG[10][10];
            const double dt = (PI / 180.) *
                              (ages[i].totalArcLength / ages[i].totalArcElements);
            const double K = 2. * (ages[i].ro - ages[i].ri) /
                             (dt * (ages[i].ro + ages[i].ri));
            const double Ki = 1. / K;
            double ci = ages[i].InnerShift;
            double co = ages[i].OuterShift;
            if (ci > co) {
                ci = ci - co;
                co = 0;
            } else {
                ci = 1 - co + ci;
                co = 1;
            }

            MG[0][0] = (5 * nativePower(-1 + ci, 2) * nativePower(ci, 4) * (K + Ki)) / 48.;
            MG[0][1] = -((-1 + ci) * nativePower(ci, 3) *
                         (5 * (-1 + ci * (-5 + 4 * ci)) * K +
                          (-5 + ci * (-19 + 14 * ci)) * Ki)) / 48.;
            MG[0][2] = ((-1 + ci) * nativePower(ci, 2) *
                        (5 * (2 + ci * (-1 - 9 * ci + 6 * nativePower(ci, 2))) * K +
                         (10 + ci * (1 + 3 * ci * (-7 + 4 * ci))) * Ki)) / 48.;
            MG[0][3] = -(nativePower(-1 + ci, 2) * nativePower(ci, 2) *
                         (5 * (-2 + ci * (-3 + 4 * ci)) * K +
                          (2 + ci * (-3 + 2 * ci)) * Ki)) / 48.;
            MG[0][4] = (nativePower(-1 + ci, 3) * nativePower(ci, 3) * (5 * K - Ki)) / 48.;
            MG[0][5] = ((-1 + ci) * nativePower(ci, 2) * (-1 + co) * nativePower(co, 2) *
                        (K - 5 * Ki)) / 48.;
            MG[0][6] = -((-1 + ci) * nativePower(ci, 2) * co *
                         ((-1 + co * (-5 + 4 * co)) * K +
                          (5 + (19 - 14 * co) * co) * Ki)) / 48.;
            MG[0][7] = ((-1 + ci) * nativePower(ci, 2) *
                        ((2 + co * (-1 - 9 * co + 6 * nativePower(co, 2))) * K -
                         (10 + co * (1 + 3 * co * (-7 + 4 * co))) * Ki)) / 48.;
            MG[0][8] = -((-1 + ci) * nativePower(ci, 2) * (-1 + co) *
                         ((-2 + co * (-3 + 4 * co)) * K +
                          (-2 + (3 - 2 * co) * co) * Ki)) / 48.;
            MG[0][9] = ((-1 + ci) * nativePower(ci, 2) * nativePower(-1 + co, 2) * co *
                        (K + Ki)) / 48.;
            MG[1][1] = (nativePower(ci, 2) *
                        (5 * nativePower(1 + (5 - 4 * ci) * ci, 2) * K +
                         (5 + ci * (38 + ci * (49 + 4 * ci * (-29 + 11 * ci)))) * Ki)) / 48.;
            MG[1][2] = (-5 * ci * (-1 + 2 * ci) * (-2 + 3 * (-1 + ci) * ci) *
                            (-1 + ci * (-5 + 4 * ci)) * K +
                        ci * (10 + ci * (39 - ci * (50 + ci * (85 + 6 * ci * (-23 + 8 * ci))))) *
                            Ki) / 48.;
            MG[1][3] = ((-1 + ci) * ci *
                        (5 * (2 + ci * (13 + ci * (3 + 16 * (-2 + ci) * ci))) * K +
                         (-2 + 5 * ci * (1 + ci * (3 + 4 * (-2 + ci) * ci))) * Ki)) / 48.;
            MG[1][4] = -(nativePower(-1 + ci, 2) * nativePower(ci, 2) *
                         (5 * (-1 + ci * (-5 + 4 * ci)) * K + Ki + ci * (-1 + 2 * ci) * Ki)) / 48.;
            MG[1][5] = -(ci * (-1 + co) * nativePower(co, 2) *
                         ((-1 + ci * (-5 + 4 * ci)) * K + (5 + (19 - 14 * ci) * ci) * Ki)) / 48.;
            MG[1][6] = (ci * co *
                        ((-1 + ci * (-5 + 4 * ci)) * (-1 + co * (-5 + 4 * co)) * K +
                         (-5 + ci * (-19 + 14 * ci) - 19 * co + ci * (-77 + 58 * ci) * co +
                          2 * (7 + (29 - 22 * ci) * ci) * nativePower(co, 2)) *
                             Ki)) / 48.;
            MG[1][7] = (-(ci * (-1 + ci * (-5 + 4 * ci)) *
                          (2 + co * (-1 - 9 * co + 6 * nativePower(co, 2))) * K) +
                        ci * (-10 + co * (-1 + 3 * (7 - 4 * co) * co) +
                              ci * (-38 + co + 99 * nativePower(co, 2) -
                                    60 * nativePower(co, 3)) +
                              nativePower(ci, 2) *
                                  (28 + 2 * co * (-1 + 3 * co * (-13 + 8 * co)))) *
                            Ki) / 48.;
            MG[1][8] = (ci * (-1 + co) *
                        ((-1 + ci * (-5 + 4 * ci)) * (-2 + co * (-3 + 4 * co)) * K +
                         (2 + co * (-3 + 2 * co) +
                          nativePower(ci, 2) * (4 + 2 * (9 - 10 * co) * co) +
                          ci * (-2 + co * (-21 + 22 * co))) *
                             Ki)) / 48.;
            MG[1][9] = -(ci * nativePower(-1 + co, 2) * co *
                         ((-1 + ci * (-5 + 4 * ci)) * K +
                          (-1 + ci - 2 * nativePower(ci, 2)) * Ki)) / 48.;
            MG[2][2] = (5 * nativePower(-2 + ci + 9 * nativePower(ci, 2) - 6 * nativePower(ci, 3), 2) * K +
                        (20 + (-1 + ci) * ci *
                                  (-4 + 3 * (-1 + ci) * ci * (-25 + 24 * (-1 + ci) * ci))) *
                            Ki) / 48.;
            MG[2][3] = (-5 * (4 + nativePower(ci, 2) *
                                      (-33 + ci * (18 + ci * (65 + 6 * ci * (-13 + 4 * ci))))) *
                            K +
                        (4 + nativePower(ci, 2) *
                                 (39 - ci * (30 + ci * (115 + 6 * ci * (-25 + 8 * ci))))) *
                            Ki) / 48.;
            MG[2][4] = (nativePower(-1 + ci, 2) * ci *
                        (5 * (2 + ci * (-1 - 9 * ci + 6 * nativePower(ci, 2))) * K +
                         (-2 + ci * (-5 + 3 * ci * (-5 + 4 * ci))) * Ki)) / 48.;
            MG[2][5] = ((-1 + co) * nativePower(co, 2) *
                        ((2 + ci * (-1 - 9 * ci + 6 * nativePower(ci, 2))) * K -
                         (10 + ci * (1 + 3 * ci * (-7 + 4 * ci))) * Ki)) / 48.;
            MG[2][6] = (-((2 + ci * (-1 - 9 * ci + 6 * nativePower(ci, 2))) * co *
                          (-1 + co * (-5 + 4 * co)) * K) +
                        co * (-10 - 38 * co + 28 * nativePower(co, 2) +
                              nativePower(ci, 2) * (21 + 99 * co - 78 * nativePower(co, 2)) +
                              ci * (-1 + co - 2 * nativePower(co, 2)) +
                              12 * nativePower(ci, 3) * (-1 + co * (-5 + 4 * co))) *
                            Ki) / 48.;
            MG[2][7] = ((2 + ci * (-1 - 9 * ci + 6 * nativePower(ci, 2))) *
                            (2 + co * (-1 - 9 * co + 6 * nativePower(co, 2))) * K -
                        (2 * (10 + co) + 6 * nativePower(co, 2) * (-7 + 4 * co) +
                         3 * nativePower(ci, 2) * (-14 + co * (5 + (55 - 36 * co) * co)) +
                         ci * (2 + co * (5 + 3 * (5 - 4 * co) * co)) +
                         12 * nativePower(ci, 3) *
                             (2 + co * (-1 - 9 * co + 6 * nativePower(co, 2)))) *
                            Ki) / 48.;
            MG[2][8] = (-((2 + ci * (-1 - 9 * ci + 6 * nativePower(ci, 2))) *
                          (2 + co - 7 * nativePower(co, 2) + 4 * nativePower(co, 3)) * K) +
                        (-1 + co) *
                            (4 + 2 * ci * (5 + 3 * (5 - 4 * ci) * ci) +
                             3 * (-2 + ci * (3 + (17 - 12 * ci) * ci)) * co +
                             2 * (2 + ci * (-7 + 3 * ci * (-11 + 8 * ci))) *
                                 nativePower(co, 2)) *
                            Ki) / 48.;
            MG[2][9] = (nativePower(-1 + co, 2) * co *
                        ((2 + ci * (-1 - 9 * ci + 6 * nativePower(ci, 2))) * K +
                         (2 + ci * (5 + 3 * (5 - 4 * ci) * ci)) * Ki)) / 48.;
            MG[3][3] = (nativePower(-1 + ci, 2) *
                        (5 * nativePower(2 + (3 - 4 * ci) * ci, 2) * K +
                         (20 + ci * (36 + ci * (-35 - 60 * ci + 44 * nativePower(ci, 2)))) *
                             Ki)) / 48.;
            MG[3][4] = -(nativePower(-1 + ci, 3) * ci *
                         (5 * (-2 + ci * (-3 + 4 * ci)) * K +
                          (-10 + ci * (-9 + 14 * ci)) * Ki)) / 48.;
            MG[3][5] = -((-1 + ci) * (-1 + co) * nativePower(co, 2) *
                         ((-2 + ci * (-3 + 4 * ci)) * K +
                          (-2 + (3 - 2 * ci) * ci) * Ki)) / 48.;
            MG[3][6] = ((-1 + ci) * co *
                        ((-2 + ci * (-3 + 4 * ci)) * (-1 + co * (-5 + 4 * co)) * K +
                         (2 + ci * (-3 + 2 * ci) - 2 * co + ci * (-21 + 22 * ci) * co +
                          2 * (2 + (9 - 10 * ci) * ci) * nativePower(co, 2)) *
                             Ki)) / 48.;
            MG[3][7] = (-((2 + ci - 7 * nativePower(ci, 2) + 4 * nativePower(ci, 3)) *
                          (2 + co * (-1 - 9 * co + 6 * nativePower(co, 2))) * K) +
                        (-1 + ci) *
                            (4 + 2 * co * (5 + 3 * (5 - 4 * co) * co) +
                             ci * (-6 + 3 * co * (3 + (17 - 12 * co) * co)) +
                             2 * nativePower(ci, 2) *
                                 (2 + co * (-7 + 3 * co * (-11 + 8 * co)))) *
                            Ki) / 48.;
            MG[3][8] = ((-1 + ci) * (-1 + co) *
                        ((-2 + ci * (-3 + 4 * ci)) * (-2 + co * (-3 + 4 * co)) * K +
                         (-20 + 3 * ci * (1 + 2 * co) * (-6 + 5 * co) + 2 * co * (-9 + 14 * co) +
                          nativePower(ci, 2) * (28 + 30 * co - 44 * nativePower(co, 2))) *
                             Ki)) / 48.;
            MG[3][9] = -((-1 + ci) * nativePower(-1 + co, 2) * co *
                         ((-2 + ci * (-3 + 4 * ci)) * K + (10 + (9 - 14 * ci) * ci) * Ki)) / 48.;
            MG[4][4] = (5 * nativePower(-1 + ci, 4) * nativePower(ci, 2) * (K + Ki)) / 48.;
            MG[4][5] = (nativePower(-1 + ci, 2) * ci * (-1 + co) * nativePower(co, 2) *
                        (K + Ki)) / 48.;
            MG[4][6] = -(nativePower(-1 + ci, 2) * ci * co *
                         ((-1 + co * (-5 + 4 * co)) * K +
                          (-1 + co - 2 * nativePower(co, 2)) * Ki)) / 48.;
            MG[4][7] = (nativePower(-1 + ci, 2) * ci *
                        ((2 + co * (-1 - 9 * co + 6 * nativePower(co, 2))) * K +
                         (2 + co * (5 + 3 * (5 - 4 * co) * co)) * Ki)) / 48.;
            MG[4][8] = -(nativePower(-1 + ci, 2) * ci * (-1 + co) *
                         ((-2 + co * (-3 + 4 * co)) * K +
                          (10 + (9 - 14 * co) * co) * Ki)) / 48.;
            MG[4][9] = (nativePower(-1 + ci, 2) * ci * nativePower(-1 + co, 2) * co *
                        (K - 5 * Ki)) / 48.;
            MG[5][5] = (5 * nativePower(-1 + co, 2) * nativePower(co, 4) * (K + Ki)) / 48.;
            MG[5][6] = -((-1 + co) * nativePower(co, 3) *
                         (5 * (-1 + co * (-5 + 4 * co)) * K +
                          (-5 + co * (-19 + 14 * co)) * Ki)) / 48.;
            MG[5][7] = ((-1 + co) * nativePower(co, 2) *
                        (5 * (2 + co * (-1 - 9 * co + 6 * nativePower(co, 2))) * K +
                         (10 + co * (1 + 3 * co * (-7 + 4 * co))) * Ki)) / 48.;
            MG[5][8] = -(nativePower(-1 + co, 2) * nativePower(co, 2) *
                         (5 * (-2 + co * (-3 + 4 * co)) * K +
                          (2 + co * (-3 + 2 * co)) * Ki)) / 48.;
            MG[5][9] = (nativePower(-1 + co, 3) * nativePower(co, 3) * (5 * K - Ki)) / 48.;
            MG[6][6] = (nativePower(co, 2) *
                        (5 * nativePower(1 + (5 - 4 * co) * co, 2) * K +
                         (5 + co * (38 + co * (49 + 4 * co * (-29 + 11 * co)))) * Ki)) / 48.;
            MG[6][7] = (-5 * co * (-1 + 2 * co) * (-2 + 3 * (-1 + co) * co) *
                            (-1 + co * (-5 + 4 * co)) * K +
                        co * (10 + co * (39 - co * (50 + co * (85 + 6 * co * (-23 + 8 * co))))) *
                            Ki) / 48.;
            MG[6][8] = ((-1 + co) * co *
                        (5 * (2 + co * (13 + co * (3 + 16 * (-2 + co) * co))) * K +
                         (-2 + 5 * co * (1 + co * (3 + 4 * (-2 + co) * co))) * Ki)) / 48.;
            MG[6][9] = -(nativePower(-1 + co, 2) * nativePower(co, 2) *
                         (5 * (-1 + co * (-5 + 4 * co)) * K + Ki + co * (-1 + 2 * co) * Ki)) / 48.;
            MG[7][7] = (5 * nativePower(-2 + co + 9 * nativePower(co, 2) - 6 * nativePower(co, 3), 2) * K +
                        (20 + (-1 + co) * co *
                                  (-4 + 3 * (-1 + co) * co * (-25 + 24 * (-1 + co) * co))) *
                            Ki) / 48.;
            MG[7][8] = (-5 * (4 + nativePower(co, 2) *
                                      (-33 + co * (18 + co * (65 + 6 * co * (-13 + 4 * co))))) *
                            K +
                        (4 + nativePower(co, 2) *
                                 (39 - co * (30 + co * (115 + 6 * co * (-25 + 8 * co))))) *
                            Ki) / 48.;
            MG[7][9] = (nativePower(-1 + co, 2) * co *
                        (5 * (2 + co * (-1 - 9 * co + 6 * nativePower(co, 2))) * K +
                         (-2 + co * (-5 + 3 * co * (-5 + 4 * co))) * Ki)) / 48.;
            MG[8][8] = (nativePower(-1 + co, 2) *
                        (5 * nativePower(2 + (3 - 4 * co) * co, 2) * K +
                         (20 + co * (36 + co * (-35 - 60 * co + 44 * nativePower(co, 2)))) *
                             Ki)) / 48.;
            MG[8][9] = -(nativePower(-1 + co, 3) * co *
                         (5 * (-2 + co * (-3 + 4 * co)) * K +
                          (-10 + co * (-9 + 14 * co)) * Ki)) / 48.;
            MG[9][9] = (5 * nativePower(-1 + co, 4) * nativePower(co, 2) * (K + Ki)) / 48.;

            for (int k = 0; k < ages[i].totalArcElements; ++k) {
                int nn[10];
                double ww[10];
                const int arcElements = ages[i].totalArcElements;
                if ((k - 1) < 0) {
                    nn[0] = ages[i].quadNode[arcElements - 1].n0;
                    ww[0] = ages[i].quadNode[arcElements - 1].w0;
                } else {
                    nn[0] = ages[i].quadNode[k - 1].n0;
                    ww[0] = ages[i].quadNode[k - 1].w0;
                }
                nn[1] = ages[i].quadNode[k].n0;
                nn[2] = ages[i].quadNode[k].n1;
                nn[3] = ages[i].quadNode[k + 1].n1;
                ww[1] = ages[i].quadNode[k].w0;
                ww[2] = ages[i].quadNode[k].w1;
                ww[3] = ages[i].quadNode[k + 1].w1;
                if ((k + 2) > arcElements) {
                    nn[4] = ages[i].quadNode[1].n1;
                    ww[4] = ages[i].quadNode[1].w1;
                } else {
                    nn[4] = ages[i].quadNode[k + 2].n1;
                    ww[4] = ages[i].quadNode[k + 2].w1;
                }
                if ((k - 1) < 0) {
                    nn[5] = ages[i].quadNode[arcElements - 1].n2;
                    ww[5] = ages[i].quadNode[arcElements - 1].w2;
                } else {
                    nn[5] = ages[i].quadNode[k - 1].n2;
                    ww[5] = ages[i].quadNode[k - 1].w2;
                }
                nn[6] = ages[i].quadNode[k].n2;
                nn[7] = ages[i].quadNode[k].n3;
                nn[8] = ages[i].quadNode[k + 1].n3;
                ww[6] = ages[i].quadNode[k].w2;
                ww[7] = ages[i].quadNode[k].w3;
                ww[8] = ages[i].quadNode[k + 1].w3;
                if ((k + 2) > arcElements) {
                    nn[9] = ages[i].quadNode[1].n3;
                    ww[9] = ages[i].quadNode[1].w3;
                } else {
                    nn[9] = ages[i].quadNode[k + 2].n3;
                    ww[9] = ages[i].quadNode[k + 2].w3;
                }
                if ((k == 0) && (ages[i].BdryFormat == 1)) {
                    ww[0] = -ww[0];
                    ww[5] = -ww[5];
                }
                if (((k + 1) == arcElements) && (ages[i].BdryFormat == 1)) {
                    ww[4] = -ww[4];
                    ww[9] = -ww[9];
                }
                for (int ii = 0; ii < 10; ++ii)
                    nn[ii] = mapped(static_cast<std::size_t>(nn[ii]));
                for (int ii = 0; ii < 10; ++ii)
                    for (int jj = ii; jj < 10; ++jj) {
                        const double value = MG[ii][jj] * ww[ii] * ww[jj];
                        L.add_to(value, nn[ii], nn[jj]);
                        if (retained)
                            retained->add(nn[ii], nn[jj], value);
                    }
            }
        }

        // Volume element contributions.
        const auto volumeStart = Timer::now();
        report.airGapAssemblySeconds += std::chrono::duration<double>(volumeStart - gapStart).count();
        const auto iterate = L.solution();
        const auto evaluate = [&](std::size_t e, const Batch *batch) -> ElementContribution {
            const std::array<int, 3> &n = elementNodes[e];
            const double *x = elementX[e].data();
            const double *y = elementY[e].data();
            const int label = elementLabel[e];
            const int block = elementBlock[e];

            double Me[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};
            double be[3] = {0., 0., 0.};
            double Mx[3][3];
            double My[3][3];
            double Mxy[3][3];
            double Mn[3][3] = {{0., 0., 0.}, {0., 0., 0.}, {0., 0., 0.}};

            double p[3];
            double q[3];
            double l[3];
            p[0] = y[1] - y[2];
            p[1] = y[2] - y[0];
            p[2] = y[0] - y[1];
            q[0] = x[2] - x[1];
            q[1] = x[0] - x[2];
            q[2] = x[1] - x[0];
            for (int j = 0, k = 1; j < 3; k++, j++) {
                if (k == 3)
                    k = 0;
                l[j] = std::sqrt(std::pow(x[k] - x[j], 2.) + std::pow(y[k] - y[j], 2.));
            }
            const double a = (p[0] * q[1] - p[1] * q[0]) / 2.;

            auto *cached = cacheIsotropicStiffness ? stiffness[e] : nullptr;
            if (cached && iteration == 0) {
                const bool first = !cached->initialized;
                if (!cached->matches(p, q, a)) {
                    cached = stiffness[e] = nullptr;
                    --eligible;
                } else if (first) {
                    ++report.stiffnessEntries;
                }
            }
            double K;
            if (!cached) {
                K = -1. / (4. * a);
                for (int j = 0; j < 3; ++j)
                    for (int k = j; k < 3; ++k) {
                        Mx[k][j] = Mx[j][k] = K * p[j] * p[k];
                        My[k][j] = My[j][k] = K * q[j] * q[k];
                        Mxy[k][j] = Mxy[j][k] = K * (p[j] * q[k] + p[k] * q[j]);
                    }
            }

            // Derivative boundary conditions.
            for (int j = 0; j < 3; ++j) {
                if (elementSides[e][j] >= 0 &&
                    lineproplist[elementSides[e][j]].BdryFormat == 2) {
                    const double coefficient =
                        -0.0001 * c * lineproplist[elementSides[e][j]].c0.re * l[j] / 6.;
                    const int k = (j + 1 == 3) ? 0 : j + 1;
                    Me[j][j] += coefficient * 2.;
                    Me[k][k] += coefficient * 2.;
                    Me[j][k] += coefficient;
                    Me[k][j] += coefficient;
                    const double source =
                        (lineproplist[elementSides[e][j]].c1.re * l[j] / 2.) * 0.0001;
                    be[j] += source;
                    be[k] += source;
                }
            }

            const double density = batch ? batch->density : currentDensity(label, block);
            for (double &value : be)
                value += -density * a / 3.;

            if (blockproplist[block].H_c != 0.) {
                const double angle = elementMagDir[e] * PI / 180.;
                const bool constant = batch && !batch->functional;
                const double cosine = constant ? batch->cosine : std::cos(angle);
                const double sine = constant ? batch->sine : std::sin(angle);
                for (int j = 0; j < 3; ++j) {
                    const int k = (j + 1) % 3;
                    K = 0.0001 * blockproplist[block].H_c *
                        (cosine * (x[k] - x[j]) + sine * (y[k] - y[j])) / 2.;
                    be[j] += K;
                    be[k] += K;
                }
            }

            auto &state = constitutive[e];
            // Initialise the linear permeabilities for every attempt. With a
            // seed we also evaluate the B-H law and tangent on iteration zero.
            if (iteration == 0) {
                if (blockproplist[block].LamType == 0) {
                    const double t = blockproplist[block].LamFill;
                    state.mu1 = blockproplist[block].mu_x * t + (1. - t);
                    state.mu2 = blockproplist[block].mu_y * t + (1. - t);
                } else if (blockproplist[block].LamType == 1) {
                    const double t = blockproplist[block].LamFill;
                    const double mu = blockproplist[block].mu_x;
                    state.mu1 = mu * t + (1. - t);
                    state.mu2 = mu / (t + mu * (1. - t));
                } else if (blockproplist[block].LamType == 2) {
                    const double t = blockproplist[block].LamFill;
                    const double mu = blockproplist[block].mu_y;
                    state.mu2 = mu * t + (1. - t);
                    state.mu1 = mu / (t + mu * (1. - t));
                } else {
                    state.mu1 = 1.0;
                    state.mu2 = 1.0;
                }
                // B = (dA/dy, -dA/dx), so the mixed derivative has
                // the opposite sign to the off-diagonal reluctivity.
                const auto &tensor = labellist[label].tensor;
                if (tensor.active) {
                    state.mu1 = 1. / tensor.nuXX;
                    state.mu2 = 1. / tensor.nuYY;
                    state.v12 = -tensor.nuXY;
                }
                if (blockproplist[block].BHpoints != 0)
                    linearFlag = false;
            }
            if (iteration > 0 || seeded) {
                double B1 = 0.0;
                double B2 = 0.0;
                double mu = 0.0;
                double dv = 0.0;
                if (blockproplist[block].LamType == 0 &&
                    state.mu1 == state.mu2 && blockproplist[block].BHpoints > 0) {
                    for (int j = 0; j < 3; ++j) {
                        B1 += iterate[n[j]] * q[j];
                        B2 += iterate[n[j]] * p[j];
                    }
                    const double B = c * std::sqrt(B1 * B1 + B2 * B2) / (0.02 * a);
                    report.peakIsotropicB = std::max(report.peakIsotropicB, B);
                    blockproplist[block].GetBHProps(B, mu, dv);
                    mu = 1. / (muo * mu);
                    state.mu1 = mu;
                    state.mu2 = mu;
                    double v[3];
                    for (int j = 0; j < 3; ++j) {
                        v[j] = 0.0;
                        for (int w = 0; w < 3; ++w)
                            v[j] += (cached ? cached->m[j][w] : Mx[j][w] + My[j][w]) *
                                    iterate[n[w]];
                    }
                    const double coefficient = -200. * c * c * c * dv / a;
                    for (int j = 0; j < 3; ++j)
                        for (int w = 0; w < 3; ++w)
                            Mn[j][w] = coefficient * v[j] * v[w];
                }
                if (blockproplist[block].LamType == 1 && blockproplist[block].BHpoints > 0) {
                    const double t = blockproplist[block].LamFill;
                    for (int j = 0; j < 3; ++j) {
                        B1 += iterate[n[j]] * q[j];
                        B2 += iterate[n[j]] * p[j] / t;
                    }
                    const double B = c * std::sqrt(B1 * B1 + B2 * B2) / (0.02 * a);
                    blockproplist[block].GetBHProps(B, mu, dv);
                    mu = 1. / (muo * mu);
                    state.mu1 = mu * t;
                    state.mu2 = mu / (t + mu * (1. - t));
                    double v[3];
                    double u[3];
                    for (int j = 0; j < 3; ++j) {
                        v[j] = 0.0;
                        u[j] = 0.0;
                        for (int w = 0; w < 3; ++w) {
                            v[j] += (My[j][w] / t + Mx[j][w]) * iterate[n[w]];
                            u[j] += (My[j][w] / t + t * Mx[j][w]) * iterate[n[w]];
                        }
                    }
                    const double coefficient = -100. * c * c * c * dv / a;
                    for (int j = 0; j < 3; ++j)
                        for (int w = 0; w < 3; ++w)
                            Mn[j][w] = coefficient * (v[j] * u[w] + v[w] * u[j]);
                }
                if (blockproplist[block].LamType == 2 && blockproplist[block].BHpoints > 0) {
                    const double t = blockproplist[block].LamFill;
                    for (int j = 0; j < 3; ++j) {
                        B1 += (iterate[n[j]] * q[j]) / t;
                        B2 += iterate[n[j]] * p[j];
                    }
                    const double B = c * std::sqrt(B1 * B1 + B2 * B2) / (0.02 * a);
                    blockproplist[block].GetBHProps(B, mu, dv);
                    mu = 1. / (muo * mu);
                    state.mu2 = mu * t;
                    state.mu1 = mu / (t + mu * (1. - t));
                    double v[3];
                    double u[3];
                    for (int j = 0; j < 3; ++j) {
                        v[j] = 0.0;
                        u[j] = 0.0;
                        for (int w = 0; w < 3; ++w) {
                            v[j] += (Mx[j][w] / t + My[j][w]) * iterate[n[w]];
                            u[j] += (Mx[j][w] / t + t * My[j][w]) * iterate[n[w]];
                        }
                    }
                    const double coefficient = -100. * c * c * c * dv / a;
                    for (int j = 0; j < 3; ++j)
                        for (int w = 0; w < 3; ++w)
                            Mn[j][w] = coefficient * (v[j] * u[w] + v[w] * u[j]);
                }
            }

            if (cached) {
                // Only the upper triangle is scattered. Linear elements have
                // no tangent correction, even in a nonlinear model.
                for (int j = 0; j < 3; ++j) {
                    for (int k = j; k < 3; ++k)
                        Me[j][k] += cached->m[j][k] / state.mu1 + Mn[j][k];
                    if (blockproplist[block].BHpoints > 0)
                        for (int k = 0; k < 3; ++k)
                            be[j] += Mn[j][k] * iterate[n[k]];
                }
            } else {
                for (int j = 0; j < 3; ++j)
                    for (int k = 0; k < 3; ++k) {
                        Me[j][k] += Mx[j][k] / state.mu2 + My[j][k] / state.mu1 +
                                    Mxy[j][k] * state.v12 + Mn[j][k];
                        be[j] += Mn[j][k] * iterate[n[k]];
                    }
            }

            ElementContribution local;
            int index = 0;
            for (int j = 0; j < 3; ++j) {
                for (int k = j; k < 3; ++k)
                    local.upper[index++] = -Me[j][k];
                local.rhs[j] = -be[j];
            }
            if (newton && newton->observeTangent && (iteration > 0 || seeded) && blockproplist[block].BHpoints)
                newton->observeTangent({iteration, e, iterate.data(),
                                        nodePermutation, state.mu1, local.upper, local.rhs, seeded});
            return local;
        };

        // One insertion path, including linear elements replayed on later
        // Newton steps. The logical index e remains available for ownership.
        const auto distribute = [&](const auto &scatter) {
            if (batchVolume) {
                for (auto &batch : batches) {
                    for (std::size_t i = 0; i < batch.elements.size(); ++i) {
                        const auto e = batch.elements[i];
                        if (batch.linear.empty()) {
                            scatter(e, evaluate(e, &batch));
                        } else {
                            if (iteration == 0)
                                batch.linear[i] = evaluate(e, &batch);
                            scatter(e, batch.linear[i]);
                        }
                    }
                }
            } else {
                for (std::size_t e = 0; e < elementCount; ++e)
                    scatter(e, evaluate(e, nullptr));
            }
        };
        if (blocks) {
            distribute([&](std::size_t e, const ElementContribution &local) {
                if (!blocks->accumulate(e, local))
                    scatterElement(L, elementNodes[e], local, retained.get());
            });
            blocks->scatter(L, mapped, observe, retained.get());
            if (snapshot) blocks->release(*snapshot);
            blocks.reset();
        } else {
            distribute([&](std::size_t e, const ElementContribution &local) {
                scatterElement(L, elementNodes[e], local);
            });
        }
        const auto prescribedStart = Timer::now();
        report.volumeAssemblySeconds += std::chrono::duration<double>(prescribedStart - volumeStart).count();
        report.stiffnessReuses += eligible - (iteration == 0 ? report.stiffnessEntries : 0);

        const auto recordPrescription = [&](int row, double value) {
            if (snapshot) snapshot->prescribed.emplace_back(row, value);
            ++report.prescribedValues;
            if (retained)
                retained->prescribe(row, value);
        };

        // Point currents and fixed point values.
        for (std::size_t i = 0; i < nodeCount; ++i) {
            const std::int32_t raw = view.nodeBoundaryMarker(static_cast<MeshIndex>(i));
            const int marker = raw > 1 ? raw - 2 : -1;
            if (marker < 0 || marker >= NumPointProps)
                continue;
            const double current = 0.01 * nodeproplist[marker].J.re;
            if (snapshot && current != 0.) snapshot->pointLoads.emplace_back(mapped(i), current);
            L.rhs()[mapped(i)] += current;
            if (retained)
                retained->addLoad(mapped(i), current);
            if (nodeproplist[marker].J.re == 0 && nodeproplist[marker].J.im == 0) {
                const double value = nodeproplist[marker].A.re / c;
                L.set_value(mapped(i), value);
                recordPrescription(mapped(i), value);
            }
        }

        // Only segment values are consecutive. Keep the point operations
        // above interleaved with point currents in their original order.
        segmentValues.clear();
        for (std::size_t e = 0; e < elementCount; ++e) {
            const std::array<int, 3> &nodes = elementNodes[e];
            for (int j = 0; j < 3; ++j) {
                const int side = elementSides[e][j];
                if (side < 0 || lineproplist[side].BdryFormat != 0)
                    continue;
                const int k = (j + 1 == 3) ? 0 : j + 1;
                for (int endpoint = 0; endpoint < 2; ++endpoint) {
                    const int node = nodes[endpoint == 0 ? j : k];
                    const double x = elementX[e][endpoint == 0 ? j : k];
                    const double y = elementY[e][endpoint == 0 ? j : k];
                    double value;
                    if (Coords == 0) {
                        const double scaledX = x / units[LengthUnits];
                        const double scaledY = y / units[LengthUnits];
                        value = lineproplist[side].A0 + scaledX * lineproplist[side].A1 +
                                scaledY * lineproplist[side].A2;
                    } else {
                        const double radius = std::sqrt(x * x + y * y);
                        const double theta =
                            (x == 0 && y == 0) ? 0.0 : std::atan2(y, x) / DEG;
                        value = lineproplist[side].A0 +
                                (radius / units[LengthUnits]) * lineproplist[side].A1 +
                                theta * lineproplist[side].A2;
                    }
                    value *= std::cos(lineproplist[side].phi * DEG);
                    segmentValues.emplace_back(node, value / c);
                    recordPrescription(node, value / c);
                }
            }
        }

        report.segmentValues += segmentValues.size();
        const auto eliminationStart = Timer::now();
        L.set_values(segmentValues);
        const auto periodicStart = Timer::now();
        report.segmentEliminationSeconds += std::chrono::duration<double>(periodicStart - eliminationStart).count();
        report.prescribedSeconds += std::chrono::duration<double>(periodicStart - prescribedStart).count();
        report.periodicPairs += view.periodicConstraints().size();
        // Ordinary periodic and antiperiodic constraints.
        for (const auto &constraint : view.periodicConstraints()) {
            const bool anti = constraint.periodicity == femm::mesh::SolverMesh::Periodicity::Antiperiodic;
            L.constrain_periodic(mapped(constraint.first), mapped(constraint.second), anti);
            if (retained)
                retained->constrain(mapped(constraint.first), mapped(constraint.second), anti);
        }

        const auto assemblyEnd = Timer::now();
        report.periodicSeconds += std::chrono::duration<double>(assemblyEnd - periodicStart).count();
        ++report.assemblies;
        planarStatistics.assemblySeconds += std::chrono::duration<double>(assemblyEnd - assemblyStart).count();
        ++planarStatistics.assemblies;
        if (staticAssemblyObserver)
            staticAssemblyObserver(L);
        if (retained) {
            auto &result = report.retained;
            try {
                result = retained->solve(*retainedBackend, std::min(Precision, L.precision()),
                                         recover ? &L : nullptr, linearSeed ? seed : nullptr);
            } catch (const std::runtime_error &) {
                // Only a seeded attempt may retry. A cold failure propagates.
                if (!linearSeed)
                    throw;
                report.status = NativeStatus::LinearFailure;
                return 0;
            }
            if (recover) {
                // Check the original constrained equations before the common
                // conversion from solver unknowns to physical vector potential.
                const auto start = Timer::now();
                result.fullResidual = relativeEquationResidual(L, correctionRhs, &result);
                result.checkSeconds = std::chrono::duration<double>(Timer::now() - start).count();
                if (!(result.fullResidual <= 1.e-5 && result.interiorResidual <= 1.e-8)) {
                    if (linearSeed) {
                        report.status = NativeStatus::LinearFailure;
                        return 0;
                    }
                    throw std::runtime_error("recovered field residual exceeds tolerance");
                }
                if (qualifyLinear) {
                    report.linearResidual = result.fullResidual;
                    report.linearCheckSeconds = result.checkSeconds;
                }
                retained->commitReuse();
                planarStatistics.assemblySeconds += result.assemblySeconds;
                planarStatistics.linearSeconds += result.solveSeconds + result.recoverySeconds;
                ++planarStatistics.linearSolves;
                planarStatistics.iterations += result.iterations;
                report.linearIterations += result.iterations;
                break;
            }
            retained.reset();
        }

        const bool solveCorrection = verifyResidual && smallUpdate;
        const bool checkingSeed = seeded && iteration == 0;
        if (newton || solveCorrection || lastStepWasCorrection || checkingSeed) {
            const auto residualStart = Timer::now();
            const double norm = relativeEquationResidual(L, correctionRhs);
            report.residualSeconds += std::chrono::duration<double>(Timer::now() - residualStart).count();
            if (iteration == 0)
                report.initialNonlinearResidual = norm;
            if (!std::isfinite(norm)) {
                report.status = NativeStatus::NonFinite;
                return 0;
            }
            if (norm <= Precision && (checkingSeed || lastStepWasCorrection ||
                                      (solveCorrection && norm == 0.))) {
                report.finalNonlinearResidual = norm;
                break;
            }
            if (newton) {
                report.newtonSteps.emplace_back();
                auto &step = report.newtonSteps.back();
                step.correction = solveCorrection;
                step.nonlinearResidual = norm;
            }
        }

        std::copy(L.solution().begin(), L.solution().end(), vOld.begin());
        femm::SolveOptions options;
        options.warm_start = !solveCorrection && (iteration > 0 || report.seedUsed);
        if (solveCorrection) {
            // Finish against the residual itself once the full-field updates
            // are small. A small residual relative to the full Newton RHS can
            // still conceal error in poorly conditioned modes. Solving
            // J(u) du = -F(u) uses the same relative linear tolerance.
            std::copy(correctionRhs.begin(), correctionRhs.end(), L.rhs().begin());
        }
        const auto linearStart = Timer::now();
        femm::SolveReport linear;
        std::vector<double> reference;
        if (newton) {
            // Preconditioned stopping can leave visible errors in weak
            // tangent modes. Tighten the inner solves independently of
            // the nonlinear threshold. Explicit PETSc options still win.
            options.tolerance = std::min({Precision, L.precision(), 1.e-14});
            if (newton->verifySteps) {
                // Independent full solve. Its solution is overwritten by
                // recovery, never used as the guess for the trace solve.
                if (!L.solve(options).converged) {
                    if (!seeded)
                        throw std::runtime_error("Newton full reference solve failed");
                    report.status = NativeStatus::LinearFailure;
                    return 0;
                }
                reference.assign(L.solution().begin(), L.solution().end());
            }
            auto &step = report.newtonSteps.back();
            // Only use the original seed, never the verification solution.
            const auto *guess = checkingSeed && !solveCorrection ? &vOld : nullptr;
            auto trace = newton->lagged ? nullptr : newton->createTrace();
            if (!newton->lagged && !trace)
                throw std::runtime_error("missing Newton trace backend");
            femm::NativeRetainedResult recovered;
            try {
                if (newton->lagged) {
                    if (!lagged) {
                        const auto setup = Timer::now();
                        lagged = std::make_unique<femm::NativeLaggedNewton>(L, newtonOwners);
                        step.preconditionerSetupSeconds = std::chrono::duration<double>(Timer::now() - setup).count();
                        step.laggedBuilds = lagged->domains() + 1; // private factors and trace
                        recovered = lagged->solve(L, options.tolerance, guess);
                    } else {
                        recovered = lagged->solveNext(L, options.tolerance, newtonOwners,
                                                       step.restartedIterations, newton->trialLimit);
                        step.preconditionerSetupSeconds = recovered.implicit.setupSeconds;
                        step.discardedSeconds = recovered.implicit.discardedSeconds;
                        if (step.restartedIterations)
                            step.laggedBuilds = lagged->domains() + 1;
                    }
                    step.fieldSeedUsed = guess != nullptr;
                    step.laggedBytes = lagged->factorBytes();
                    report.domains = lagged->domains();
                    step.applications = recovered.implicit.preconditionerSolves;
                    step.products = recovered.implicit.applications;
                    step.pcgResidual = recovered.residual;
                    step.snapshotSeconds = recovered.implicit.snapshotSeconds;
                } else {
                    // A warm field still seeds Newton. Direct solves need no trace guess.
                    step.traceSeedUsed = guess != nullptr && !newton->cholesky;
                    recovered = femm::NativeRetainedSystem::solveNewtonStep(
                        L, *trace, newtonOwners, options.tolerance, newton->symbolic,
                        newton->hybrid ? &hybridBlocks : nullptr, step.traceSeedUsed ? guess : nullptr,
                        newton->twoWorkers, newton->cholesky, newton->observeSchur);
                }
            } catch (const std::runtime_error &) {
                if (!seeded)
                    throw;
                report.status = NativeStatus::LinearFailure;
                return 0;
            }
            step.iterations = recovered.iterations;
            step.direct = recovered.direct;
            step.factorBuilds = recovered.reuse.factorBuilds;
            step.symbolicBuilds = recovered.reuse.symbolicBuilds;
            step.symbolicHits = recovered.reuse.symbolicHits;
            step.symbolicBytes = recovered.reuse.symbolicBytes;
            step.factorSeconds = recovered.reuse.factorSeconds;
            step.workers = recovered.reuse.workers;
            step.phases = recovered.reuse.phases;
            step.factorHits = recovered.reuse.factorHits;
            step.schurBuilds = recovered.reuse.schurBuilds;
            step.schurHits = recovered.reuse.schurHits;
            step.loadBuilds = recovered.reuse.loadBuilds;
            step.traceEntries = recovered.upperEntries;
            if (!newton->lagged) {
                report.domains = step.factorBuilds + step.factorHits;
                step.traceResidual = recovered.residual;
                step.localSeconds = recovered.schurSeconds;
                step.traceAssemblySeconds = recovered.assemblySeconds;
                step.traceSeconds = recovered.solveSeconds;
                step.recoverySeconds = recovered.recoverySeconds;
            }
            step.fullResidual = relativeEquationResidual(L, correctionRhs, &recovered);
            step.interiorResidual = recovered.interiorResidual;
            if (!(step.fullResidual <= 1.e-5 && step.interiorResidual <= 1.e-8)) {
                if (!seeded)
                    throw std::runtime_error("recovered Newton equation residual exceeds tolerance");
                report.status = NativeStatus::LinearFailure;
                return 0;
            }
            if (newton->verifySteps)
                step.equationError = checkNewtonSolution(L, reference);
            linear.converged = true;
            if (newton->observeTrace && trace) {
                femm::NativeTraceSample sample{iteration, solveCorrection, options.tolerance,
                                               recovered, trace->rhs(), L.solution(), {}};
                sample.upper.reserve(recovered.upperEntries);
                trace->for_each_matrix_entry([&](int row, int column, double value) {
                    sample.upper.push_back({row, column, value});
                });
                newton->observeTrace(sample);
            }
            linear.iterations = step.iterations;
        } else {
            linear = L.solve(options);
        }
        planarStatistics.linearSeconds +=
            std::chrono::duration<double>(Timer::now() - linearStart).count();
        ++planarStatistics.linearSolves;
        planarStatistics.iterations += linear.iterations;
        report.linearIterations += linear.iterations;
        if (!linear.converged) {
            report.status = NativeStatus::LinearFailure;
            return 0;
        }
        if (qualifyLinear) {
            const auto start = Timer::now();
            report.linearResidual = relativeEquationResidual(L, correctionRhs);
            report.linearCheckSeconds = std::chrono::duration<double>(Timer::now() - start).count();
            if (!(report.linearResidual <= 1.e-5)) {
                report.status = NativeStatus::LinearFailure;
                return 0;
            }
        }
        if (solveCorrection)
            for (std::size_t j = 0; j < nodeCount; ++j)
                L.solution()[j] += vOld[j];
        if (verifyResidual &&
            !std::all_of(L.solution().begin(), L.solution().end(),
                         [](double value) { return std::isfinite(value); })) {
            report.status = NativeStatus::NonFinite;
            return 0;
        }

        if (!linearFlag) {
            double change = 0.0;
            double magnitude = 0.0;
            for (std::size_t j = 0; j < nodeCount; ++j) {
                change += (L.solution()[j] - vOld[j]) * (L.solution()[j] - vOld[j]);
                magnitude += L.solution()[j] * L.solution()[j];
            }
            if (magnitude == 0) {
                if (verifyResidual)
                    residual = 0.;
                else
                    linearFlag = true;
            } else {
                lastResidual = residual;
                residual = std::sqrt(change / magnitude);
            }
            if (iteration > 5 && !solveCorrection) {
                if (residual > lastResidual && relax > 0.125)
                    relax /= 2.;
                else
                    relax += 0.1 * (1. - relax);
                if (newton)
                    report.newtonSteps.back().relaxation = relax;
                for (std::size_t j = 0; j < nodeCount; ++j)
                    L.solution()[j] = relax * L.solution()[j] + (1.0 - relax) * vOld[j];
            }
        }

        if (newton && newton->verifySteps) {
            auto &step = report.newtonSteps.back();
            for (std::size_t j = 0; j < nodeCount; ++j) {
                const double change = solveCorrection ? reference[j] : reference[j] - vOld[j];
                reference[j] = vOld[j] + step.relaxation * change;
            }
            step.updateError = checkNewtonSolution(L, reference);
        }
        smallUpdate = residual < 100. * Precision && (iteration > 0 || seeded);
        lastStepWasCorrection = solveCorrection;
        if (smallUpdate && !verifyResidual)
            linearFlag = true;

        ++iteration;
    } while (linearFlag == false);
    planarStatistics.nonlinearSeconds +=
        std::chrono::duration<double>(Timer::now() - nonlinearStart).count();

    for (std::size_t i = 0; i < nodeCount; ++i)
        L.rhs()[i] = L.solution()[i] * c;

    report.status = NativeStatus::Converged;
    return 1;
}
