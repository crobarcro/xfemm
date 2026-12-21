#include "InstancedMesh.h"
#include "InstancedMeshDetail.h"
#include "LogicalMeshView.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <set>
#include <tuple>
#include <utility>

namespace femm {
namespace mesh {
namespace {

constexpr double Pi = 3.141592653589793238462643383279502884;

void addDiagnostic(std::vector<MaterializationDiagnostic> &diagnostics,
                   MaterializationDiagnosticCategory category,
                   std::size_t instanceIndex, std::size_t objectIndex,
                   std::size_t localIndex, std::string message)
{
    diagnostics.push_back(
        {category, instanceIndex, objectIndex, localIndex, std::move(message)});
}

std::pair<MeshIndex, MeshIndex> edgeKey(MeshIndex first, MeshIndex second)
{
    return first < second ? std::make_pair(first, second)
                          : std::make_pair(second, first);
}

double wrapDegrees(double angle)
{
    double wrapped = std::fmod(angle, 360.0);
    if (wrapped < 0.0)
        wrapped += 360.0;
    return wrapped;
}

/** Deterministic union-find used to weld declared seam nodes. */
class UnionFind {
public:
    explicit UnionFind(std::size_t count) : m_parent(count), m_rank(count, 0)
    {
        for (std::size_t i = 0; i < count; ++i)
            m_parent[i] = i;
    }

    std::size_t find(std::size_t value)
    {
        while (m_parent[value] != value) {
            m_parent[value] = m_parent[m_parent[value]];
            value = m_parent[value];
        }
        return value;
    }

    void unite(std::size_t first, std::size_t second)
    {
        first = find(first);
        second = find(second);
        if (first == second)
            return;
        if (m_rank[first] < m_rank[second])
            std::swap(first, second);
        m_parent[second] = first;
        if (m_rank[first] == m_rank[second])
            ++m_rank[first];
    }

private:
    std::vector<std::size_t> m_parent;
    std::vector<std::size_t> m_rank;
};

const TemplateSeam *seamAt(const InstancedMesh &instanced, std::size_t instance,
                           std::size_t seam)
{
    const auto &placed = instanced.instances[instance];
    if (placed.templateIndex >= instanced.templates.size())
        return nullptr;
    const auto &meshTemplate = instanced.templates[placed.templateIndex];
    if (seam >= meshTemplate.seams.size())
        return nullptr;
    return &meshTemplate.seams[seam];
}

/** FNV-1a over a canonical byte encoding of value data only. */
class StableHash {
public:
    void addByte(unsigned char value)
    {
        m_value ^= value;
        m_value *= 1099511628211ull;
    }

    void addUint64(std::uint64_t value)
    {
        for (int i = 0; i < 8; ++i)
            addByte(static_cast<unsigned char>((value >> (8 * i)) & 0xffu));
    }

    void addSize(std::size_t value)
    {
        addUint64(static_cast<std::uint64_t>(value));
    }

    void addDouble(double value)
    {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &value, sizeof(bits));
        addUint64(bits);
    }

    void addString(const std::string &value)
    {
        addSize(value.size());
        for (unsigned char byte : value)
            addByte(byte);
    }

    void addPeriodicity(SolverMesh::Periodicity value)
    {
        addByte(value == SolverMesh::Periodicity::Antiperiodic ? 1u : 0u);
    }

    std::uint64_t value() const { return m_value; }

private:
    std::uint64_t m_value = 1469598103934665603ull;
};

void hashVolume(StableHash &hash, const SolverMesh &mesh, bool coordinates)
{
    hash.addSize(mesh.nodes.size());
    for (const auto &node : mesh.nodes) {
        if (coordinates) {
            hash.addDouble(node.x);
            hash.addDouble(node.y);
        }
        hash.addUint64(static_cast<std::uint64_t>(node.boundaryMarker));
    }
    hash.addSize(mesh.elements.size());
    for (const auto &element : mesh.elements) {
        for (MeshIndex node : element.nodes)
            hash.addSize(node);
        hash.addUint64(static_cast<std::uint64_t>(element.regionAttribute));
    }
    hash.addSize(mesh.edges.size());
    for (const auto &edge : mesh.edges) {
        hash.addSize(edge.first);
        hash.addSize(edge.second);
        hash.addUint64(static_cast<std::uint64_t>(edge.boundaryMarker));
    }
}

void hashInterface(StableHash &hash, const std::vector<SolverMesh::PeriodicConstraint> &constraints,
                   const std::vector<SolverMesh::AirGap> &gaps, bool numeric)
{
    hash.addSize(constraints.size());
    for (const auto &constraint : constraints) {
        hash.addSize(constraint.first);
        hash.addSize(constraint.second);
        hash.addPeriodicity(constraint.periodicity);
    }
    hash.addSize(gaps.size());
    for (const auto &gap : gaps) {
        hash.addString(gap.boundaryName);
        hash.addPeriodicity(gap.periodicity);
        hash.addSize(gap.totalArcElements);
        if (numeric) {
            hash.addDouble(gap.totalArcLengthDegrees);
            hash.addDouble(gap.innerRadius);
            hash.addDouble(gap.outerRadius);
            hash.addDouble(gap.innerAngleDegrees);
            hash.addDouble(gap.outerAngleDegrees);
            hash.addDouble(gap.innerShift);
            hash.addDouble(gap.outerShift);
            hash.addDouble(gap.centerX);
            hash.addDouble(gap.centerY);
        }
        hash.addSize(gap.quadraturePoints.size());
        for (const auto &point : gap.quadraturePoints) {
            for (MeshIndex node : point.nodes)
                hash.addSize(node);
            if (numeric)
                for (double weight : point.weights)
                    hash.addDouble(weight);
        }
        const std::vector<SolverMesh::AirGapRingPoint> *rings[] = {
            &gap.innerRing, &gap.outerRing};
        for (const auto *ring : rings) {
            hash.addSize(ring->size());
            for (const auto &point : *ring) {
                hash.addSize(point.node);
                if (numeric) {
                    hash.addDouble(point.elementPosition);
                    hash.addDouble(point.weight);
                }
            }
        }
        hash.addSize(gap.nodeIndices.size());
        for (MeshIndex node : gap.nodeIndices)
            hash.addSize(node);
    }
}

void hashSolverMesh(StableHash &hash, const SolverMesh &mesh)
{
    hashVolume(hash, mesh, true);
    hashInterface(hash, mesh.periodicConstraints, mesh.airGaps, true);
}

} // namespace

namespace detail {

bool buildWeldPlan(const InstancedMesh &instanced, WeldPlan &plan,
                   std::vector<MaterializationDiagnostic> &diagnostics)
{
    diagnostics = instanced.validate();
    if (!diagnostics.empty())
        return false;

    // Flatten (instance, local node) into one key space for welding.
    plan.instanceBase.assign(instanced.instances.size(), 0);
    std::size_t totalNodes = 0;
    for (std::size_t i = 0; i < instanced.instances.size(); ++i) {
        plan.instanceBase[i] = totalNodes;
        totalNodes +=
            instanced.templates[instanced.instances[i].templateIndex].localMesh.nodes.size();
    }
    plan.totalNodes = totalNodes;
    UnionFind welds(totalNodes);

    // Apply each unique seam connection once. Orientation is symmetric under
    // swapping the two endpoints, so the canonical key ignores declaration order.
    using SeamKey = std::pair<std::pair<std::size_t, std::size_t>,
                              std::pair<std::size_t, std::size_t>>;
    std::map<SeamKey, SeamOrientation> applied;
    for (std::size_t i = 0; i < instanced.instances.size(); ++i) {
        const auto &instance = instanced.instances[i];
        for (const auto &connection : instance.seamConnections) {
            const auto first = std::make_pair(i, connection.seam);
            const auto second =
                std::make_pair(connection.otherInstance, connection.otherSeam);
            const SeamKey key = first <= second ? SeamKey(first, second)
                                                : SeamKey(second, first);
            applied.emplace(key, connection.orientation);
        }
    }
    for (const auto &entry : applied) {
        const std::size_t instanceA = entry.first.first.first;
        const std::size_t seamA = entry.first.first.second;
        const std::size_t instanceB = entry.first.second.first;
        const std::size_t seamB = entry.first.second.second;
        const TemplateSeam &first =
            instanced.templates[instanced.instances[instanceA].templateIndex].seams[seamA];
        const TemplateSeam &second =
            instanced.templates[instanced.instances[instanceB].templateIndex].seams[seamB];
        const bool reverse = entry.second == SeamOrientation::Reverse;
        const std::size_t count = first.orderedNodes.size();
        for (std::size_t i = 0; i < count; ++i) {
            const std::size_t j = reverse ? count - 1 - i : i;
            welds.unite(plan.instanceBase[instanceA] + first.orderedNodes[i],
                        plan.instanceBase[instanceB] + second.orderedNodes[j]);
        }
    }

    // Validate that every declared weld actually places its nodes together.
    for (std::size_t i = 0; i < instanced.instances.size(); ++i) {
        const auto &instance = instanced.instances[i];
        const auto &transform = instance.transform;
        for (const auto &connection : instance.seamConnections) {
            const TemplateSeam &first =
                instanced.templates[instance.templateIndex].seams[connection.seam];
            const TemplateSeam &second =
                instanced.templates[instanced.instances[connection.otherInstance].templateIndex]
                    .seams[connection.otherSeam];
            const bool reverse = connection.orientation == SeamOrientation::Reverse;
            const std::size_t count = first.orderedNodes.size();
            const auto &firstMesh = instanced.templates[instance.templateIndex].localMesh;
            const auto &secondMesh =
                instanced.templates[instanced.instances[connection.otherInstance].templateIndex]
                    .localMesh;
            const auto &secondTransform = instanced.instances[connection.otherInstance].transform;
            for (std::size_t k = 0; k < count; ++k) {
                const std::size_t j = reverse ? count - 1 - k : k;
                const auto &a = firstMesh.nodes[first.orderedNodes[k]];
                const auto &b = secondMesh.nodes[second.orderedNodes[j]];
                double ax, ay, bx, by;
                placedPoint(transform, instanced.displacements, i, a.x, a.y, ax, ay);
                placedPoint(secondTransform, instanced.displacements, connection.otherInstance, b.x, b.y, bx, by);
                if (!std::isfinite(ax) || !std::isfinite(ay) || !std::isfinite(bx) || !std::isfinite(by) ||
                    std::abs(ax - bx) > InstancedMeshWeldToleranceMetres ||
                    std::abs(ay - by) > InstancedMeshWeldToleranceMetres) {
                    addDiagnostic(diagnostics,
                                  MaterializationDiagnosticCategory::SeamCoordinateMismatch,
                                  i, connection.seam, k,
                                  "declared weld nodes do not coincide at instance " + std::to_string(i) +
                                  " seam " + std::to_string(connection.seam) + " point " + std::to_string(k));
                }
            }
        }
    }
    if (!diagnostics.empty())
        return false;

    plan.root.resize(totalNodes);
    for (std::size_t i = 0; i < totalNodes; ++i)
        plan.root[i] = welds.find(i);

    // A seam may carry the point condition on either side. Generic boundary
    // markers 0/1 must not mask it when that side is encountered first.
    plan.pointMarker.assign(totalNodes, 0);
    for (std::size_t i = 0; i < instanced.instances.size(); ++i) {
        const auto &nodes = instanced.templates[instanced.instances[i].templateIndex].localMesh.nodes;
        for (std::size_t n = 0; n < nodes.size(); ++n) {
            const auto marker = nodes[n].boundaryMarker;
            if (marker <= 1) continue;
            auto &resolved = plan.pointMarker[plan.root[plan.instanceBase[i] + n]];
            if (resolved && resolved != marker) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::PointMarkerConflict,
                              i, n, 0, "welded nodes have conflicting point conditions");
                return false;
            }
            resolved = marker;
        }
    }
    return true;
}

bool validCircularStencil(const SolverMesh::AirGap &gap)
{
    const auto n = gap.totalArcElements;
    if (!n || gap.innerRing.size() != n || gap.outerRing.size() != n ||
        gap.quadraturePoints.size() != n + 1 || gap.nodeIndices.size() != 2*n)
        return false;
    std::set<MeshIndex> unique;
    for (std::size_t i = 0; i < n; ++i) {
        for (const auto j : {i, i+n})
            if (!unique.insert(gap.nodeIndices[j]).second)
                return false;
        if (gap.innerRing[i].node != gap.nodeIndices[i] ||
            gap.outerRing[i].node != gap.nodeIndices[i+n])
            return false;
    }
    for (std::size_t i = 0; i <= n; ++i) {
        const auto &q = gap.quadraturePoints[i];
        for (std::size_t k = 0; k < 4; ++k)
            if (q.nodes[k] != gap.nodeIndices[(k/2)*n + (i+n-1+k%2)%n] || q.weights[k] != 1.)
                return false;
    }
    return true;
}

bool remapTopology(const InstancedMesh &instanced,
                   const std::function<MeshIndex(std::size_t, MeshIndex)> &nodeFor,
                   const std::function<void(MeshIndex, double &, double &)> &coordinates,
                   TopologyRemap &out,
                   std::vector<MaterializationDiagnostic> &diagnostics)
{
    const auto &templates = instanced.templates;
    const auto &instances = instanced.instances;
    const std::size_t initialDiagnostics = diagnostics.size();

    // Remap ordinary periodic constraints.
    std::set<std::tuple<MeshIndex, MeshIndex, int>> seenConstraints;
    for (std::size_t i = 0; i < instances.size(); ++i) {
        const auto &localMesh = templates[instances[i].templateIndex].localMesh;
        for (std::size_t c = 0; c < localMesh.periodicConstraints.size(); ++c) {
            const auto &constraint = localMesh.periodicConstraints[c];
            if (constraint.first >= localMesh.nodes.size() ||
                constraint.second >= localMesh.nodes.size()) {
                addDiagnostic(diagnostics,
                              MaterializationDiagnosticCategory::InvalidPeriodicNode, i, c, 0,
                              "periodic constraint references an invalid local node");
                continue;
            }
            const MeshIndex first = nodeFor(i, constraint.first);
            const MeshIndex second = nodeFor(i, constraint.second);
            const int type =
                constraint.periodicity == SolverMesh::Periodicity::Antiperiodic ? 1 : 0;
            if (seenConstraints.insert({std::min(first, second), std::max(first, second), type})
                    .second) {
                out.periodicConstraints.push_back({first, second, constraint.periodicity});
            }
        }
    }

    // Emit the periodic/antiperiodic links that close an open sector. The two
    // end seams are not welded, so their nodes stay distinct and the field is
    // identified only by the explicit constraint.
    for (const auto &closure : instanced.periodicClosures) {
        const auto &first =
            templates[instances[closure.firstInstance].templateIndex].seams[closure.firstSeam];
        const auto &second =
            templates[instances[closure.secondInstance].templateIndex].seams[closure.secondSeam];
        const bool reverse = closure.orientation == SeamOrientation::Reverse;
        const std::size_t count = first.orderedNodes.size();
        for (std::size_t i = 0; i < count; ++i) {
            const std::size_t j = reverse ? count - 1 - i : i;
            const MeshIndex a = nodeFor(closure.firstInstance, first.orderedNodes[i]);
            const MeshIndex b = nodeFor(closure.secondInstance, second.orderedNodes[j]);
            const int type =
                closure.periodicity == SolverMesh::Periodicity::Antiperiodic ? 1 : 0;
            if (seenConstraints.insert({std::min(a, b), std::max(a, b), type}).second) {
                out.periodicConstraints.push_back({a, b, closure.periodicity});
            }
        }
    }

    // Remap AGE rings, quadrature nodes, and node-index lists.
    for (std::size_t i = 0; i < instances.size(); ++i) {
        const auto &instance = instances[i];
        const auto &localMesh = templates[instance.templateIndex].localMesh;
        for (std::size_t g = 0; g < localMesh.airGaps.size(); ++g) {
            const auto &gap = localMesh.airGaps[g];
            SolverMesh::AirGap mapped;
            mapped.boundaryName = gap.boundaryName;
            mapped.periodicity = gap.periodicity;
            mapped.totalArcElements = gap.totalArcElements;
            mapped.totalArcLengthDegrees = gap.totalArcLengthDegrees;
            mapped.innerRadius = gap.innerRadius;
            mapped.outerRadius = gap.outerRadius;
            mapped.innerShift = gap.innerShift;
            mapped.outerShift = gap.outerShift;
            double centerX = 0.0, centerY = 0.0;
            instance.transform.applyPoint(gap.centerX, gap.centerY, centerX, centerY);
            mapped.centerX = centerX;
            mapped.centerY = centerY;
            mapped.innerAngleDegrees =
                wrapDegrees(gap.innerAngleDegrees + instance.transform.rotationDegrees);
            mapped.outerAngleDegrees =
                wrapDegrees(gap.outerAngleDegrees + instance.transform.rotationDegrees);

            bool structureValid = true;
            const auto remapNode = [&](MeshIndex node, std::size_t localIndex,
                                       const char *description) -> MeshIndex {
                if (node >= localMesh.nodes.size()) {
                    addDiagnostic(diagnostics,
                                  MaterializationDiagnosticCategory::InvalidAirGapNode, i, g,
                                  localIndex, std::string("AGE ") + description +
                                                  " references an invalid local node");
                    structureValid = false;
                    return InvalidMeshIndex;
                }
                return nodeFor(i, node);
            };

            mapped.nodeIndices.reserve(gap.nodeIndices.size());
            for (std::size_t n = 0; n < gap.nodeIndices.size(); ++n)
                mapped.nodeIndices.push_back(
                    remapNode(gap.nodeIndices[n], n, "nodeIndices"));

            mapped.quadraturePoints.reserve(gap.quadraturePoints.size());
            for (std::size_t q = 0; q < gap.quadraturePoints.size(); ++q) {
                SolverMesh::AirGapQuadraturePoint point;
                for (std::size_t k = 0; k < 4; ++k)
                    point.nodes[k] = remapNode(gap.quadraturePoints[q].nodes[k],
                                               q * 4 + k, "quadrature");
                point.weights = gap.quadraturePoints[q].weights;
                mapped.quadraturePoints.push_back(point);
            }

            const std::vector<SolverMesh::AirGapRingPoint> *sourceRings[] = {
                &gap.innerRing, &gap.outerRing};
            std::vector<SolverMesh::AirGapRingPoint> *targetRings[] = {
                &mapped.innerRing, &mapped.outerRing};
            for (std::size_t r = 0; r < 2; ++r) {
                targetRings[r]->reserve(sourceRings[r]->size());
                for (std::size_t p = 0; p < sourceRings[r]->size(); ++p) {
                    SolverMesh::AirGapRingPoint point = (*sourceRings[r])[p];
                    point.node = remapNode(point.node, p, "ring");
                    targetRings[r]->push_back(point);
                }
            }

            if (gap.quadraturePoints.empty() ||
                gap.quadraturePoints.size() - 1 != gap.totalArcElements ||
                gap.innerRing.empty() != gap.outerRing.empty() ||
                (!gap.innerRing.empty() &&
                 (gap.innerRing.size() != gap.outerRing.size() ||
                  gap.innerRing.size() < gap.totalArcElements))) {
                addDiagnostic(diagnostics,
                              MaterializationDiagnosticCategory::InvalidAirGapStructure, i, g,
                              0, "AGE structure is inconsistent");
                structureValid = false;
            }
            if (structureValid)
                out.airGaps.push_back(std::move(mapped));
        }
    }

    // Assemble cross-template air-gap couplings from the per-instance seam
    // nodes. The inner and outer rings keep independent unknowns; only the
    // solver's air-gap element links them.
    for (std::size_t c = 0; c < instanced.airGapCouplings.size(); ++c) {
        const auto &coupling = instanced.airGapCouplings[c];
        SolverMesh::AirGap gap;
        gap.boundaryName = coupling.boundaryName;
        gap.periodicity = coupling.periodicity;
        gap.totalArcLengthDegrees = coupling.totalArcLengthDegrees;
        gap.innerRadius = coupling.innerRadiusMetres;
        gap.outerRadius = coupling.outerRadiusMetres;
        gap.centerX = coupling.centerXMetres;
        gap.centerY = coupling.centerYMetres;
        gap.innerAngleDegrees = coupling.innerAngleDegrees;
        gap.outerAngleDegrees = coupling.outerAngleDegrees;
        gap.innerShift = coupling.innerShift;
        gap.outerShift = coupling.outerShift;

        if (!(gap.totalArcLengthDegrees > 0. && gap.totalArcLengthDegrees <= 360. &&
              gap.innerRadius > 0. && gap.outerRadius > gap.innerRadius &&
              std::isfinite(gap.outerRadius) && std::isfinite(gap.centerX) &&
              std::isfinite(gap.centerY) && std::isfinite(gap.innerAngleDegrees) &&
              std::isfinite(gap.outerAngleDegrees))) {
            addDiagnostic(diagnostics,
                          MaterializationDiagnosticCategory::InvalidAirGapCoupling, c, 0, 0,
                          "invalid circular air-gap span, angles, centre or radii");
            continue;
        }

        std::string ringError = "sector air-gap ring lacks a matching periodic endpoint pair";
        const auto collectRing = [&](std::size_t templateIndex, std::size_t seamIndex,
                                     double radius, std::vector<SolverMesh::AirGapRingPoint> &ring) {
            std::vector<std::pair<MeshIndex, MeshIndex>> edges;
            const auto &seam = templates[templateIndex].seams[seamIndex];
            for (std::size_t i = 0; i < instances.size(); ++i) {
                if (instances[i].templateIndex != templateIndex)
                    continue;
                for (std::size_t k = 1; k < seam.orderedNodes.size(); ++k)
                    edges.emplace_back(nodeFor(i, seam.orderedNodes[k-1]), nodeFor(i, seam.orderedNodes[k]));
                for (MeshIndex local : seam.orderedNodes) {
                    const MeshIndex global = nodeFor(i, local);
                    double x = 0.0, y = 0.0;
                    coordinates(global, x, y);
                    if (!instanced.displacements.empty()) {
                        const auto &p = templates[templateIndex].localMesh.nodes[local];
                        const auto &t = instances[i].transform;
                        double a, b, u, v;
                        t.applyPoint(p.x, p.y, a, b);
                        placedPoint(t, instanced.displacements, i, p.x, p.y, u, v);
                        if (a != u || b != v) {
                            ringError = "displacement moves a circular AGE node";
                            return false;
                        }
                    }
                    const auto r = std::hypot(x - gap.centerX, y - gap.centerY);
                    if (!(std::abs(r - radius) <= InstancedMeshWeldToleranceMetres)) {
                        ringError = "off-circle air-gap node " + std::to_string(global) +
                                    " at radius " + std::to_string(r) + " m, expected " +
                                    std::to_string(radius) + " m";
                        return false;
                    }
                    double angle = std::atan2(y - coupling.centerYMetres,
                                              x - coupling.centerXMetres) *
                                   180.0 / Pi;
                    if (angle < 0.0)
                        angle += 360.0;
                    ring.push_back({global, angle, 1.0});
                }
            }
            // A welded inter-tile join contributes the same node twice.
            std::map<MeshIndex, double> angles;
            for (const auto &point : ring)
                angles.emplace(point.node, point.elementPosition);

            MeshIndex leadNode = InvalidMeshIndex, trailNode = InvalidMeshIndex;
            const double arc = coupling.totalArcLengthDegrees;
            // Meshed seam coordinates can differ by the same positional
            // tolerance already allowed for joining adjacent tile seams.
            const double angleTolerance = 2. * std::atan2(
                InstancedMeshWeldToleranceMetres, radius) * 180. / Pi;
            if (arc < 360. - 1e-8) {
                // Unlike a weld, a periodic closure has two different node IDs.
                // Retain the FEM constraint, but use just the leading endpoint
                // as an AGE sample. Counting both ends changes the element
                // spacing and produces a duplicate sample at the sector seam.
                auto trail = angles.end();
                for (const auto &constraint : out.periodicConstraints) {
                    if (constraint.periodicity != coupling.periodicity)
                        continue;
                    const auto a = angles.find(constraint.first);
                    const auto b = angles.find(constraint.second);
                    if (a == angles.end() || b == angles.end())
                        continue;
                    if (std::abs(wrapDegrees(a->second - b->second) - arc) < angleTolerance)
                        trail = a;
                    else if (std::abs(wrapDegrees(b->second - a->second) - arc) < angleTolerance)
                        trail = b;
                    else
                        continue;
                    leadNode = trail == a ? b->first : a->first;
                    break;
                }
                if (trail == angles.end())
                    return false;
                trailNode = trail->first;
                angles.erase(trail);
            }

            ring.clear();
            ring.reserve(angles.size());
            for (const auto &entry : angles) {
                double angle = std::fmod(entry.second, arc);
                if (arc - angle < angleTolerance || angle < angleTolerance)
                    angle = 0.;
                ring.push_back({entry.first, angle, 1.0});
            }
            std::stable_sort(ring.begin(), ring.end(),
                             [](const SolverMesh::AirGapRingPoint &left,
                                const SolverMesh::AirGapRingPoint &right) {
                                 return left.elementPosition < right.elementPosition;
                             });
            // Sorting alone could hide a missing join or a folded chain.
            // Identify only the periodic endpoints for this adjacency check.
            std::multiset<std::pair<MeshIndex, MeshIndex>> remaining;
            for (auto edge : edges)
                remaining.insert(edgeKey(edge.first == trailNode ? leadNode : edge.first,
                                         edge.second == trailNode ? leadNode : edge.second));
            if (remaining.size() != ring.size()) {
                ringError = "open or multiply covered circular air-gap trace";
                return false;
            }
            for (std::size_t j = 0; j < ring.size(); ++j) {
                const auto edge = edgeKey(ring[j].node, ring[(j+1)%ring.size()].node);
                const auto found = remaining.find(edge);
                if (found == remaining.end()) {
                    ringError = "unordered circular air-gap trace";
                    return false;
                }
                remaining.erase(found);
            }
            // Compare to a single uniform grid, including the closing
            // interval. Bound rounding by the seam tolerance and a small
            // fraction of one pitch even for very small machines.
            if (ring.empty()) return false;
            const double pitch = arc / ring.size();
            const double tol = std::min(angleTolerance * 2., .05 * pitch);
            for (std::size_t j = 0; j < ring.size(); ++j) {
                if (std::abs(ring[j].elementPosition - ring.front().elementPosition - j*pitch) > tol) {
                    ringError = "nonuniform circular air-gap spacing at node " +
                                std::to_string(ring[j].node);
                    return false;
                }
            }
            return true;
        };
        if (!collectRing(coupling.innerTemplate, coupling.innerSeam, gap.innerRadius, gap.innerRing) ||
            !collectRing(coupling.outerTemplate, coupling.outerSeam, gap.outerRadius, gap.outerRing)) {
            addDiagnostic(diagnostics,
                          MaterializationDiagnosticCategory::InvalidAirGapCoupling, c, 0, 0,
                          ringError);
            continue;
        }

        if (gap.innerRing.empty() || gap.innerRing.size() != gap.outerRing.size()) {
            addDiagnostic(diagnostics,
                          MaterializationDiagnosticCategory::InvalidAirGapCoupling, c, 0, 0,
                          "air-gap coupling rings have incompatible cardinality");
            continue;
        }
        const std::size_t count = gap.innerRing.size();
        const double step = coupling.totalArcLengthDegrees / static_cast<double>(count);
        if (!(step > 0.0)) {
            addDiagnostic(diagnostics,
                          MaterializationDiagnosticCategory::InvalidAirGapCoupling, c, 0, 0,
                          "air-gap coupling has a non-positive angular step");
            continue;
        }
        for (auto &point : gap.innerRing)
            point.elementPosition /= step;
        for (auto &point : gap.outerRing)
            point.elementPosition /= step;
        gap.innerShift = gap.innerRing.front().elementPosition;
        gap.outerShift = gap.outerRing.front().elementPosition;
        gap.totalArcElements = count;
        gap.nodeIndices.reserve(count * 2);
        for (const auto &point : gap.innerRing)
            gap.nodeIndices.push_back(point.node);
        for (const auto &point : gap.outerRing)
            gap.nodeIndices.push_back(point.node);
        gap.quadraturePoints.reserve(count + 1);
        for (std::size_t i = 0; i <= count; ++i) {
            const std::size_t next = i % count;
            const std::size_t previous = next == 0 ? count - 1 : next - 1;
            SolverMesh::AirGapQuadraturePoint point;
            point.nodes = {{gap.innerRing[previous].node, gap.innerRing[next].node,
                            gap.outerRing[previous].node, gap.outerRing[next].node}};
            point.weights = {{gap.innerRing[previous].weight, gap.innerRing[next].weight,
                              gap.outerRing[previous].weight, gap.outerRing[next].weight}};
            gap.quadraturePoints.push_back(point);
        }
        if (!validCircularStencil(gap)) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidAirGapCoupling,
                          c, 0, 0, "invalid circular air-gap quadrature or overlapping traces");
            continue;
        }
        out.airGaps.push_back(std::move(gap));
    }

    return diagnostics.size() == initialDiagnostics;
}

} // namespace detail

bool Displacement2D::Harmonic::operator==(const Harmonic &other) const
{
    return order == other.order && power == other.power && radius == other.radius &&
           phaseDegrees == other.phaseDegrees && radial == other.radial && tangential == other.tangential;
}

bool Displacement2D::Collar::operator==(const Collar &other) const
{
    return innerRadius == other.innerRadius && outerRadius == other.outerRadius &&
           innerX == other.innerX && innerY == other.innerY && outerX == other.outerX && outerY == other.outerY;
}

double Displacement2D::materialRotation(const RigidTransform2D &placement) const
{
    if (!followAffineRotation)
        return 0.;
    // For F = I + grad(u), angle(polar(F)) = atan2(F21-F12, F11+F22).
    const double angle = std::atan2(dy[1]-dx[2], 2.+dx[1]+dy[2]) * 180. / Pi;
    return frame == Frame::Template && placement.reflectY ? -angle : angle;
}

bool Displacement2D::valid() const
{
    const auto finite = [](double a) { return std::isfinite(a); };
    if (followAffineRotation && (collar || harmonic || dx[3] || dy[3] ||
        !((1.+dx[1])*(1.+dy[2]) - dx[2]*dy[1] > 0.)))
        return false;
    if (harmonic) {
        const auto &h = *harmonic;
        if (!h.power || !finite(h.radius) || h.radius <= 0. || !finite(h.phaseDegrees) ||
            !finite(h.radial) || !finite(h.tangential))
            return false;
    }
    if (collar) {
        const auto &a = *collar;
        const std::array<double, 4> zero{};
        return frame == Frame::World && dx == zero && dy == zero &&
               (!harmonic || (harmonic->radius == a.innerRadius && harmonic->tangential == 0.)) &&
               finite(originX) && finite(originY) && finite(a.innerRadius) && finite(a.outerRadius) &&
               a.innerRadius > 0. && a.outerRadius > a.innerRadius &&
               finite(a.innerX) && finite(a.innerY) && finite(a.outerX) && finite(a.outerY);
    }
    return (frame == Frame::World || frame == Frame::Template) &&
           finite(originX) && finite(originY) &&
           std::all_of(dx.begin(), dx.end(), finite) && std::all_of(dy.begin(), dy.end(), finite);
}

bool Displacement2D::operator==(const Displacement2D &other) const
{
    return followAffineRotation == other.followAffineRotation &&
           frame == other.frame && originX == other.originX && originY == other.originY &&
           dx == other.dx && dy == other.dy && harmonic == other.harmonic && collar == other.collar;
}

void Displacement2D::apply(double &x, double &y) const
{
    const double X = x - originX, Y = y - originY;
    if (collar) {
        const auto &a = *collar;
        const double r = std::hypot(X, Y);
        const double w = r <= a.innerRadius ? 0. : r >= a.outerRadius ? 1. :
                         (r - a.innerRadius) / (a.outerRadius - a.innerRadius);
        // A rotor-fixed radial mode follows the solid up to its
        // reference radius and decays to zero inside the air collar.
        if (harmonic && r > 0. && w < 1.) {
            const auto &h = *harmonic;
            const double phase = std::remainder(h.phaseDegrees, 360.) * Pi / 180.;
            const double dr = (1.-w)*h.radial*std::pow(std::min(1., r/h.radius), h.power)
                              * std::cos(h.order*(std::atan2(Y,X)-phase));
            x += dr*(X/r);
            y += dr*(Y/r);
        }
        x += (1.-w)*a.innerX + w*a.outerX;
        y += (1.-w)*a.innerY + w*a.outerY;
        return;
    }
    const auto component = [&](const std::array<double, 4> &a) {
        return a[0] + a[1]*X + (a[2] + a[3]*X)*Y;
    };
    // Evaluate both terms at the same reference point. A positive
    // radial power gives a continuous zero limit at the origin.
    if (harmonic) {
        const auto &h = *harmonic;
        const double r = std::hypot(X, Y);
        if (r > 0.) {
            const double phase = std::remainder(h.phaseDegrees, 360.) * Pi / 180.;
            const double wave = std::pow(r / h.radius, h.power) *
                                std::cos(h.order * (std::atan2(Y, X) - phase));
            const double c = X / r, s = Y / r;
            x += wave * (h.radial*c - h.tangential*s);
            y += wave * (h.radial*s + h.tangential*c);
        }
    }
    x += component(dx);
    y += component(dy);
}

void placedPoint(const RigidTransform2D &transform, const Displacements &fields,
                 std::size_t instance, double x, double y, double &outX, double &outY)
{
    const auto it = fields.find(instance);
    if (it != fields.end() && it->second.frame == Displacement2D::Frame::Template)
        it->second.apply(x, y);
    transform.applyPoint(x, y, outX, outY);
    if (it != fields.end() && it->second.frame == Displacement2D::Frame::World)
        it->second.apply(outX, outY);
}

bool RigidTransform2D::isFinite() const
{
    return std::isfinite(rotationDegrees) && std::isfinite(translationXMetres) &&
           std::isfinite(translationYMetres);
}

void RigidTransform2D::applyPoint(double x, double y, double &outX, double &outY) const
{
    if (reflectY)
        y = -y;
    const double radians = rotationDegrees * Pi / 180.0;
    const double cosine = std::cos(radians);
    const double sine = std::sin(radians);
    outX = cosine * x - sine * y + translationXMetres;
    outY = sine * x + cosine * y + translationYMetres;
}

void RigidTransform2D::applyDirection(double x, double y, double &outX, double &outY) const
{
    if (reflectY)
        y = -y;
    const double radians = rotationDegrees * Pi / 180.0;
    const double cosine = std::cos(radians);
    const double sine = std::sin(radians);
    outX = cosine * x - sine * y;
    outY = sine * x + cosine * y;
}

RigidTransform2D RigidTransform2D::rotationAbout(double centerXMetres, double centerYMetres,
                                                 double angleDegrees)
{
    RigidTransform2D transform;
    transform.rotationDegrees = angleDegrees;
    const double radians = angleDegrees * Pi / 180.0;
    const double cosine = std::cos(radians);
    const double sine = std::sin(radians);
    transform.translationXMetres = centerXMetres - (cosine * centerXMetres - sine * centerYMetres);
    transform.translationYMetres = centerYMetres - (sine * centerXMetres + cosine * centerYMetres);
    return transform;
}

std::vector<MaterializationDiagnostic> InstancedMesh::validate() const
{
    std::vector<MaterializationDiagnostic> diagnostics;

    // Allow motion only inside a stationary, independently validated
    // circular band. The displacement vanishes before the AGE trace.
    const bool sliding = !displacements.empty() && !airGapCouplings.empty();
    if (sliding) {
        const auto &gap = airGapCouplings.front();
        const auto &field = displacements.begin()->second;
        if (airGapCouplings.size() != 1 || std::abs(gap.totalArcLengthDegrees - 360.) > 1.e-8 ||
            gap.periodicity != SolverMesh::Periodicity::Periodic || !periodicClosures.empty() ||
            !field.collar || field.originX != gap.centerXMetres || field.originY != gap.centerYMetres ||
            field.collar->outerX || field.collar->outerY ||
            field.collar->outerRadius > gap.innerRadiusMetres) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidDisplacement, 0, 0, 0,
                          "motion requires one fixed circular AGE and an inner air collar");
            return diagnostics;
        }
        for (std::size_t i = 0; i < instances.size(); ++i) {
            const auto it = displacements.find(i);
            const bool rotor = instances[i].templateIndex == gap.innerTemplate;
            if (rotor != (it != displacements.end()) || (rotor && !(it->second == field))) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidDisplacement, i, 0, 0,
                              "incomplete or inconsistent rotor collar");
                return diagnostics;
            }
        }
    }
    for (const auto &entry : displacements) {
        const auto i = entry.first;
        if (i >= instances.size() || !entry.second.valid()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidDisplacement, i, 0, 0,
                          "invalid displacement for instance " + std::to_string(i));
            continue;
        }
        const auto t = instances[i].templateIndex;
        if (t >= templates.size())
            continue;
        const auto &local = templates[t].localMesh;
        if (!local.airGaps.empty() ||
            !local.periodicConstraints.empty() || !periodicClosures.empty())
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidDisplacement, i, 0, 0,
                          "displacement incompatible with local AGE or sector cut");
        for (std::size_t j = 0; j < local.nodes.size(); ++j) {
            double x, y;
            placedPoint(instances[i].transform, displacements, i, local.nodes[j].x, local.nodes[j].y, x, y);
            if (!std::isfinite(x) || !std::isfinite(y)) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidDisplacement, i, j, 0,
                              "nonfinite displaced node " + std::to_string(j) + " in instance " + std::to_string(i));
                break;
            }
        }
    }
    for (std::size_t t = 0; t < templates.size(); ++t) {
        const auto &meshTemplate = templates[t];
        const auto &localMesh = meshTemplate.localMesh;
        for (std::size_t e = 0; e < localMesh.elements.size(); ++e)
            for (std::size_t k = 0; k < localMesh.elements[e].nodes.size(); ++k)
                if (localMesh.elements[e].nodes[k] >= localMesh.nodes.size())
                    addDiagnostic(diagnostics,
                                  MaterializationDiagnosticCategory::InvalidElementNode, t, e,
                                  k, "element references an invalid local node");
        for (std::size_t e = 0; e < localMesh.edges.size(); ++e) {
            if (localMesh.edges[e].first >= localMesh.nodes.size())
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidEdgeNode,
                              t, e, 0, "edge references an invalid local node");
            if (localMesh.edges[e].second >= localMesh.nodes.size())
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidEdgeNode,
                              t, e, 1, "edge references an invalid local node");
        }
        for (std::size_t s = 0; s < meshTemplate.seams.size(); ++s) {
            const auto &seam = meshTemplate.seams[s];
            if (seam.orderedNodes.empty()) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::EmptySeam,
                              t, s, 0, "seam '" + seam.name + "' has no nodes");
                continue;
            }
            std::set<MeshIndex> unique;
            for (std::size_t i = 0; i < seam.orderedNodes.size(); ++i) {
                const MeshIndex node = seam.orderedNodes[i];
                if (node >= meshTemplate.localMesh.nodes.size()) {
                    addDiagnostic(diagnostics,
                                  MaterializationDiagnosticCategory::InvalidSeamNode,
                                  t, s, i, "seam '" + seam.name + "' references an invalid node");
                } else if (!unique.insert(node).second) {
                    addDiagnostic(diagnostics,
                                  MaterializationDiagnosticCategory::DuplicateSeamNode,
                                  t, s, i, "seam '" + seam.name + "' repeats a node");
                }
            }
            if (seam.orderedNodes.size() < 2)
                continue;
            std::set<std::pair<MeshIndex, MeshIndex>> localEdges;
            for (const auto &edge : meshTemplate.localMesh.edges)
                localEdges.insert(edgeKey(edge.first, edge.second));
            for (std::size_t i = 1; i < seam.orderedNodes.size(); ++i) {
                const auto key = edgeKey(seam.orderedNodes[i - 1], seam.orderedNodes[i]);
                if (localEdges.count(key) == 0) {
                    addDiagnostic(diagnostics,
                                  MaterializationDiagnosticCategory::DisconnectedSeamChain,
                                  t, s, i, "seam '" + seam.name + "' is not a connected chain");
                    break;
                }
            }
        }
    }

    for (std::size_t c = 0; c < airGapCouplings.size(); ++c) {
        const auto &coupling = airGapCouplings[c];
        if (coupling.innerTemplate >= templates.size() ||
            coupling.outerTemplate >= templates.size()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidAirGapCoupling,
                          c, 0, 0, "air-gap coupling references an invalid template");
            continue;
        }
        if (coupling.innerSeam >= templates[coupling.innerTemplate].seams.size() ||
            coupling.outerSeam >= templates[coupling.outerTemplate].seams.size()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidAirGapCoupling,
                          c, 0, 0, "air-gap coupling references an invalid seam");
            continue;
        }
        if (coupling.innerTemplate == coupling.outerTemplate) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidAirGapCoupling,
                          c, 0, 0, "air-gap coupling must join two distinct templates");
        }
    }

    for (std::size_t c = 0; c < periodicClosures.size(); ++c) {
        const auto &closure = periodicClosures[c];
        if (closure.firstInstance >= instances.size() ||
            closure.secondInstance >= instances.size()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidPeriodicClosure,
                          c, 0, 0, "periodic closure references an invalid instance");
            continue;
        }
        if (closure.firstSeam >=
                templates[instances[closure.firstInstance].templateIndex].seams.size() ||
            closure.secondSeam >=
                templates[instances[closure.secondInstance].templateIndex].seams.size()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidPeriodicClosure,
                          c, 0, 0, "periodic closure references an invalid seam");
            continue;
        }
        if (closure.firstInstance == closure.secondInstance &&
            closure.firstSeam == closure.secondSeam) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidPeriodicClosure,
                          c, 0, 0, "periodic closure links a seam to itself");
            continue;
        }
        const auto &first =
            templates[instances[closure.firstInstance].templateIndex].seams[closure.firstSeam];
        const auto &second =
            templates[instances[closure.secondInstance].templateIndex].seams[closure.secondSeam];
        if (first.orderedNodes.size() != second.orderedNodes.size()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidPeriodicClosure,
                          c, 0, 0, "periodic closure seams have different node counts");
        }
    }

    using SeamKey = std::pair<std::pair<std::size_t, std::size_t>,
                              std::pair<std::size_t, std::size_t>>;
    std::map<SeamKey, int> orientations;
    for (std::size_t i = 0; i < instances.size(); ++i) {
        const auto &instance = instances[i];
        if (instance.templateIndex >= templates.size()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidTemplateIndex,
                          i, instance.templateIndex, 0, "instance references an invalid template");
            continue;
        }
        if (instance.transform.reflectY &&
            !templates[instance.templateIndex].localMesh.airGaps.empty()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidAirGapStructure,
                          i, 0, 0, "reflection cannot reuse local air-gap quadrature");
        }
        if (!instance.transform.isFinite()) {
            addDiagnostic(diagnostics, MaterializationDiagnosticCategory::NonFiniteTransform,
                          i, 0, 0, "instance transform is not finite");
        }
        for (std::size_t c = 0; c < instance.seamConnections.size(); ++c) {
            const auto &connection = instance.seamConnections[c];
            if (connection.seam >= templates[instance.templateIndex].seams.size()) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidInstanceSeam,
                              i, c, connection.seam, "connection references an invalid seam");
                continue;
            }
            if (connection.otherInstance >= instances.size()) {
                addDiagnostic(diagnostics,
                              MaterializationDiagnosticCategory::InvalidConnectionInstance,
                              i, c, connection.otherInstance,
                              "connection references an invalid instance");
                continue;
            }
            if (connection.otherInstance == i && connection.seam == connection.otherSeam) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::SelfConnection,
                              i, c, 0, "connection welds a seam to itself");
                continue;
            }
            const TemplateSeam *other =
                seamAt(*this, connection.otherInstance, connection.otherSeam);
            if (!other) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::InvalidConnectionSeam,
                              i, c, connection.otherSeam,
                              "connection references an invalid other seam");
                continue;
            }
            const auto &seam = templates[instance.templateIndex].seams[connection.seam];
            if (seam.orderedNodes.size() != other->orderedNodes.size()) {
                addDiagnostic(diagnostics, MaterializationDiagnosticCategory::SeamCardinalityMismatch,
                              i, c, 0, "connected seams have different node counts");
                continue;
            }
            const auto first = std::make_pair(i, connection.seam);
            const auto second = std::make_pair(connection.otherInstance, connection.otherSeam);
            const SeamKey key = first <= second ? SeamKey(first, second)
                                                : SeamKey(second, first);
            const int orientation =
                connection.orientation == SeamOrientation::Forward ? 0 : 1;
            const auto existing = orientations.find(key);
            if (existing == orientations.end()) {
                orientations.emplace(key, orientation);
            } else if (existing->second != orientation) {
                addDiagnostic(diagnostics,
                              MaterializationDiagnosticCategory::ConflictingConnectionOrientation,
                              i, c, 0, "seam pair is declared with conflicting orientations");
            }
        }
    }
    return diagnostics;
}

MaterializationResult InstancedMesh::materialize() const
{
    MaterializationResult result;
    CoordinateSnapshot coordinates;
    if (!coordinates.build(*this, result.diagnostics))
        return result;
    coordinates.expand(result);

    // Materialise elements, rejecting degenerate or reversed triangles.
    result.provenance.elementMap.resize(instances.size());
    for (std::size_t i = 0; i < instances.size(); ++i) {
        const auto &instance = instances[i];
        const auto &localMesh = templates[instance.templateIndex].localMesh;
        result.provenance.elementMap[i].resize(localMesh.elements.size(), InvalidMeshIndex);
        for (MeshIndex e = 0; e < localMesh.elements.size(); ++e) {
            const auto &element = localMesh.elements[e];
            std::array<MeshIndex, 3> global{};
            bool valid = true;
            for (std::size_t k = 0; k < element.nodes.size(); ++k) {
                if (element.nodes[k] >= localMesh.nodes.size()) {
                    addDiagnostic(result.diagnostics,
                                  MaterializationDiagnosticCategory::InvalidElementNode, i, e,
                                  k, "element references an invalid local node");
                    valid = false;
                    continue;
                }
                global[k] = result.provenance.nodeMap[i][element.nodes[k]];
            }
            if (!valid)
                continue;
            if (instance.transform.reflectY)
                std::swap(global[1], global[2]);
            const auto &a = result.mesh.nodes[global[0]];
            const auto &b = result.mesh.nodes[global[1]];
            const auto &c = result.mesh.nodes[global[2]];
            const double twiceArea =
                (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            if (!std::isfinite(twiceArea) || twiceArea == 0.0) {
                addDiagnostic(result.diagnostics,
                              MaterializationDiagnosticCategory::DegenerateElement, i, e, 0,
                              "materialised element is degenerate");
                continue;
            }
            if (twiceArea < 0.0) {
                addDiagnostic(result.diagnostics,
                              MaterializationDiagnosticCategory::ReversedElement, i, e, 0,
                              "materialised element has reversed orientation");
                continue;
            }
            result.provenance.elementMap[i][e] = result.mesh.elements.size();
            result.mesh.elements.push_back({global, element.regionAttribute});
            result.provenance.elementProvenance.push_back({instance.templateIndex, i, e});
        }
    }

    // Materialise edges, canonicalising duplicates and rejecting marker conflicts.
    std::map<std::pair<MeshIndex, MeshIndex>, std::int32_t> edgeMarkers;
    for (std::size_t i = 0; i < instances.size(); ++i) {
        const auto &localMesh = templates[instances[i].templateIndex].localMesh;
        for (std::size_t e = 0; e < localMesh.edges.size(); ++e) {
            const auto &edge = localMesh.edges[e];
            if (edge.first >= localMesh.nodes.size() ||
                edge.second >= localMesh.nodes.size()) {
                addDiagnostic(result.diagnostics,
                              MaterializationDiagnosticCategory::InvalidEdgeNode, i, e, 0,
                              "edge references an invalid local node");
                continue;
            }
            const auto key = edgeKey(result.provenance.nodeMap[i][edge.first],
                                     result.provenance.nodeMap[i][edge.second]);
            const auto existing = edgeMarkers.find(key);
            if (existing == edgeMarkers.end()) {
                edgeMarkers.emplace(key, edge.boundaryMarker);
            } else if (existing->second != edge.boundaryMarker) {
                addDiagnostic(result.diagnostics,
                              MaterializationDiagnosticCategory::EdgeMarkerConflict, i, e, 0,
                              "a duplicated edge has conflicting boundary markers");
            }
        }
    }
    for (const auto &entry : edgeMarkers)
        result.mesh.edges.push_back({entry.first.first, entry.first.second, entry.second});

    // Remap ordinary periodic constraints, periodic closures, per-instance
    // AGE topology, and cross-template AGE couplings through the provenance.
    detail::TopologyRemap topology;
    if (!detail::remapTopology(
            *this,
            [&result](std::size_t instance, MeshIndex local) {
                return result.provenance.nodeMap[instance][local];
            },
            [&result](MeshIndex node, double &x, double &y) {
                x = result.mesh.nodes[node].x;
                y = result.mesh.nodes[node].y;
            },
            topology, result.diagnostics)) {
        return result;
    }
    result.mesh.periodicConstraints = std::move(topology.periodicConstraints);
    result.mesh.airGaps = std::move(topology.airGaps);


    return result;
}

static std::uint64_t templateHash(const InstancedMesh &instanced, bool complete)
{
    StableHash hash;
    hash.addSize(instanced.templates.size());
    for (const auto &meshTemplate : instanced.templates) {
        if (complete)
            hashSolverMesh(hash, meshTemplate.localMesh);
        else
            hashVolume(hash, meshTemplate.localMesh, false);
        hash.addSize(meshTemplate.seams.size());
        for (const auto &seam : meshTemplate.seams) {
            hash.addString(seam.name);
            hash.addSize(seam.orderedNodes.size());
            for (MeshIndex node : seam.orderedNodes)
                hash.addSize(node);
        }
    }
    return hash.value();
}

static std::uint64_t layoutHash(const InstancedMesh &instanced, bool complete)
{
    StableHash hash;
    hash.addSize(instanced.instances.size());
    for (const auto &instance : instanced.instances) {
        hash.addSize(instance.templateIndex);
        if (complete) {
            hash.addDouble(instance.transform.rotationDegrees);
            hash.addDouble(instance.transform.translationXMetres);
            hash.addDouble(instance.transform.translationYMetres);
            if (instance.transform.reflectY)
                hash.addByte(1);
        } else {
            hash.addByte(instance.transform.reflectY);
        }
        hash.addSize(instance.seamConnections.size());
        for (const auto &connection : instance.seamConnections) {
            hash.addSize(connection.seam);
            hash.addSize(connection.otherInstance);
            hash.addSize(connection.otherSeam);
            hash.addByte(connection.orientation == SeamOrientation::Reverse ? 1u : 0u);
        }
    }
    if (!complete) return hash.value();
    hash.addSize(instanced.periodicClosures.size());
    for (const auto &closure : instanced.periodicClosures) {
        hash.addSize(closure.firstInstance);
        hash.addSize(closure.firstSeam);
        hash.addSize(closure.secondInstance);
        hash.addSize(closure.secondSeam);
        hash.addByte(closure.orientation == SeamOrientation::Reverse ? 1u : 0u);
        hash.addByte(closure.periodicity == SolverMesh::Periodicity::Antiperiodic ? 1u : 0u);
    }
    return hash.value();
}

std::uint64_t templateTopologyIdentity(const InstancedMesh &mesh)
{
    return templateHash(mesh, true);
}

std::uint64_t instanceLayoutIdentity(const InstancedMesh &mesh)
{
    return layoutHash(mesh, true);
}

MeshIdentities meshIdentities(const InstancedMesh &mesh,
                              const std::vector<SolverMesh::PeriodicConstraint> &constraints,
                              const std::vector<SolverMesh::AirGap> &gaps)
{
    MeshIdentities keys;
    keys.reference = templateHash(mesh, false);
    keys.layout = layoutHash(mesh, false);
    StableHash geometry, orientation, support, data;
    geometry.addUint64(keys.layout);
    for (const auto &tile : mesh.templates) {
        geometry.addSize(tile.localMesh.nodes.size());
        for (const auto &node : tile.localMesh.nodes) {
            geometry.addDouble(node.x);
            geometry.addDouble(node.y);
        }
        for (const auto &seam : tile.seams) {
            geometry.addSize(seam.orderedNodes.size());
            for (auto node : seam.orderedNodes)
                geometry.addSize(node);
        }
    }
    for (const auto &instance : mesh.instances) {
        const auto &t = instance.transform;
        geometry.addDouble(t.translationXMetres);
        geometry.addDouble(t.translationYMetres);
        orientation.addDouble(t.rotationDegrees);
        orientation.addByte(t.reflectY);
    }
    // The field changes geometry only. Preserve historical keys when absent.
    for (const auto &entry : mesh.displacements) {
        const auto &field = entry.second;
        if (field.followAffineRotation) {
            orientation.addSize(entry.first);
            orientation.addDouble(field.materialRotation(mesh.instances.at(entry.first).transform));
        }
        geometry.addSize(entry.first);
        geometry.addByte(static_cast<unsigned char>(field.frame));
        geometry.addDouble(field.originX);
        geometry.addDouble(field.originY);
        for (double value : field.dx)
            geometry.addDouble(value);
        for (double value : field.dy)
            geometry.addDouble(value);
        geometry.addByte(field.collar.has_value());
        if (field.collar) {
            const auto &a = *field.collar;
            geometry.addDouble(a.innerRadius);
            geometry.addDouble(a.outerRadius);
            geometry.addDouble(a.innerX);
            geometry.addDouble(a.innerY);
            geometry.addDouble(a.outerX);
            geometry.addDouble(a.outerY);
        }
        geometry.addByte(field.harmonic.has_value());
        if (field.harmonic) {
            const auto &h = *field.harmonic;
            geometry.addSize(h.order);
            geometry.addSize(h.power);
            geometry.addDouble(h.radius);
            geometry.addDouble(h.phaseDegrees);
            geometry.addDouble(h.radial);
            geometry.addDouble(h.tangential);
        }
    }
    keys.orientation = orientation.value();
    geometry.addUint64(keys.orientation);
    keys.geometry = geometry.value();
    hashInterface(support, constraints, gaps, false);
    hashInterface(data, constraints, gaps, true);
    keys.interfaceTopology = support.value();
    keys.interfaceData = data.value();
    return keys;
}

std::uint64_t materializedTopologyIdentity(const SolverMesh &mesh)
{
    StableHash hash;
    hashSolverMesh(hash, mesh);
    return hash.value();
}

} // namespace mesh
} // namespace femm
