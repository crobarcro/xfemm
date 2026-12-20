#include "LogicalMeshView.h"

#include <algorithm>
#include <cmath>
#include <string>

namespace femm {
namespace mesh {
namespace {

using Point = SolverMesh::Node;

struct Triangle {
    std::array<MeshIndex, 3> node;
    std::size_t index;
    double left, right, low, high;
};

long double side(const Point &a, const Point &b, const Point &p)
{
    const long double dx = static_cast<long double>(p.x) - a.x;
    const long double dy = static_cast<long double>(p.y) - a.y;
    return (static_cast<long double>(b.x) - a.x)*dy - (static_cast<long double>(b.y) - a.y)*dx;
}

// Separating axes of two CCW triangles. Permit contact along a common
// indexed edge or at a common vertex. Coincident unwelded boundaries
// and an edge continuing along another from a shared corner are invalid.
bool separated(const Triangle &a, const Triangle &b, const std::vector<Point> &points)
{
    for (int i = 0; i < 3; ++i) {
        const auto u = a.node[i], v = a.node[(i+1)%3];
        bool outside = true;
        for (const auto j : b.node) {
            if (j == u || j == v)
                continue;
            const auto d = side(points[u], points[v], points[j]);
            if (d > 0.) {
                outside = false;
                break;
            }
            if (d == 0.) {
                // Only permit collinear extensions away from a shared
                // endpoint. A non-shared contact needs explicit welding.
                const bool atU = std::find(b.node.begin(), b.node.end(), u) != b.node.end();
                const bool atV = std::find(b.node.begin(), b.node.end(), v) != b.node.end();
                const auto &p = points[j], &q = points[atU ? u : v], &r = points[atU ? v : u];
                if ((!atU && !atV) || (p.x-q.x)*(r.x-q.x) + (p.y-q.y)*(r.y-q.y) >= 0.) {
                    outside = false;
                    break;
                }
            }
        }
        if (outside)
            return true;
    }
    return false;
}

} // namespace

bool CoordinateSnapshot::checkDistortion(const InstancedMesh &mesh,
                                         std::vector<MaterializationDiagnostic> &errors)
{
    const auto fail = [&](const std::string &reason, std::size_t instance = 0, std::size_t element = 0) {
        errors.push_back({MaterializationDiagnosticCategory::InvalidGeometry, instance, element, 0, reason});
        return false;
    };
    const auto &limits = mesh.displacementLimits;
    if (!(limits.minimumAreaRatio >= 0. && std::isfinite(limits.minimumAreaRatio) &&
          limits.minimumAngleDegrees >= 0. && limits.minimumAngleDegrees <= 60. &&
          limits.minimumClearanceMetres >= 0. && std::isfinite(limits.minimumClearanceMetres)))
        return fail("invalid displacement quality limits");
    for (const auto &entry : m_displacements) {
        if (!entry.second.collar)
            continue;
        const auto &a = *entry.second.collar;
        const double gap = a.outerRadius - a.innerRadius;
        // Conservative for mixed motion: the largest lobe need not
        // line up with the translation at the specified angle.
        const auto &shape = entry.second.harmonic;
        const double offset = std::hypot(a.innerX-a.outerX, a.innerY-a.outerY) +
                              (shape ? std::abs(shape->radial) : 0.);
        if (!(gap-offset > limits.minimumClearanceMetres))
            return fail("insufficient collar clearance on instance " + std::to_string(entry.first), entry.first);
        m_quality.maximumOffsetFraction = std::max(m_quality.maximumOffsetFraction, offset/gap);
        auto &minimum = m_quality.minimumClearanceMetres;
        if (!minimum || *minimum > gap-offset)
            minimum = gap-offset;
    }

    // Scratch only. The committed snapshot retains the scalar report and
    // the sparse parameter map, never a node or element array per tile.
    std::vector<Point> points(nodeCount());
    std::vector<Triangle> triangles;
    for (std::size_t i = 0; i < m_instances.size(); ++i) {
        const auto &instance = m_instances[i];
        const auto &local = m_templates[instance.templateIndex].localMesh;
        const auto &welded = m_weldedNodes[i];
        auto next = welded.begin();
        for (MeshIndex j = 0; j < local.nodes.size(); ++j) {
            const auto n = nodeFor(i, j);
            auto &p = points[n];
            if (next == welded.end() || next->first != j) {
                evaluate(i, j, p.x, p.y);
                if (!std::isfinite(p.x) || !std::isfinite(p.y))
                    return fail("nonfinite global node " + std::to_string(n), i);
            } else {
                ++next;
                // Compare against the class representative even for a
                // transitive weld through several seam declarations.
                double x, y;
                evaluate(i, j, x, y);
                if (!(std::abs(x-p.x) <= InstancedMeshWeldToleranceMetres &&
                      std::abs(y-p.y) <= InstancedMeshWeldToleranceMetres))
                    return fail("inconsistent seam class at node " + std::to_string(n), i);
            }
        }
        for (MeshIndex e = 0; e < local.elements.size(); ++e) {
            const auto &corners = local.elements[e].nodes;
            Triangle t{};
            t.index = triangles.size();
            for (int k = 0; k < 3; ++k)
                t.node[k] = nodeFor(i, corners[k]);
            if (instance.transform.reflectY)
                std::swap(t.node[1], t.node[2]);
            const auto &a = points[t.node[0]], &b = points[t.node[1]], &c = points[t.node[2]];
            const double cross = (b.x-a.x)*(c.y-a.y) - (b.y-a.y)*(c.x-a.x);
            const double reference = side(local.nodes[corners[0]], local.nodes[corners[1]], local.nodes[corners[2]]);
            if (!(cross > 0. && reference > 0. && std::isfinite(cross)))
                return fail("invalid signed area at element " + std::to_string(t.index), i, e);
            const double ratio = cross / reference;
            // All three angles have the same cross product. The largest
            // scalar product therefore gives the smallest angle.
            double dot = 0.;
            for (int k = 0; k < 3; ++k) {
                const auto &u = points[t.node[k]], &v = points[t.node[(k+1)%3]], &w = points[t.node[(k+2)%3]];
                dot = std::max(dot, (v.x-u.x)*(w.x-u.x) + (v.y-u.y)*(w.y-u.y));
            }
            const double angle = std::atan2(cross, dot) * 180. / std::acos(-1.);
            if (!(ratio >= limits.minimumAreaRatio && std::isfinite(ratio)))
                return fail("area ratio below limit at element " + std::to_string(t.index), i, e);
            if (!(angle >= limits.minimumAngleDegrees))
                return fail("minimum angle below limit at element " + std::to_string(t.index), i, e);
            if (!t.index || cross*.5 < m_quality.minimumArea) {
                m_quality.minimumArea = cross*.5;
                m_quality.smallest = t.index;
            }
            if (!t.index || ratio < m_quality.minimumAreaRatio) {
                m_quality.minimumAreaRatio = ratio;
                m_quality.mostCompressed = t.index;
            }
            if (!t.index || angle < m_quality.minimumAngleDegrees) {
                m_quality.minimumAngleDegrees = angle;
                m_quality.sharpest = t.index;
            }
            t.left = std::min({a.x, b.x, c.x});
            t.right = std::max({a.x, b.x, c.x});
            t.low = std::min({a.y, b.y, c.y});
            t.high = std::max({a.y, b.y, c.y});
            triangles.push_back(t);
        }
    }

    // Sweep the boxes in x, rejecting disjoint y intervals before any
    // triangle predicates. Includes intersections within a single tile.
    std::sort(triangles.begin(), triangles.end(), [](const Triangle &a, const Triangle &b) {
        return a.left < b.left || (a.left == b.left && a.index < b.index);
    });
    for (auto it = triangles.begin(); it != triangles.end(); ++it) {
        for (auto j = it + 1; j != triangles.end() && j->left <= it->right; ++j) {
            if (it->high < j->low || j->high < it->low)
                continue;
            if (!separated(*it, *j, points) && !separated(*j, *it, points))
                return fail("overlap between elements " + std::to_string(it->index) +
                            " and " + std::to_string(j->index));
        }
    }
    return true;
}

} // namespace mesh
} // namespace femm
