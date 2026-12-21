#ifndef FEMM_MESH_INSTANCEDMESH_H
#define FEMM_MESH_INSTANCEDMESH_H

#include "CBlockLabel.h"
#include "SolverMesh.h"

#include <array>
#include <map>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace femm {
namespace mesh {

/**
 * Orthogonal planar transform followed by a translation. With reflectY,
 * negate the local y coordinate before rotating about the origin. The
 * reflection axis is the local x axis. Magnetic field vectors are axial.
 */
struct RigidTransform2D {
    double rotationDegrees = 0.0;
    double translationXMetres = 0.0;
    double translationYMetres = 0.0;
    bool reflectY = false;

    bool isFinite() const;
    /** Transform a point: optionally reflect, rotate, then translate. */
    void applyPoint(double x, double y, double &outX, double &outY) const;
    /** Transform a polar vector without translating. */
    void applyDirection(double x, double y, double &outX, double &outY) const;
    /** In-plane magnetisation is axial under reflection, unlike position. */
    double magneticAngle(double localDegrees) const {
        return rotationDegrees + (reflectY ? 180. - localDegrees : localDegrees);
    }
    /** Build a transform that rotates about a declared centre. */
    static RigidTransform2D rotationAbout(double centerXMetres, double centerYMetres,
                                          double angleDegrees);
};

/** Cartesian displacement from reference positions in metres. World
 * evaluates after rigid placement, Template before it (including reflection).
 * Each component uses the basis 1, X, Y, XY relative to the given origin. */
struct Displacement2D {
    enum class Frame { World, Template };
    Frame frame = Frame::World;
    double originX = 0., originY = 0.;
    std::array<double, 4> dx{}, dy{};

    /** Optional polar term. Both amplitudes are lengths at the reference
     * radius. Positive tangential displacement points counterclockwise. */
    struct Harmonic {
        unsigned order = 2, power = 1;
        double radius = 1., phaseDegrees = 0.;
        double radial = 0., tangential = 0.;
        bool operator==(const Harmonic &other) const;
    };
    std::optional<Harmonic> harmonic;

    /** Circular reference collar with two prescribed world translations.
     * Linear translation interpolation in air extends rigidly into both solids.
     * A radial harmonic at innerRadius tapers to zero at outerRadius. */
    struct Collar {
        double innerRadius, outerRadius;
        double innerX, innerY, outerX = 0., outerY = 0.;
        bool operator==(const Collar &other) const;
    };
    std::optional<Collar> collar;

    /** Opt in to the proper polar rotation of a uniform affine map.
     * The default keeps material axes tied to rigid placement only. */
    bool followAffineRotation = false;
    double materialRotation(const RigidTransform2D &) const;
    bool valid() const;
    bool operator==(const Displacement2D &other) const;
    void apply(double &x, double &y) const;
};

using Displacements = std::map<std::size_t, Displacement2D>;

/** Installation-specific limits for displaced candidates only. */
struct DisplacementLimits {
    double minimumAreaRatio = 1.e-6;
    double minimumAngleDegrees = 1.e-4;
    double minimumClearanceMetres = 0.;
};

struct DisplacementQuality {
    double minimumArea = 0., minimumAreaRatio = 0., minimumAngleDegrees = 0.;
    std::size_t smallest = 0, mostCompressed = 0, sharpest = 0;
    double maximumOffsetFraction = 0.;
    std::optional<double> minimumClearanceMetres;
};

/** One path for seam checks, compressed geometry, expansion and labels. */
void placedPoint(const RigidTransform2D &transform, const Displacements &fields,
                 std::size_t instance, double x, double y, double &outX, double &outY);

/**
 * A named ordered chain of local nodes forming one side of a template seam.
 * The order is the correspondence used for welding, not a geometric search.
 */
struct TemplateSeam {
    std::string name;
    std::vector<MeshIndex> orderedNodes;
};

/** A template mesh and the seams that may be welded to other instances. */
struct MeshTemplate {
    SolverMesh localMesh;
    std::vector<TemplateSeam> seams;
};

/** How a connection aligns the other seam's ordered nodes with this one. */
enum class SeamOrientation { Forward, Reverse };

/**
 * Declare that one seam of this instance is welded to a seam of another
 * instance. Connections are undirected: declaring the same pair from either
 * side is equivalent, and a conflicting orientation is rejected.
 */
struct SeamConnection {
    std::size_t seam = 0;
    std::size_t otherInstance = 0;
    std::size_t otherSeam = 0;
    SeamOrientation orientation = SeamOrientation::Forward;
};

/**
 * Per-instance physics override for one source block label of the template.
 *
 * Physics metadata deliberately lives on the instance, never on the shared
 * template. A rigid transform rotates directional quantities; it must not
 * mutate the template. The initial implementation supports isotropic
 * materials only.
 */
struct InstanceRegionOverride {
    /** Zero-based index into the template problem's block-label list. */
    std::size_t sourceBlockLabel = 0;
    /** Replace the label's circuit membership. */
    std::optional<std::size_t> circuit;
    /** Add to the label's magnetisation direction, in degrees. */
    std::optional<double> magnetisationRotationDegrees;
    /** Scale the label's signed turns (a negative value reverses current). */
    std::optional<double> currentScale;
};

/**
 * Couple two templates through one air-gap ring.
 *
 * Unlike a seam connection, an AGE coupling does not weld nodes: the inner
 * (rotor) and outer (stator) rings keep independent unknowns and are linked
 * algebraically by the solver's existing air-gap element. The two templates
 * may have independent instance counts; the rings are assembled from each
 * template's declared air-gap boundary seam, ordered by angle about the
 * declared centre.
 */
struct AirGapCoupling {
    std::size_t innerTemplate = 0;
    std::size_t innerSeam = 0;
    std::size_t outerTemplate = 0;
    std::size_t outerSeam = 0;
    std::string boundaryName;
    SolverMesh::Periodicity periodicity = SolverMesh::Periodicity::Periodic;
    double centerXMetres = 0.0;
    double centerYMetres = 0.0;
    double innerRadiusMetres = 0.0;
    double outerRadiusMetres = 0.0;
    double totalArcLengthDegrees = 360.0;
    double innerAngleDegrees = 0.0;
    double outerAngleDegrees = 0.0;
    double innerShift = 0.0;
    double outerShift = 0.0;
};

/**
 * Identify two seams as the periodic/antiperiodic ends of an open sector.
 *
 * Unlike a seam connection, a closure does not weld nodes: the two ordered
 * chains stay geometrically distinct and are linked by periodic field
 * constraints. Internal joins between adjacent instances are welded as usual;
 * a closed ring has no closure and instead welds its last seam to its first.
 */
struct PeriodicClosure {
    std::size_t firstInstance = 0;
    std::size_t firstSeam = 0;
    std::size_t secondInstance = 0;
    std::size_t secondSeam = 0;
    SeamOrientation orientation = SeamOrientation::Forward;
    SolverMesh::Periodicity periodicity = SolverMesh::Periodicity::Periodic;
};

/** One placed occurrence of a template. */
struct MeshInstance {
    std::size_t templateIndex = 0;
    RigidTransform2D transform;
    std::vector<SeamConnection> seamConnections;
    /** Per-instance physics; not part of the topology or layout identity. */
    std::vector<InstanceRegionOverride> regionOverrides;
};

/** Stable diagnostic category for a rejected instanced mesh. */
enum class MaterializationDiagnosticCategory {
    InvalidTemplateIndex,
    NonFiniteTransform,
    InvalidInstanceSeam,
    InvalidConnectionInstance,
    InvalidConnectionSeam,
    SelfConnection,
    ConflictingConnectionOrientation,
    EmptySeam,
    InvalidSeamNode,
    DuplicateSeamNode,
    DisconnectedSeamChain,
    SeamCardinalityMismatch,
    SeamCoordinateMismatch,
    DegenerateElement,
    ReversedElement,
    InvalidElementNode,
    InvalidEdgeNode,
    EdgeMarkerConflict,
    InvalidPeriodicNode,
    InvalidAirGapNode,
    InvalidAirGapStructure,
    InvalidAirGapCoupling,
    InvalidPeriodicClosure,
    IndexOverflow,
    PointMarkerConflict,
    InvalidDisplacement,
    InvalidGeometry
};

/** One deterministic, machine-readable reason a materialisation was rejected. */
struct MaterializationDiagnostic {
    MaterializationDiagnosticCategory category;
    std::size_t instanceIndex = 0;
    std::size_t objectIndex = 0;
    std::size_t localIndex = 0;
    std::string message;
};

/** Provenance of a materialised global node or element. */
struct NodeProvenance {
    std::size_t templateIndex = 0;
    std::size_t instanceIndex = 0;
    MeshIndex localNode = InvalidMeshIndex;
};

struct ElementProvenance {
    std::size_t templateIndex = 0;
    std::size_t instanceIndex = 0;
    MeshIndex localElement = InvalidMeshIndex;
};

/** Local-to-global maps exposed alongside a materialised mesh. */
struct InstancingProvenance {
    /** [instance][local node] -> global node. */
    std::vector<std::vector<MeshIndex>> nodeMap;
    /** [instance][local element] -> global element. */
    std::vector<std::vector<MeshIndex>> elementMap;
    /** [global node] -> template/instance/local node (a weld representative). */
    std::vector<NodeProvenance> nodeProvenance;
    /** [global element] -> template/instance/local element. */
    std::vector<ElementProvenance> elementProvenance;
};

/**
 * A materialised SolverMesh plus the maps needed to translate between local and
 * global indices. The mesh is only meaningful when succeeded() is true.
 */
struct MaterializationResult {
    SolverMesh mesh;
    InstancingProvenance provenance;
    std::vector<MaterializationDiagnostic> diagnostics;

    bool succeeded() const { return diagnostics.empty(); }
};

/**
 * A set of templates and their placed instances.
 *
 * Materialisation expands each instance with its transform, welds only the
 * explicitly connected seam nodes, and remaps periodic and AGE topology. It
 * never identifies fields across a seam: that remains an explicit solver
 * constraint.
 */
struct InstancedMesh {
    std::vector<MeshTemplate> templates;
    std::vector<MeshInstance> instances;
    /** Cross-template air-gap couplings (independent stator/rotor domains). */
    std::vector<AirGapCoupling> airGapCouplings;
    /** Periodic/antiperiodic end links for open sectors. */
    std::vector<PeriodicClosure> periodicClosures;
    /**
     * Optional per-template physics prototypes, parallel to \c templates. Each
     * entry is the template's non-hole block labels, whose order matches the
     * template mesh's one-based region attributes. A session uses these to
     * build per-instance solver labels for a multi-tile model; an empty entry
     * falls back to the session model's own label list. Physics, not topology,
     * so it is excluded from the layout identity.
     */
    std::vector<std::vector<CMBlockLabel>> templateLabels;

    DisplacementLimits displacementLimits;
    Displacements displacements; ///< Sparse absolute fields by occurrence.

    /** Validate template-local topology, transforms, seams, and connections. */
    std::vector<MaterializationDiagnostic> validate() const;

    /** Deterministically expand the instances into one SolverMesh. */
    MaterializationResult materialize() const;
};

/**
 * Metre-scale tolerance used only to reject an inconsistent seam weld. It must
 * accommodate the precision of mesher-generated seam nodes (Tangle's
 * synchronised seam splitting can differ by tens of nanometres), so it is a
 * micron-scale value rather than machine epsilon.
 */
constexpr double InstancedMeshWeldToleranceMetres = 1e-6;

// Narrow keys for in-memory reuse. Keep the historical, broader fingerprints
// below for persisted-template diagnostics and existing callers.
struct MeshIdentities {
    std::uint64_t reference = 0; // connectivity, markers, regions and ordered seams
    std::uint64_t layout = 0;    // template selection, corner parity and welds
    std::uint64_t geometry = 0;  // reference positions, placement and indexing
    std::uint64_t orientation = 0;
    std::uint64_t interfaceTopology = 0;
    std::uint64_t interfaceData = 0;

    bool sameOrdering(const MeshIdentities &other) const {
        return reference == other.reference && layout == other.layout;
    }
};

// Use the actual remapped constraints and rings. Angular sorting can change
// after placement even when no declaration changed.
MeshIdentities meshIdentities(const InstancedMesh &,
                              const std::vector<SolverMesh::PeriodicConstraint> &,
                              const std::vector<SolverMesh::AirGap> &);

/**
 * Stable 64-bit identities for cache invalidation. They depend only on value
 * data (never pointers or addresses) and are identical across repeated runs.
 * templateTopologyIdentity covers template meshes and seams;
 * instanceLayoutIdentity covers instance transforms and seam connections;
 * materializedTopologyIdentity covers a completed SolverMesh.
 */
std::uint64_t templateTopologyIdentity(const InstancedMesh &instanced);
std::uint64_t instanceLayoutIdentity(const InstancedMesh &instanced);
std::uint64_t materializedTopologyIdentity(const SolverMesh &mesh);

} // namespace mesh
} // namespace femm

#endif
