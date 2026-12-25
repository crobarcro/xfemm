#ifndef XFEMM_ANALYSISSESSION_H
#define XFEMM_ANALYSISSESSION_H

#include "FemmProblem.h"
#include "mesh/LogicalMeshView.h"
#include "mesh/Meshing.h"

#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace femm {

namespace mesh { class ElementPartition; }

enum class NativeMethod { Ordinary, Linear, Explicit, Implicit, Newton, Hybrid, Lagged, NewtonAMD, NewtonGram };

struct CircuitId {
    std::size_t value;
    friend bool operator<(CircuitId a, CircuitId b) { return a.value < b.value; }
    friend bool operator==(CircuitId a, CircuitId b) { return a.value == b.value; }
};

struct MaterialId {
    std::size_t value;
};

struct AirGapId {
    std::size_t value;
    friend bool operator<(AirGapId a, AirGapId b) { return a.value < b.value; }
};

/** User-authored magnetic model. Mutable access is deliberately limited to AnalysisSession. */
class ModelDefinition {
public:
    /** Transfers exclusive ownership so no caller can bypass session dirty tracking. */
    explicit ModelDefinition(std::unique_ptr<FemmProblem> problem);
    const FemmProblem &problem() const { return *m_problem; }

    CircuitId circuit(const std::string &name) const;
    MaterialId material(const std::string &name) const;
    AirGapId airGap(const std::string &name) const;

private:
    friend class AnalysisSession;
    std::unique_ptr<FemmProblem> m_problem;
};

enum class CircuitConstraintKind {
    PrescribedCurrent,
    PrescribedVoltage,
    OpenCircuit,
    CoupledUnknown
};

struct CircuitConstraint {
    CircuitConstraintKind kind = CircuitConstraintKind::OpenCircuit;
    CComplex value;
};

struct AirGapPosition {
    double innerAngle = 0;
    double outerAngle = 0;
};

struct AcceptedState {
    std::uint64_t modelRevision = 0;
    std::uint64_t parameterRevision = 0;
    double time = 0;
    std::string backendState;
};

/** Inputs which may change between evaluations without changing the physical model. */
struct SolveParameters {
    double frequency = 0;
    double time = 0;
    std::map<CircuitId, CircuitConstraint> circuitConstraints;
    std::map<AirGapId, AirGapPosition> airGapPositions;
    std::shared_ptr<const AcceptedState> initialState;
    bool nativeWarmStart = false;
};

enum class MaterialProperty {
    RelativePermeabilityX,
    RelativePermeabilityY,
    Coercivity,
    Conductivity,
    LaminationType,
    LaminationFill,
    LaminationThickness,
    AppliedCurrentDensity,
    BHCurve
};

struct BHCurve {
    std::vector<double> fluxDensity;
    std::vector<CComplex> fieldStrength;
};

using MaterialPropertyValue = std::variant<double, int, CComplex, BHCurve>;

enum class Dirty : std::uint32_t {
    None = 0,
    ModelIndex = 1u << 0,
    Mesh = 1u << 1,
    PreparedMaterials = 1u << 2,
    PreparedCircuits = 1u << 3,
    AirGapCoupling = 1u << 4,
    Operator = 1u << 5,
    RightHandSide = 1u << 6,
    InitialState = 1u << 7,
    SolveState = 1u << 8,
    NativeWarmStart = 1u << 9,
    MaterialFrames = 1u << 10,
    RegionAssignment = 1u << 11,
    AnnularSeed = 1u << 12, // one validated edit only, deliberately excluded from All
    All = (1u << 12) - 1
};

Dirty operator|(Dirty lhs, Dirty rhs);
Dirty operator&(Dirty lhs, Dirty rhs);

struct PreparedCircuit {
    CircuitId source;
    std::size_t labelIndex;
    int signedTurns;
    CircuitConstraint constraint;
};

/** Mesh keys are value-based. The remaining revisions are scoped to this
 * session and describe inputs, never equality of assembled Newton tangents. */
struct AnalysisIdentities : mesh::MeshIdentities {
    std::uint64_t frames = 0;
    std::uint64_t coupling = 0;
    std::uint64_t coefficients = 0;
    std::uint64_t system = 0;
    std::uint64_t load = 0;
};

/** Disposable solver input. It is recreated from authoritative user data. */
struct PreparedAnalysis {
    std::vector<CMMaterialProp> materials;
    std::vector<PreparedCircuit> circuits;
    std::map<AirGapId, AirGapPosition> airGapPositions;
    double frequency = 0;
    /**
     * Solver-side block labels. When non-empty (instanced sessions) these
     * replace the model's labels for the solver import and PreparedCircuit
     * labelIndex values index this list.
     */
    std::vector<CMBlockLabel> labels;
    AnalysisIdentities identities;
};

struct CircuitPortResult {
    CircuitId id;
    CComplex current;
    CComplex fluxLinkage; ///< Placeholder in FSolverAnalysisBackend; use FPProc for linkage.
    std::optional<CComplex> terminalVoltage;
};

/** Real-valued magnetic vector potential in solver node order. */
struct RealNodalSolution {
    std::vector<double> magneticVectorPotential;
    /** Mesh coordinates in the same (possibly reordered) solver-node order. */
    std::vector<double> x;
    std::vector<double> y;
};

struct RealCircuitPortResult {
    CircuitId id;
    double current = 0;
    double fluxLinkage = 0; ///< Placeholder in FSolverAnalysisBackend; use FPProc for linkage.
    std::optional<double> terminalVoltage;
};

/** Strongly typed result payload for magnetostatic analyses. */
struct RealTrialSolution {
    RealNodalSolution nodal;
    std::vector<RealCircuitPortResult> circuits;
};

struct TrialSolution {
    std::uint64_t id = 0;
    std::uint64_t sessionId = 0;
    std::uint64_t modelRevision = 0;
    std::uint64_t parameterRevision = 0;
    double time = 0;
    std::vector<CircuitPortResult> circuits;
    std::optional<RealTrialSolution> real;
    std::string backendState;
};

/** Cumulative backend work. Optional for non-FSolver adapters. */
struct PreparationWork {
    std::size_t orderings = 0;
    std::size_t imports = 0;
    std::size_t coordinateRefreshes = 0;
    double orderingSeconds = 0.;
};

/** Current mesh storage and last completed operations. A synchronization
 * can reuse all preparation even though the next solve still assembles. */
struct AnalysisDiagnostics {
    enum class Path { None, Conventional, Materialized, Native };
    enum class Placement { None, Unchanged, Committed, Rejected };
    Placement placement = Placement::None;
    mesh::DisplacementQuality quality; ///< Last committed displacement, empty for rigid geometry.
    double validationSeconds = 0.;
    std::size_t storedBytes = 0;
    std::size_t expandedBytes = 0;
    std::size_t views = 0;
    std::size_t materializations = 0;

    struct Synchronization {
        Path path = Path::None;
        Dirty requested = Dirty::None;
        bool reference = false, layout = false, geometry = false, frames = false;
        bool interfaceTopology = false, coupling = false, coefficients = false;
        bool system = false, load = false;
        PreparationWork work; // deltas for this synchronization only
        double seconds = 0.;
    } sync;
    Path lastSolve = Path::None;
    double solveSeconds = 0.; // backend call only
    std::size_t solves = 0;
};

/** Adapter implemented by a concrete field solver; it never receives mutable model state. */
class AnalysisSolverBackend {
public:
    virtual ~AnalysisSolverBackend() = default;
    virtual PreparationWork preparationWork() const { return {}; }
    virtual void configureNativeMethod(NativeMethod, std::shared_ptr<const mesh::ElementPartition>) {
        throw std::logic_error("backend does not support native method selection");
    }
    // A pending placement temporarily hides a solved result. Failed validation
    // restores access. Committed edits permanently invalidate the old field.
    virtual void setGeometryPending(bool) {}
    virtual void invalidateResult() {}
    virtual void synchronize(const ModelDefinition &model,
                             const SolveParameters &parameters,
                             const PreparedAnalysis &prepared,
                             std::shared_ptr<const mesh::SolverMesh> mesh,
                             std::uint64_t meshTopologyIdentity,
                             Dirty rebuilt) = 0;
    virtual TrialSolution solve(const ModelDefinition &model,
                                const SolveParameters &parameters,
                                const PreparedAnalysis &prepared) = 0;

    /**
     * Optional compressed path: receive the canonical logical view instead of a
     * materialised mesh. Backends that do not implement it leave the session's
     * materialised path in place. The default implementation does nothing.
     */
    virtual void synchronizeNative(const ModelDefinition &, const SolveParameters &,
                                   const PreparedAnalysis &,
                                   std::shared_ptr<const mesh::LogicalMeshView>,
                                   const std::vector<std::size_t> &,
                                   const std::map<std::string, std::pair<double, double>> &,
                                   Dirty)
    {
    }
};

} // namespace femm

namespace fmesher { class MesherBackend; }

namespace femm {

class AnalysisSession {
public:
    AnalysisSession(ModelDefinition model, std::shared_ptr<AnalysisSolverBackend> backend);
    AnalysisSession(ModelDefinition model, std::shared_ptr<fmesher::MesherBackend> mesher,
                    std::shared_ptr<AnalysisSolverBackend> backend);
    /** Load v1 tiled JSON with Tangle. Opt into a moving shaft origin
     * for rotor magnetisation functions after template-cache lookup. */
    static std::unique_ptr<AnalysisSession> fromTiledModelFile(
        const std::string &filename, std::shared_ptr<AnalysisSolverBackend> backend,
        const std::string &templateCache = {}, bool rotorFrame = false);

    const ModelDefinition &model() const { return m_model; }
    const SolveParameters &solveParameters() const { return m_parameters; }
    const PreparedAnalysis &prepared() const { return m_prepared; }
    Dirty dirty() const {
        return m_pendingTransforms.empty() ? m_dirty : m_dirty | Dirty::Mesh | Dirty::Operator |
            Dirty::RightHandSide | Dirty::PreparedCircuits | Dirty::SolveState;
    }
    const mesh::MeshingOptions &meshingOptions() const { return m_meshingOptions; }
    const std::vector<mesh::MeshDiagnostic> &meshDiagnostics() const { return m_meshDiagnostics; }
    std::shared_ptr<const mesh::SolverMesh> mesh() const { return m_mesh; }
    std::uint64_t meshTopologyIdentity() const { return m_meshTopologyIdentity; }
    std::size_t meshGenerationCount() const { return m_meshGenerations; }

    /** Name of the selected mesher backend, for diagnostics and tests. */
    const char *mesherBackendName() const;

    // --- Instanced templates -------------------------------------------------
    /** Canonical instanced templates, when instancing is active. */
    const std::optional<mesh::InstancedMesh> &instancedMesh() const { return m_instanced; }
    /** Install canonical templates; the session materialises them lazily. */
    void setInstancedMesh(mesh::InstancedMesh instanced);
    /** Mesh the problem geometry once with Tangle and place rotational instances. */
    void setRotationalInstances(double centerX, double centerY, std::size_t count,
                                double totalAngle);
    /** Stop instancing and return to mesher-driven topology. */
    void clearInstancedMesh();
    /**
     * Solve instanced meshes through the compressed logical view instead of a
     * materialised SolverMesh. The view is rebuilt only when the mesh is dirty;
     * physics changes never re-expand topology. Requires a backend that
     * implements synchronizeNative(); otherwise the materialised path is used.
     */
    void setNativeInstanced(bool enabled);
    bool nativeInstanced() const { return m_nativeInstanced; }
    /** Experimental, session-only opt-in after installing a native mesh.
     * Methods: ordinary, linear, explicit, implicit, newton, hybrid, lagged.
     * Partitions: tiles, panels or global. The latter two require the
     * rotor-side air material name. Re-select ordinary before replacing
     * the mesh or leaving native mode. See docs/native-session-options.md. */
    void setNativeSolver(const std::string &method, const std::string &partition = "tiles",
                         const std::string &rotorAirMaterial = {});
    const std::string &nativeSolver() const { return m_nativeSolver; }
    const std::string &nativePartition() const { return m_nativePartition; }
    /** Number of times the compressed logical view was rebuilt. */
    std::size_t viewGenerationCount() const { return m_viewGenerations; }
    /** Current compressed view, when native instancing is active. */
    const std::shared_ptr<const mesh::LogicalMeshView> &logicalView() const
    {
        return m_logicalView;
    }
    /** An absolute rigid motion uses the member placements at capture time.
     * A group belongs to one installation of the session's instanced mesh. */
    class AssemblyGroup {
        friend class AnalysisSession;
        AssemblyGroup() = default;
        std::uint64_t sessionId = 0;
        std::uint64_t installation = 0;
        std::map<std::size_t, mesh::RigidTransform2D> references;
    };
    AssemblyGroup assemblyGroup(const std::vector<std::size_t> &members) const;
    /** Apply a world-space rotation and translation atomically. Identity
     * restores the captured placements. Finish staged edits before use. */
    void setGroupTransform(const AssemblyGroup &group, const mesh::RigidTransform2D &pose);
    /** Absolute motion from the captured world coordinates. Rotate
     * counterclockwise about the fixed centre, then translate in world
     * axes. Lengths are in metres, independent of model drawing units. */
    struct GroupPose {
        double centerXMetres = 0., centerYMetres = 0.;
        double rotationDegrees = 0.;
        double translationXMetres = 0., translationYMetres = 0.;
    };
    /** Apply a complete pose atomically. An empty pose restores the
     * capture exactly. The circular air-gap centre must stay fixed. */
    void setGroupPose(const AssemblyGroup &group, const GroupPose &pose);
    /** Replace all per-occurrence fields in one validated edit. An empty
     * map restores the current rigid placements. No increments accumulate. */
    void setDisplacements(mesh::Displacements fields);
    /** Replace an undeformed circular coupling by welded P1 air layers.
     * Choose the moving side and initial mechanical angle in degrees. */
    void makeConformingGap(AirGapId, MaterialId, unsigned layers, bool movingOuter = false,
                           double angle = 0., mesh::DisplacementLimits limits = {});
    /** Absolute world translation in metres across a centred annulus. */
    void setAnnularDisplacement(double inner, double outer, double dx, double dy,
                                bool movingOuter = false, bool seed = false,
                                std::optional<double> angle = {});
    /** Stationary and rotating offsets in metres. The rotor is held
     * rigid through rotorRadius. The air reaches zero displacement at
     * fixedRadius, at or inside the inner circular trace. */
    struct RotorMotion {
        double rotorRadius, fixedRadius;
        double staticX = 0., staticY = 0.;
        double dynamicX = 0., dynamicY = 0.;
        // Radial cosine displacement in the drawn rotor frame (metres).
        double radialAmplitude = 0., phaseDegrees = 0.;
        unsigned order = 2;
        /** Strict named options shared by the language bindings. */
        static RotorMotion fromFields(const std::map<std::string, double> &values);
    };
    /** Specify an absolute mechanical position with a stationary stator.
     * Replaces the entire displacement map and both AGE angles. */
    void setEccentricPosition(AirGapId id, const RotorMotion &motion, double mechanicalDegrees);
    /** Stage one placement. Validate all staged welds together at the next
     * mesh preparation or synchronization, so a welded body can move as one. */
    void setInstanceTransform(std::size_t instance, const mesh::RigidTransform2D &transform);
    /** Replace one instance's physics overrides; never changes topology. */
    void setInstanceRegionOverrides(std::size_t instance,
                                    std::vector<mesh::InstanceRegionOverride> overrides);
    /** Append one physics override to an instance; never changes topology. */
    void addInstanceRegionOverride(std::size_t instance,
                                   const mesh::InstanceRegionOverride &override);
    /** Identity of the canonical template meshes and their seams. */
    std::uint64_t templateTopologyIdentity() const { return m_templateTopologyIdentity; }
    /** Identity of the instance transforms and seam connections. */
    std::uint64_t instanceLayoutIdentity() const { return m_instanceLayoutIdentity; }
    /** Number of times the canonical templates were materialised. */
    std::size_t materializationCount() const { return m_materializationCount; }
    /** Local-to-global maps for the current materialisation. */
    const mesh::InstancingProvenance &instancingProvenance() const { return m_instancingProvenance; }
    /**
     * First solver-label index of each instance, followed by the total label
     * count. Entry i is exactly the base added to an instance's template
     * region attributes when the materialised mesh is remapped, so a native
     * consumer can resolve per-instance labels from a LogicalMeshView.
     */
    std::vector<std::size_t> instanceLabelBases() const;
    /** Current air-gap angles keyed by boundary name, for native AGE assembly. */
    std::map<std::string, std::pair<double, double>> airGapPositioning() const;
    /** Provenance of a global element, when instancing is active. */
    std::optional<mesh::ElementProvenance> elementProvenance(std::size_t globalElement) const;
    /** Provenance of a global node, when instancing is active. */
    std::optional<mesh::NodeProvenance> nodeProvenance(std::size_t globalNode) const;
    /** Global elements belonging to one instance, for selection and attribution. */
    std::vector<mesh::MeshIndex> elementsForInstance(std::size_t instanceIndex) const;
    /** Global nodes belonging to one instance. */
    std::vector<mesh::MeshIndex> nodesForInstance(std::size_t instanceIndex) const;

    /** Select a mesher. The currently owned mesh is discarded. */
    void setMesher(std::shared_ptr<fmesher::MesherBackend> mesher);
    /** Change controls used for the next mesh. */
    void setMeshingOptions(const mesh::MeshingOptions &options);
    /** Return the current immutable mesh, creating it when necessary. */
    std::shared_ptr<const mesh::SolverMesh> ensureMesh();
    /** Prepare the selected mesh representation and return its element count. */
    std::size_t prepareMesh();

    void setCircuitCurrent(CircuitId id, CComplex current);
    void setCircuitVoltage(CircuitId id, CComplex voltage);
    void setCircuitOpen(CircuitId id);
    void setCircuitCoupled(CircuitId id);
    void setAirGapAngle(AirGapId id, double innerAngle, double outerAngle);
    void setFrequency(double frequency);
    void setTime(double time);
    /** Opt into reuse of the last converged field for native planar nonlinear solves. */
    void setNativeWarmStart(bool enabled);
    void setInitialState(std::shared_ptr<const AcceptedState> state);
    void setMaterialProperty(MaterialId id, MaterialProperty property,
                             const MaterialPropertyValue &value);

    /** Apply several changes atomically and coalesce their invalidations. */
    void updateSolveParameters(const std::function<void(SolveParameters &)> &update);

    /** Native expandedBytes is zero unless requested. Counting all unique
     * edges requires a temporary set proportional to the logical mesh. */
    AnalysisDiagnostics diagnostics(bool includeExpanded = false) const;
    void synchronize();
    TrialSolution solve();
    void validateTrial(const TrialSolution &solution) const;
    std::shared_ptr<const AcceptedState> acceptSolution(const TrialSolution &solution);

private:
    void requireCircuit(CircuitId id) const;
    void requireAirGap(AirGapId id) const;
    void invalidate(Dirty dirty);
    std::string m_nativeSolver = "ordinary", m_nativePartition = "tiles";
    AnalysisDiagnostics m_diagnostics;
    void synchronizeInputs();
    std::shared_ptr<const mesh::LogicalMeshView> validatePlacement(const mesh::InstancedMesh &mesh);
    void commitTransforms();
    void meshEdited(Dirty extra, std::shared_ptr<const mesh::LogicalMeshView> validated = {});
    void prepareIdentities(PreparedAnalysis &, const mesh::MeshIdentities &, Dirty) const;
    void rebuildMaterials(PreparedAnalysis &candidate) const;
    void rebuildCircuits(PreparedAnalysis &candidate) const;
    std::shared_ptr<const mesh::SolverMesh> ensureInstancedMesh();
    std::shared_ptr<const mesh::LogicalMeshView> ensureInstancedView();
    /** Build per-instance solver labels and circuit entries from overrides. */
    void rebuildInstancedPrepared(PreparedAnalysis &candidate) const;
    /** Copy a canonical materialised mesh, remapping region attributes per instance. */
    mesh::SolverMesh remapInstancedRegions(const mesh::SolverMesh &canonical) const;
    /** Non-hole label count for one template (instanced prototypes or model). */
    std::size_t templateLabelCountFor(std::size_t templateIndex) const;
    /** Physics prototypes for one template plus their override source keys. */
    void templateLabelsFor(std::size_t templateIndex, std::vector<CMBlockLabel> &labels,
                           std::vector<std::size_t> &sourceIndices) const;

    ModelDefinition m_model;
    SolveParameters m_parameters;
    PreparedAnalysis m_prepared;
    std::shared_ptr<AnalysisSolverBackend> m_backend;
    std::shared_ptr<fmesher::MesherBackend> m_mesher;
    mesh::MeshingOptions m_meshingOptions;
    std::shared_ptr<const mesh::SolverMesh> m_mesh;
    std::vector<mesh::MeshDiagnostic> m_meshDiagnostics;
    std::uint64_t m_meshTopologyIdentity = 0;
    std::size_t m_meshGenerations = 0;
    std::optional<mesh::InstancedMesh> m_instanced;
    // Rebuild only the connecting strip on an angular change. Keep the
    // original placements so neither translation nor rotation accumulates.
    struct GapReference {
        AirGapId boundary;
        MaterialId air;
        unsigned layers;
        bool movingOuter;
        double angle;
        mesh::AirGapCoupling coupling;
        std::vector<mesh::RigidTransform2D> transforms;
    };
    std::optional<GapReference> m_gapReference;
    void buildStrip(mesh::InstancedMesh &, const GapReference &) const;
    void checkAnnularAir(const mesh::InstancedMesh &, double inner, double outer) const;
    std::uint64_t m_installation = 0;
    std::map<std::size_t, mesh::RigidTransform2D> m_pendingTransforms;
    mesh::MeshIdentities m_materializedKeys;
    bool m_nativeInstanced = false;
    std::shared_ptr<const mesh::LogicalMeshView> m_logicalView;
    std::size_t m_viewGenerations = 0;
    std::shared_ptr<const mesh::SolverMesh> m_canonicalMesh;
    mesh::InstancingProvenance m_instancingProvenance;
    std::uint64_t m_templateTopologyIdentity = 0;
    std::uint64_t m_instanceLayoutIdentity = 0;
    std::size_t m_materializationCount = 0;
    Dirty m_dirty = Dirty::All;
    std::uint64_t m_modelRevision = 1;
    std::uint64_t m_parameterRevision = 1;
    std::uint64_t m_nextSolutionId = 1;
    std::uint64_t m_sessionId = 0;
};

} // namespace femm

#endif
