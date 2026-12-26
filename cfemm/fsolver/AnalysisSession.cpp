#include "AnalysisSession.h"

#include "CBoundaryProp.h"
#include "CBlockLabel.h"
#include "CCircuit.h"
#include "CMaterialProp.h"
#include "MesherBackend.h"
#include "mesh/ElementPartition.h"
#include "TangleMesherBackend.h"
#include "TiledModelJson.h"
#include "TiledModelMesher.h"
#include "TriangleMesherBackend.h"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <atomic>
#include <limits>
#include <numeric>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace femm {
namespace {

std::atomic<std::uint64_t> nextSessionId{1};

std::shared_ptr<fmesher::MesherBackend> makeDefaultMesher()
{
    // Tangle is the tested production default for sessions. Triangle remains
    // available through explicit injection for compatibility and baselines.
    return std::make_shared<fmesher::TangleMesherBackend>();
}

std::uint32_t bits(Dirty value) { return static_cast<std::uint32_t>(value); }
bool has(Dirty value, Dirty flag) { return bits(value & flag) != 0; }

bool sameComplex(const CComplex &lhs, const CComplex &rhs)
{
    return lhs.re == rhs.re && lhs.im == rhs.im;
}

bool sameConstraints(const std::map<CircuitId, CircuitConstraint> &lhs,
                     const std::map<CircuitId, CircuitConstraint> &rhs)
{
    if (lhs.size() != rhs.size())
        return false;
    auto lit = lhs.begin();
    auto rit = rhs.begin();
    for (; lit != lhs.end(); ++lit, ++rit) {
        if (!(lit->first == rit->first) || lit->second.kind != rit->second.kind ||
            !sameComplex(lit->second.value, rit->second.value))
            return false;
    }
    return true;
}

bool sameAirGaps(const std::map<AirGapId, AirGapPosition> &lhs,
                 const std::map<AirGapId, AirGapPosition> &rhs)
{
    if (lhs.size() != rhs.size())
        return false;
    auto lit = lhs.begin();
    auto rit = rhs.begin();
    for (; lit != lhs.end(); ++lit, ++rit) {
        if (lit->first.value != rit->first.value ||
            lit->second.innerAngle != rit->second.innerAngle ||
            lit->second.outerAngle != rit->second.outerAngle)
            return false;
    }
    return true;
}

template<typename T>
const T &as(const MaterialPropertyValue &value, const char *description)
{
    const auto *typed = std::get_if<T>(&value);
    if (!typed)
        throw std::invalid_argument(std::string("wrong value type for ") + description);
    return *typed;
}

} // namespace

Dirty operator|(Dirty lhs, Dirty rhs)
{
    return static_cast<Dirty>(bits(lhs) | bits(rhs));
}

Dirty operator&(Dirty lhs, Dirty rhs)
{
    return static_cast<Dirty>(bits(lhs) & bits(rhs));
}

ModelDefinition::ModelDefinition(std::unique_ptr<FemmProblem> problem)
    : m_problem(std::move(problem))
{
    if (!m_problem || m_problem->filetype != FileType::MagneticsFile)
        throw std::invalid_argument("ModelDefinition requires a magnetic FemmProblem");
    m_problem->updateBlockMap();
    m_problem->updateCircuitMap();
    m_problem->updateLineMap();
}

CircuitId ModelDefinition::circuit(const std::string &name) const
{
    const auto found = m_problem->circuitMap.find(name);
    if (found == m_problem->circuitMap.end())
        throw std::out_of_range("unknown circuit: " + name);
    return {static_cast<std::size_t>(found->second)};
}

MaterialId ModelDefinition::material(const std::string &name) const
{
    const auto found = m_problem->blockMap.find(name);
    if (found == m_problem->blockMap.end())
        throw std::out_of_range("unknown material: " + name);
    return {static_cast<std::size_t>(found->second)};
}

AirGapId ModelDefinition::airGap(const std::string &name) const
{
    const auto found = m_problem->lineMap.find(name);
    if (found == m_problem->lineMap.end())
        throw std::out_of_range("unknown boundary: " + name);
    const auto id = static_cast<std::size_t>(found->second);
    const auto *boundary = dynamic_cast<const CMBoundaryProp *>(m_problem->lineproplist[id].get());
    if (!boundary || (boundary->BdryFormat != 6 && boundary->BdryFormat != 7))
        throw std::invalid_argument("boundary is not an air-gap element: " + name);
    return {id};
}

AnalysisSession::AnalysisSession(ModelDefinition model, std::shared_ptr<AnalysisSolverBackend> backend)
    : m_model(std::move(model)), m_backend(std::move(backend)),
      m_mesher(makeDefaultMesher()),
      m_sessionId(nextSessionId.fetch_add(1))
{
    if (!m_backend)
        throw std::invalid_argument("AnalysisSession requires a solver backend");
    m_parameters.frequency = m_model.problem().Frequency;
    m_nativeInstanced = m_model.problem().NativeInstanced;
    m_parameters.nativeWarmStart = m_model.problem().NativeWarmStart;

    for (std::size_t i = 0; i < m_model.problem().circproplist.size(); ++i) {
        const auto *circuit = dynamic_cast<const CMCircuit *>(m_model.problem().circproplist[i].get());
        if (!circuit)
            throw std::invalid_argument("magnetic model contains a non-magnetic circuit");
        m_parameters.circuitConstraints[{i}] = {CircuitConstraintKind::PrescribedCurrent,
                                                circuit->Amps};
    }
    for (std::size_t i = 0; i < m_model.problem().lineproplist.size(); ++i) {
        const auto *boundary = dynamic_cast<const CMBoundaryProp *>(m_model.problem().lineproplist[i].get());
        if (boundary && (boundary->BdryFormat == 6 || boundary->BdryFormat == 7))
            m_parameters.airGapPositions[{i}] = {boundary->InnerAngle, boundary->OuterAngle};
    }
}

AnalysisSession::AnalysisSession(ModelDefinition model,
                                 std::shared_ptr<fmesher::MesherBackend> mesher,
                                 std::shared_ptr<AnalysisSolverBackend> backend)
    : AnalysisSession(std::move(model), std::move(backend))
{
    setMesher(std::move(mesher));
}

const char *AnalysisSession::mesherBackendName() const
{
    return m_mesher ? m_mesher->name() : "none";
}

void AnalysisSession::setMesher(std::shared_ptr<fmesher::MesherBackend> mesher)
{
    if (!mesher)
        throw std::invalid_argument("AnalysisSession requires a mesher backend");
    if (m_mesher == mesher)
        return;
    m_mesher = std::move(mesher);
    m_mesh.reset();
    m_meshDiagnostics.clear();
    ++m_parameterRevision;
    invalidate(Dirty::Mesh | Dirty::Operator | Dirty::RightHandSide);
}

void AnalysisSession::setMeshingOptions(const mesh::MeshingOptions &options)
{
    if (!std::isfinite(options.minimumAngleDegrees) || options.minimumAngleDegrees < 0 ||
        !std::isfinite(options.defaultElementSize) || options.defaultElementSize < 0)
        throw std::invalid_argument("meshing sizes and angles must be finite and nonnegative");
    m_meshingOptions = options;
    m_mesh.reset();
    m_meshDiagnostics.clear();
    ++m_parameterRevision;
    invalidate(Dirty::Mesh | Dirty::Operator | Dirty::RightHandSide);
}

std::shared_ptr<const mesh::SolverMesh> AnalysisSession::ensureMesh()
{
    commitTransforms();
    if (m_instanced)
        return ensureInstancedMesh();
    if (m_mesh && !has(m_dirty, Dirty::Mesh))
        return m_mesh;
    if (!m_mesher)
        throw std::logic_error("no mesher backend selected");

    bool periodic = false;
    for (const auto &property : m_model.problem().lineproplist) {
        if (property && property->isPeriodic()) {
            periodic = true;
            break;
        }
    }
    auto result = m_mesher->mesh(*m_model.m_problem, periodic, m_meshingOptions);
    ++m_meshGenerations;
    m_meshDiagnostics = std::move(result.diagnostics);
    if (!result.succeeded())
        throw std::runtime_error("meshing failed");

    m_mesh = std::make_shared<const mesh::SolverMesh>(std::move(result.mesh));
    // Instanced mode can replace or reset the old topology token.
    m_meshTopologyIdentity = m_meshGenerations;
    m_materializedKeys = {};
    m_materializedKeys.reference = m_materializedKeys.geometry = m_meshTopologyIdentity;
    m_dirty = static_cast<Dirty>(bits(m_dirty) & ~bits(Dirty::Mesh));
    return m_mesh;
}

std::unique_ptr<AnalysisSession> AnalysisSession::fromTiledModelFile(
    const std::string &filename, std::shared_ptr<AnalysisSolverBackend> backend,
    const std::string &templateCache, bool rotorFrame)
{
    std::ifstream input(filename);
    if (!input)
        throw std::runtime_error("could not open tiled model: " + filename);
    std::ostringstream buffer;
    buffer << input.rdbuf();

    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> errors;
    if (!tiled::loadTiledModelJson(buffer.str(), model, errors))
        throw std::runtime_error("could not parse tiled model: " +
                                 (errors.empty() ? filename : errors.front().message));
    const auto validation = tiled::validateTiledModel(model);
    if (!validation.succeeded())
        throw std::runtime_error("invalid tiled model: " + validation.diagnostics.front().message);

    fmesher::TangleMesherBackend mesher;
    auto meshed = templateCache.empty() ? fmesher::meshTiledModel(model, mesher)
                                        : fmesher::meshTiledModelCached(model, mesher, templateCache);
    if (!meshed.ok)
        throw std::runtime_error("could not mesh tiled model: " +
                                 (meshed.diagnostics.empty() ? filename
                                                             : meshed.diagnostics.front().message));

    // Apply only to this copy, after cache loading. K6 expressions keep
    // world-parallel axes and evaluate relative to the moving shaft.
    if (rotorFrame) {
        if (meshed.instanced.airGapCouplings.size() != 1)
            throw std::invalid_argument("rotor frame requires one circular coupling");
        const auto &gap = meshed.instanced.airGapCouplings.front();
        bool found = false;
        for (auto &label : meshed.instanced.templateLabels.at(gap.innerTemplate)) {
            if (label.MagDirFctn.empty()) continue;
            label.magnetisationOriginMetres = CComplex(gap.centerXMetres, gap.centerYMetres);
            found = true;
        }
        if (!found)
            throw std::invalid_argument("no rotor magnetisation functions for rotor frame");
    }

    // The session holds the shared properties. Its geometry comes from the tiles.
    auto problem = tiled::buildTileProblem(model, 0);
    problem->nodelist.clear();
    problem->linelist.clear();
    problem->arclist.clear();
    problem->labellist.clear();
    problem->pathName.clear();
    auto session = std::make_unique<AnalysisSession>(
        ModelDefinition(std::move(problem)), std::move(backend));
    session->setInstancedMesh(std::move(meshed.instanced));
    return session;
}

std::size_t AnalysisSession::prepareMesh()
{
    commitTransforms();
    if (m_instanced && m_nativeInstanced)
        return ensureInstancedView()->elementCount();
    return ensureMesh()->elements.size();
}

void AnalysisSession::setRotationalInstances(double centerX, double centerY,
                                             std::size_t count, double totalAngle)
{
    if (count == 0)
        throw std::invalid_argument("instance count must be a positive integer");
    mesh::MeshingRequest request;
    mesh::TemplateRequest tile;
    tile.centerXMetres = centerX;
    tile.centerYMetres = centerY;
    tile.instanceCount = count;
    tile.totalAngleDegrees = totalAngle;
    request.templates.push_back(tile);
    fmesher::TangleMesherBackend mesher;
    auto result = mesher.mesh(*m_model.m_problem, request);
    if (!result.succeeded() || !result.instancedTemplates)
        throw std::runtime_error("could not build rotational instances");
    setInstancedMesh(std::move(*result.instancedTemplates));
}

using SessionClock = std::chrono::steady_clock;

static double secondsSince(SessionClock::time_point start)
{
    return std::chrono::duration<double>(SessionClock::now() - start).count();
}

static std::shared_ptr<const mesh::LogicalMeshView> checkedPlacement(const mesh::InstancedMesh &mesh)
{
    std::vector<mesh::MaterializationDiagnostic> errors;
    auto view = std::make_shared<mesh::LogicalMeshView>(mesh::LogicalMeshView::build(mesh, errors));
    if (!view->valid())
        throw std::runtime_error("invalid instance placement: " +
                                 (errors.empty() ? std::string("invalid mesh") : errors.front().message));
    if (!mesh.displacements.empty())
        return view; // The shared snapshot already checked the entire displaced geometry.
    // A finite transform can still overflow or collapse a triangle, including
    // at the canonical coordinate of a weld. Match the materializer's test.
    for (std::size_t i = 0; i < view->elementCount(); ++i) {
        double x[3], y[3];
        view->elementCoordinates(i, x, y);
        const double area = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]);
        if (!(area > 0.) || !std::isfinite(area))
            throw std::runtime_error("invalid placed triangle " + std::to_string(i));
    }
    return view;
}

std::shared_ptr<const mesh::LogicalMeshView> AnalysisSession::validatePlacement(
    const mesh::InstancedMesh &mesh)
{
    const auto start = SessionClock::now();
    try {
        auto view = checkedPlacement(mesh);
        m_diagnostics.validationSeconds = secondsSince(start);
        m_diagnostics.placement = AnalysisDiagnostics::Placement::Committed;
        return view;
    } catch (...) {
        m_diagnostics.validationSeconds = secondsSince(start);
        m_diagnostics.placement = AnalysisDiagnostics::Placement::Rejected;
        throw;
    }
}

void AnalysisSession::meshEdited(Dirty extra, std::shared_ptr<const mesh::LogicalMeshView> validated)
{
    m_dirty = static_cast<Dirty>(bits(m_dirty) & ~bits(Dirty::AnnularSeed));
    m_diagnostics.quality = validated ? validated->coordinates().quality() : mesh::DisplacementQuality{};
    m_pendingTransforms.clear();
    m_backend->setGeometryPending(false);
    m_logicalView.reset();
    m_canonicalMesh.reset();
    m_instancingProvenance = {};
    m_templateTopologyIdentity = 0;
    m_instanceLayoutIdentity = 0;
    m_mesh.reset();
    m_meshDiagnostics.clear();
    m_parameters.initialState.reset();
    ++m_modelRevision;
    invalidate(extra | Dirty::Mesh | Dirty::PreparedCircuits | Dirty::Operator | Dirty::RightHandSide);
    if (validated && m_nativeInstanced) {
        m_logicalView = std::move(validated);
        ++m_viewGenerations;
        m_templateTopologyIdentity = mesh::templateTopologyIdentity(*m_instanced);
        m_instanceLayoutIdentity = mesh::instanceLayoutIdentity(*m_instanced);
        m_dirty = static_cast<Dirty>(bits(m_dirty) & ~bits(Dirty::Mesh));
    }
}

void AnalysisSession::setInstancedMesh(mesh::InstancedMesh instanced)
{
    if (m_nativeSolver != "ordinary")
        throw std::logic_error("select ordinary before replacing or disabling the native mesh");
    // Initial installation stays lazy. Check replacements before discarding
    // the active mesh, accepted revision or postprocessing geometry.
    auto validated = m_instanced || m_mesh || !instanced.displacements.empty()
                         ? validatePlacement(instanced) : nullptr;
    if (!validated) {
        m_diagnostics.placement = AnalysisDiagnostics::Placement::None;
        m_diagnostics.validationSeconds = 0.;
    }
    m_gapReference.reset();
    m_instanced = std::move(instanced);
    ++m_installation;
    meshEdited(Dirty::RegionAssignment | Dirty::MaterialFrames, std::move(validated));
}

void AnalysisSession::clearInstancedMesh()
{
    if (!m_instanced)
        return;
    if (m_nativeSolver != "ordinary")
        throw std::logic_error("select ordinary before replacing or disabling the native mesh");
    m_gapReference.reset();
    m_instanced.reset();
    ++m_installation;
    meshEdited(Dirty::RegionAssignment | Dirty::MaterialFrames);
}

static bool samePlacement(const mesh::RigidTransform2D &a, const mesh::RigidTransform2D &b)
{
    return a.rotationDegrees == b.rotationDegrees && a.reflectY == b.reflectY &&
           a.translationXMetres == b.translationXMetres && a.translationYMetres == b.translationYMetres;
}

AnalysisSession::AssemblyGroup AnalysisSession::assemblyGroup(
    const std::vector<std::size_t> &members) const
{
    if (!m_pendingTransforms.empty())
        throw std::logic_error("finish staged placements before capturing a group");
    if (!m_instanced || members.empty())
        throw std::invalid_argument("assembly group requires instanced mesh members");
    AssemblyGroup group;
    group.sessionId = m_sessionId;
    group.installation = m_installation;
    for (const auto i : members) {
        const auto &instance = m_instanced->instances.at(i);
        if (!group.references.emplace(i, instance.transform).second)
            throw std::invalid_argument("duplicate assembly group member");
    }
    return group;
}

void AnalysisSession::setGroupPose(const AssemblyGroup &group, const GroupPose &pose)
{
    if (!std::isfinite(pose.centerXMetres) || !std::isfinite(pose.centerYMetres) ||
        !std::isfinite(pose.rotationDegrees) || !std::isfinite(pose.translationXMetres) ||
        !std::isfinite(pose.translationYMetres)) {
        m_diagnostics.placement = AnalysisDiagnostics::Placement::Rejected;
        m_diagnostics.validationSeconds = 0.;
        throw std::invalid_argument("group pose requires a finite centre, rotation and translation");
    }

    // Reduce before computing the pivot offset. Whole turns must restore
    // the capture without a residual translation or a spurious frame edit.
    double angle = std::remainder(pose.rotationDegrees, 360.);
    if (angle == -180.)
        angle = 180.;
    auto motion = mesh::RigidTransform2D::rotationAbout(pose.centerXMetres, pose.centerYMetres, angle);
    motion.translationXMetres += pose.translationXMetres;
    motion.translationYMetres += pose.translationYMetres;
    setGroupTransform(group, motion);
}

void AnalysisSession::setGroupTransform(const AssemblyGroup &group, const mesh::RigidTransform2D &pose)
{
    m_diagnostics.placement = AnalysisDiagnostics::Placement::Rejected;
    m_diagnostics.validationSeconds = 0.;
    if (!m_pendingTransforms.empty())
        throw std::logic_error("finish staged placements before moving a group");
    if (!m_instanced || group.sessionId != m_sessionId || group.installation != m_installation ||
        group.references.empty())
        throw std::invalid_argument("assembly group does not belong to this mesh");
    if (!pose.isFinite() || pose.reflectY)
        throw std::invalid_argument("group motion requires a finite rotation and translation");

    // Build all edits locally. Only a complete candidate may enter the
    // existing weld, marker and triangle validation transaction.
    decltype(m_pendingTransforms) edits;
    for (const auto &entry : group.references) {
        const auto &member = m_instanced->instances.at(entry.first);
        for (const auto &gap : m_instanced->airGapCouplings) {
            if (member.templateIndex != gap.innerTemplate && member.templateIndex != gap.outerTemplate)
                continue;
            const auto concentric = mesh::RigidTransform2D::rotationAbout(
                gap.centerXMetres, gap.centerYMetres, pose.rotationDegrees);
            if (!samePlacement(pose, concentric))
                throw std::invalid_argument("group motion must preserve the circular air gap centre");
        }
        const auto &reference = entry.second;
        auto placed = reference;
        if (pose.rotationDegrees != 0.) {
            placed.rotationDegrees += pose.rotationDegrees;
            pose.applyPoint(reference.translationXMetres, reference.translationYMetres,
                            placed.translationXMetres, placed.translationYMetres);
        } else {
            // Preserve untouched placement bits (including signed zeros)
            // for orientation reuse and exact restoration of the capture.
            if (pose.translationXMetres != 0.)
                placed.translationXMetres += pose.translationXMetres;
            if (pose.translationYMetres != 0.)
                placed.translationYMetres += pose.translationYMetres;
        }
        if (!placed.isFinite())
            throw std::invalid_argument("non-finite group placement");
        if (!samePlacement(member.transform, placed))
            edits.emplace(entry.first, placed);
    }
    if (edits.empty())
        m_diagnostics.placement = AnalysisDiagnostics::Placement::Unchanged;
    m_pendingTransforms.swap(edits);
    commitTransforms();
}

static bool isGapAir(const CMMaterialProp &material)
{
    return material.mu_x == 1. && material.mu_y == 1. && !material.BHpoints &&
           !material.H_c && !material.J.re && !material.J.im && !material.LamType &&
           material.LamFill == 1. && !material.Cduct;
}

void AnalysisSession::makeConformingGap(AirGapId id, MaterialId air, unsigned layers,
                                         bool movingOuter, double angle,
                                         mesh::DisplacementLimits limits)
{
    using namespace mesh;
    m_diagnostics.placement = AnalysisDiagnostics::Placement::Rejected;
    m_diagnostics.validationSeconds = 0.;
    requireAirGap(id);
    if (!m_instanced || !m_pendingTransforms.empty() || !m_instanced->displacements.empty() ||
        m_instanced->airGapCouplings.size() != 1 || !m_instanced->periodicClosures.empty() ||
        m_parameters.frequency != 0. || m_model.problem().problemType != PLANAR)
        throw std::invalid_argument("bridge requires an undeformed full planar static ring");
    const auto gap = m_instanced->airGapCouplings.front();
    const auto &problem = m_model.problem();
    const auto &material = dynamic_cast<const CMMaterialProp &>(*problem.blockproplist.at(air.value));
    if (!isGapAir(material))
        throw std::invalid_argument("bridge requires linear current-free unit-permeability air");
    const auto &pose = m_parameters.airGapPositions.at(id);
    if (problem.lineproplist.at(id.value)->BdryName != gap.boundaryName ||
        gap.periodicity != SolverMesh::Periodicity::Periodic ||
        std::abs(gap.totalArcLengthDegrees - 360.) > 1.e-8 ||
        gap.centerXMetres || gap.centerYMetres || pose.innerAngle || pose.outerAngle ||
        !std::isfinite(angle) || layers < 1 || layers > 256)
        throw std::invalid_argument("expected a centred 360 degree periodic gap at zero pose and 1..256 layers");

    GapReference reference{id,air,layers,movingOuter,angle,gap,{}};
    for (const auto &instance : m_instanced->instances)
        reference.transforms.push_back(instance.transform);
    auto candidate = *m_instanced;
    candidate.displacementLimits = limits;
    buildStrip(candidate,reference);
    // Even at zero displacement require the full overlap and quality tests.
    candidate.displacements.emplace(0,Displacement2D{});
    setInstancedMesh(std::move(candidate));
    m_gapReference = std::move(reference);
}

void AnalysisSession::buildStrip(mesh::InstancedMesh &m, const GapReference &reference) const
{
    using namespace mesh;
    const auto &[id,air,layers,movingOuter,angle,gap,transforms] = reference;
    const auto &problem = m_model.problem();
    const auto &material = *problem.blockproplist.at(air.value);
    if (m.templates.size() != m.templateLabels.size() || m.instances.size() != transforms.size())
        throw std::invalid_argument("bridge requires labelled annular templates");
    for (std::size_t i=0; i<m.instances.size(); ++i)
        m.instances[i].transform = transforms[i];
    const auto source = checkedPlacement(m);
    MeshIndex count = 0, outside = 0;
    for (const auto &instance : m.instances) {
        const auto t = instance.templateIndex;
        if (t == gap.innerTemplate)
            count += m.templates.at(t).seams.at(gap.innerSeam).orderedNodes.size()-1;
        else if (t == gap.outerTemplate)
            outside += m.templates.at(t).seams.at(gap.outerSeam).orderedNodes.size()-1;
        else throw std::invalid_argument("bridge requires two complete annular assemblies");
    }
    if (count < 3 || count != outside || count > std::numeric_limits<MeshIndex>::max()/(layers+1))
        throw std::invalid_argument("bridge requires matching circular trace counts");
    const double turn = 2.*std::acos(-1.);
    const auto moving = movingOuter ? gap.outerTemplate : gap.innerTemplate;
    const double rotation = std::remainder(angle,360.);
    const double radians = rotation*turn/360.;
    const double c = std::cos(radians), s = std::sin(radians);
    const auto first = [&](std::size_t t, std::size_t seam) {
        for (std::size_t i = 0; i < m.instances.size(); ++i) {
            if (m.instances[i].templateIndex != t) continue;
            const auto n = m.templates[t].seams[seam].orderedNodes.front();
            double x, y;
            source->nodeCoordinates(source->nodeFor(i,n),x,y);
            return std::atan2(y,x) + (t == moving ? radians : 0.);
        }
        throw std::invalid_argument("missing gap trace");
    };
    // Pair columns by nearest pitch. Round the relative phase once to
    // avoid inconsistent half-pitch decisions at individual vertices.
    const auto loAngle = first(gap.innerTemplate,gap.innerSeam);
    const auto hiAngle = first(gap.outerTemplate,gap.outerSeam);
    const double step = turn/count;
    const auto shift = std::llround((hiAngle-loAngle)/step);
    MeshTemplate bridge;
    MeshInstance band;
    band.templateIndex = m.templates.size();
    auto &a = bridge.localMesh;
    a.nodes.resize(count*(layers+1));
    std::vector<MeshIndex> seen(2*count, InvalidMeshIndex);
    for (std::size_t i = 0; i < m.instances.size(); ++i) {
        auto &instance = m.instances[i];
        const auto t = instance.templateIndex;
        const bool inner = t == gap.innerTemplate;
        const auto side = inner ? gap.innerSeam : gap.outerSeam;
        TemplateSeam seam{"bridge" + std::to_string(i), {}};
        if (t == moving) {
            auto &tr = instance.transform;
            const double x = tr.translationXMetres, y = tr.translationYMetres;
            tr.translationXMetres = c*x-s*y;
            tr.translationYMetres = s*x+c*y;
            tr.rotationDegrees += rotation;
        }
        for (auto local : m.templates.at(t).seams.at(side).orderedNodes) {
            const auto global = source->nodeFor(i,local);
            double x, y;
            source->nodeCoordinates(global,x,y);
            if (t == moving) {
                const double u = x;
                x = c*u-s*y;
                y = s*u+c*y;
            }
            const double phase = std::atan2(y,x)-(inner ? loAngle : hiAngle);
            const auto j = std::llround(phase/step);
            const double radius = inner ? gap.innerRadiusMetres : gap.outerRadiusMetres;
            if (std::abs(phase-j*step)*radius > InstancedMeshWeldToleranceMetres ||
                std::abs(std::hypot(x,y)-radius) > InstancedMeshWeldToleranceMetres)
                throw std::invalid_argument("expected uniformly spaced circular traces");
            const MeshIndex column = (j+(inner ? 0 : shift)+4LL*static_cast<long long>(count))%count;
            auto &previous = seen[column+(inner ? 0 : count)];
            if (previous != InvalidMeshIndex && previous != global)
                throw std::invalid_argument("nonmatching or nonuniform circular trace");
            previous = global;
            const MeshIndex node = column + (inner ? 0 : count*layers);
            a.nodes.at(node) = {x,y};
            seam.orderedNodes.push_back(node);
        }
        band.seamConnections.push_back({bridge.seams.size(), i, side});
        bridge.seams.push_back(std::move(seam));
    }
    if (std::find(seen.begin(),seen.end(),InvalidMeshIndex) != seen.end())
        throw std::invalid_argument("incomplete circular trace");
    for (MeshIndex j = 0; j < count; ++j) {
        const auto lo = a.nodes[j], hi = a.nodes[j + layers * count];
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
    // Interior edges must no longer carry the sliding or welded seam markers.
    for (auto &t : m.templates)
        for (auto &edge : t.localMesh.edges)
            if (edge.boundaryMarker <= -2) {
                const auto index = std::size_t(-2-edge.boundaryMarker);
                const auto type = dynamic_cast<const CMBoundaryProp &>(*problem.lineproplist.at(index)).BdryFormat;
                if (index == id.value || type == 4) edge.boundaryMarker = 0;
            }
    for (auto &label : m.templateLabels.at(moving))
        if (!label.MagDirFctn.empty() && !label.magnetisationOriginMetres)
            label.magnetisationOriginMetres = CComplex(0.,0.);
    CMBlockLabel label;
    label.x = (gap.innerRadiusMetres+gap.outerRadiusMetres)/(2.*LengthConvMeters[problem.LengthUnits]);
    label.y = 0.;
    label.BlockType = air.value;
    label.BlockTypeName = material.BlockName;
    label.InCircuit = -1;
    m.templates.push_back(std::move(bridge));
    m.instances.push_back(std::move(band));
    m.templateLabels.push_back({label});
    m.airGapCouplings.clear();
}

// Guard against accidentally stretching a pole, winding or magnet. The
// single-valued radial map must give the same translation at all three
// vertices of every non-air triangle. Radii are reference coordinates.
void AnalysisSession::checkAnnularAir(const mesh::InstancedMesh &m, double inner, double outer) const
{
    const auto &problem = m_model.problem();
    for (const auto &instance : m.instances) {
        const auto t = instance.templateIndex;
        const auto &local = m.templates.at(t).localMesh;
        std::vector<CMBlockLabel> labels;
        std::vector<std::size_t> sources;
        templateLabelsFor(t,labels,sources);
        std::vector<bool> solid;
        for (const auto &label : labels) {
            const auto &mat = dynamic_cast<const CMMaterialProp &>(*problem.blockproplist.at(label.BlockType));
            solid.push_back(!isGapAir(mat) || label.InCircuit >= 0);
        }
        for (const auto &override : instance.regionOverrides)
            if (override.circuit)
                for (std::size_t j=0; j<sources.size(); ++j)
                    if (sources[j] == override.sourceBlockLabel) solid[j] = true;
        for (const auto &element : local.elements) {
            if (!solid.at(element.regionAttribute-1)) continue;
            bool inside = true, outside = true;
            for (auto n : element.nodes) {
                const auto &node = local.nodes[n];
                double x, y;
                instance.transform.applyPoint(node.x,node.y,x,y);
                const auto radius = std::hypot(x,y);
                inside &= radius <= inner + 1.e-14;
                outside &= radius >= outer - 1.e-14;
            }
            if (!inside && !outside)
                throw std::invalid_argument("deformable annulus intersects non-air elements");
            if (m_gapReference) {
                const auto &gap = m_gapReference->coupling;
                if ((t != gap.innerTemplate || !inside) && (t != gap.outerTemplate || !outside))
                    throw std::invalid_argument("collar does not separate the two rigid assemblies");
            }
        }
    }
}

void AnalysisSession::setAnnularDisplacement(double inner, double outer, double dx, double dy,
                                              bool movingOuter, bool seed, std::optional<double> angle)
{
    m_diagnostics.placement = AnalysisDiagnostics::Placement::Rejected;
    m_diagnostics.validationSeconds = 0.;
    if (!m_instanced || !m_instanced->airGapCouplings.empty() || !m_instanced->periodicClosures.empty() ||
        m_model.problem().problemType != PLANAR || m_parameters.frequency != 0.)
        throw std::invalid_argument("annular motion requires a conforming full planar static mesh");
    mesh::Displacement2D field;
    field.collar = mesh::Displacement2D::Collar{inner,outer,movingOuter ? 0. : dx,movingOuter ? 0. : dy,
                                               movingOuter ? dx : 0.,movingOuter ? dy : 0.};
    if (!field.valid()) throw std::invalid_argument("expected finite displacement and increasing positive radii");
    if ((angle && (!m_gapReference || !std::isfinite(*angle))) ||
        (m_gapReference && movingOuter != m_gapReference->movingOuter))
        throw std::invalid_argument("expected a finite bridge angle and the installed moving side");
    if (!m_pendingTransforms.empty())
        throw std::logic_error("commit staged transforms before annular motion");
    mesh::Displacements fields;
    for (std::size_t i = 0; i < m_instanced->instances.size(); ++i)
        fields.emplace(i,field);
    if (angle && *angle != m_gapReference->angle) {
        if (m_nativeSolver != "ordinary" && m_nativeSolver != "linear")
            throw std::logic_error("angular re-pairing requires ordinary or linear solver");
        auto reference = *m_gapReference;
        reference.angle = *angle;
        auto candidate = *m_instanced;
        candidate.instances.pop_back();
        candidate.templates.pop_back();
        candidate.templateLabels.pop_back();
        candidate.displacements.clear();
        candidate.airGapCouplings.push_back(reference.coupling);
        buildStrip(candidate,reference);
        checkAnnularAir(candidate,inner,outer);
        candidate.displacements = std::move(fields);
        auto validated = validatePlacement(candidate);
        m_instanced = std::move(candidate);
        m_gapReference = std::move(reference);
        ++m_installation;
        meshEdited(Dirty::RegionAssignment | Dirty::MaterialFrames,std::move(validated));
        return;
    }
    checkAnnularAir(*m_instanced,inner,outer);
    const bool eligible = seed && m_nativeInstanced && m_parameters.nativeWarmStart &&
                          m_dirty == Dirty::None && !m_parameters.initialState;
    setDisplacements(std::move(fields));
    if (eligible && m_diagnostics.placement != AnalysisDiagnostics::Placement::Unchanged)
        m_dirty = m_dirty | Dirty::AnnularSeed;
}

void AnalysisSession::setDisplacements(mesh::Displacements fields)
{
    using Placement = AnalysisDiagnostics::Placement;
    m_diagnostics.placement = Placement::Rejected;
    m_diagnostics.validationSeconds = 0.;
    if (!m_instanced || !m_pendingTransforms.empty())
        throw std::logic_error("displacement requires a committed instanced mesh");
    if (fields == m_instanced->displacements) {
        m_diagnostics.placement = Placement::Unchanged;
        return;
    }

    // Only the sparse parameter set changes. Keep the previous snapshot,
    // solver and trial live until the entire candidate passes validation.
    m_instanced->displacements.swap(fields);
    std::shared_ptr<const mesh::LogicalMeshView> view;
    try {
        view = validatePlacement(*m_instanced);
    } catch (...) {
        m_instanced->displacements.swap(fields);
        throw;
    }
    meshEdited(Dirty::None, std::move(view));
}

void AnalysisSession::setInstanceTransform(std::size_t instance,
                                           const mesh::RigidTransform2D &transform)
{
    if (!m_instanced || instance >= m_instanced->instances.size())
        throw std::out_of_range("invalid instance index");
    if (!transform.isFinite())
        throw std::invalid_argument("instance transform must be finite");
    const auto &old = m_instanced->instances[instance].transform;
    if (m_gapReference && !samePlacement(old, transform))
        throw std::logic_error("use absolute annular motion on a conforming strip");
    if (samePlacement(old, transform))
        m_pendingTransforms.erase(instance);
    else
        m_pendingTransforms[instance] = transform;
    if (m_pendingTransforms.empty()) {
        m_diagnostics.placement = AnalysisDiagnostics::Placement::Unchanged;
        m_diagnostics.validationSeconds = 0.;
    }
    m_backend->setGeometryPending(!m_pendingTransforms.empty());
}

void AnalysisSession::commitTransforms()
{
    if (m_pendingTransforms.empty())
        return;
    // Keep only edited transforms until validation. No expanded geometry.
    for (auto &entry : m_pendingTransforms)
        std::swap(m_instanced->instances[entry.first].transform, entry.second);
    std::shared_ptr<const mesh::LogicalMeshView> view;
    try {
        view = validatePlacement(*m_instanced);
    } catch (...) {
        for (const auto &entry : m_pendingTransforms)
            m_instanced->instances[entry.first].transform = entry.second;
        m_pendingTransforms.clear();
        m_backend->setGeometryPending(false);
        throw;
    }
    meshEdited(Dirty::None, std::move(view));
}

void AnalysisSession::setInstanceRegionOverrides(
    std::size_t instance, std::vector<mesh::InstanceRegionOverride> overrides)
{
    if (!m_instanced || instance >= m_instanced->instances.size())
        throw std::out_of_range("invalid instance index");
    if (m_gapReference && instance + 1 == m_instanced->instances.size() && !overrides.empty())
        throw std::invalid_argument("the conforming gap must remain current-free air");
    for (const auto &override : overrides) {
        if (override.magnetisationRotationDegrees &&
            !std::isfinite(*override.magnetisationRotationDegrees))
            throw std::invalid_argument("magnetisation rotation must be finite");
        if (override.currentScale && !std::isfinite(*override.currentScale))
            throw std::invalid_argument("current scale must be finite");
        if (override.circuit)
            requireCircuit(CircuitId{*override.circuit});
    }
    m_instanced->instances[instance].regionOverrides = std::move(overrides);
    // Overrides are physics only: the topology and solver mesh are unchanged.
    ++m_parameterRevision;
    invalidate(Dirty::MaterialFrames | Dirty::PreparedCircuits | Dirty::Operator | Dirty::RightHandSide);
}

void AnalysisSession::addInstanceRegionOverride(
    std::size_t instance, const mesh::InstanceRegionOverride &override)
{
    if (!m_instanced || instance >= m_instanced->instances.size())
        throw std::out_of_range("invalid instance index");
    if (override.magnetisationRotationDegrees &&
        !std::isfinite(*override.magnetisationRotationDegrees))
        throw std::invalid_argument("magnetisation rotation must be finite");
    if (override.currentScale && !std::isfinite(*override.currentScale))
        throw std::invalid_argument("current scale must be finite");
    if (override.circuit)
        requireCircuit(CircuitId{*override.circuit});
    if (m_gapReference && instance + 1 == m_instanced->instances.size())
        throw std::invalid_argument("the conforming gap must remain current-free air");
    m_instanced->instances[instance].regionOverrides.push_back(override);
    ++m_parameterRevision;
    invalidate(Dirty::MaterialFrames | Dirty::PreparedCircuits | Dirty::Operator | Dirty::RightHandSide);
}

static bool isNewtonMethod(const std::string &name)
{
    return name == "newton" || name == "newton-amd" || name == "newton-gram" ||
           name == "hybrid" || name == "lagged";
}

static std::shared_ptr<mesh::ElementPartition> nativePartitionPlan(
    const mesh::LogicalMeshView &view, std::size_t rotor, const std::vector<bool> &airLabels,
    bool global)
{
    using Plan = mesh::ElementPartition;
    if (airLabels.empty()) {
        std::vector<std::size_t> owners(view.instanceCount());
        std::iota(owners.begin(), owners.end(), 0);
        return std::make_shared<Plan>(Plan::byInstance(view, owners));
    }

    // Split only rotor air. Keep stator air with its original owner.
    // Store contiguous runs rather than an element map.
    bool foundAir = false;
    std::vector<Plan::Range> ranges;
    for (std::size_t e = 0; e < view.elementCount(); ++e) {
        const auto p = view.elementProvenance(e);
        auto owner = p.instanceIndex;
        if (p.templateIndex == rotor && airLabels.at(view.elementRegionAttribute(e) - 1)) {
            foundAir = true;
            owner = global ? Plan::Global : view.instanceCount() + owner;
        }
        if (ranges.empty() || owner != ranges.back().owner)
            ranges.push_back({e, e + 1, owner});
        else
            ++ranges.back().end;
    }
    if (!foundAir)
        throw std::invalid_argument("no rotor elements use the requested air material");
    return std::make_shared<Plan>(view, std::move(ranges));
}

void AnalysisSession::setNativeSolver(const std::string &name, const std::string &partition,
                                      const std::string &rotorAirMaterial)
{
    using Method = NativeMethod;
    using Plan = mesh::ElementPartition;
    static const std::map<std::string, Method> methods{
        {"ordinary", Method::Ordinary}, {"linear", Method::Linear},
        {"explicit", Method::Explicit}, {"implicit", Method::Implicit},
        {"newton-amd", Method::NewtonAMD}, {"newton-gram", Method::NewtonGram},
        {"newton", Method::Newton}, {"hybrid", Method::Hybrid}, {"lagged", Method::Lagged}};
    const auto it = methods.find(name);
    if (it == methods.end())
        throw std::invalid_argument("unknown native solver: " + name);
    const auto method = it->second;
    const bool split = partition != "tiles";
    const bool global = partition == "global";
    const bool full = method == Method::Ordinary || method == Method::Linear;
    if ((split && partition != "panels" && !global) || (split && full) ||
        (split && (method == Method::NewtonAMD || method == Method::NewtonGram)) ||
        (method == Method::Hybrid && partition == "panels") || (method == Method::Lagged && global))
        throw std::invalid_argument("unsupported native solver and partition combination");
    const bool namedAir = !rotorAirMaterial.empty();
    if (split != namedAir)
        throw std::invalid_argument("specify a rotor air material only for panels or global");
    if (!m_nativeInstanced || !m_instanced)
        throw std::logic_error("install a mesh and enable native instancing first");
    std::shared_ptr<Plan> plan;
    if (method != Method::Ordinary) {
        if (m_parameters.frequency != 0. || m_model.problem().problemType != PLANAR ||
            !m_model.problem().previousSolutionFile.empty())
            throw std::invalid_argument("native methods require planar magnetostatics without a previous solution");
        if (split && m_instanced->airGapCouplings.size() != 1)
            throw std::invalid_argument("air partitions require one circular coupling");
        const auto rotor = split ? m_instanced->airGapCouplings.front().innerTemplate : 0;
        const auto air = split ? m_model.material(rotorAirMaterial).value : 0;
        const bool newton = isNewtonMethod(name);
        if (newton && m_parameters.initialState)
            throw std::invalid_argument("Newton methods cannot import an accepted state");
        bool nonlinear = false;
        // Inspect each template once. Instance overrides change drives,
        // never the material index. Region attributes are one-based.
        std::vector<bool> airLabels;
        for (std::size_t t = 0; t < m_instanced->templates.size(); ++t) {
            std::vector<CMBlockLabel> labels;
            std::vector<std::size_t> sources;
            templateLabelsFor(t, labels, sources);
            for (const auto &label : labels) {
                const auto &mat = *m_model.problem().blockproplist.at(label.BlockType);
                const auto &magnetic = dynamic_cast<const CMMaterialProp &>(mat);
                if (magnetic.BHpoints) {
                    nonlinear = true;
                    if (!newton || magnetic.LamType != 0 || magnetic.LamFill != 1. ||
                        magnetic.mu_x != magnetic.mu_y)
                        throw std::invalid_argument("nonlinear steel requires an isotropic Newton method");
                }
                if (split && t == rotor) {
                    const bool selected = static_cast<std::size_t>(label.BlockType) == air;
                    if (selected && (magnetic.BHpoints || magnetic.mu_x != 1. || magnetic.mu_y != 1. ||
                                     magnetic.H_c != 0. || magnetic.J != 0. || label.InCircuit >= 0))
                        throw std::invalid_argument("rotor air must be linear, nonmagnetic and unwound");
                    airLabels.push_back(selected);
                }
            }
        }
        if (newton && !nonlinear)
            throw std::invalid_argument("Newton methods require a B-H material");
        if (split && airLabels.empty())
            throw std::invalid_argument("air partitions require rotor labels");
        if (!full) {
            prepareMesh();
            plan = nativePartitionPlan(*logicalView(), rotor, airLabels, global);
        }
    }
    // Publish only after complete validation. Installation clears old
    // factors and seeds, without changing ordering or the default backend.
    m_backend->configureNativeMethod(method, std::move(plan));
    m_nativeSolver = name;
    m_nativePartition = partition;
    ++m_parameterRevision;
    invalidate(Dirty::Operator);
}

void AnalysisSession::setNativeInstanced(bool enabled)
{
    if (!enabled && m_nativeSolver != "ordinary")
        throw std::logic_error("select ordinary before replacing or disabling the native mesh");
    if (m_nativeInstanced == enabled)
        return;
    ++m_parameterRevision;
    m_nativeInstanced = enabled;
    m_logicalView.reset();
    if (enabled && m_instanced) {
        m_mesh.reset();
        m_canonicalMesh.reset();
        m_instancingProvenance = {};
        m_meshTopologyIdentity = 0;
    }
    invalidate(Dirty::Mesh | Dirty::PreparedCircuits | Dirty::Operator |
               Dirty::RightHandSide);
}

std::optional<mesh::ElementProvenance>
AnalysisSession::elementProvenance(std::size_t globalElement) const
{
    if (globalElement >= m_instancingProvenance.elementProvenance.size())
        return std::nullopt;
    return m_instancingProvenance.elementProvenance[globalElement];
}

std::optional<mesh::NodeProvenance>
AnalysisSession::nodeProvenance(std::size_t globalNode) const
{
    if (globalNode >= m_instancingProvenance.nodeProvenance.size())
        return std::nullopt;
    return m_instancingProvenance.nodeProvenance[globalNode];
}

std::vector<mesh::MeshIndex>
AnalysisSession::elementsForInstance(std::size_t instanceIndex) const
{
    std::vector<mesh::MeshIndex> elements;
    const auto &provenance = m_instancingProvenance.elementProvenance;
    for (mesh::MeshIndex i = 0; i < provenance.size(); ++i)
        if (provenance[i].instanceIndex == instanceIndex)
            elements.push_back(i);
    return elements;
}

std::vector<mesh::MeshIndex>
AnalysisSession::nodesForInstance(std::size_t instanceIndex) const
{
    std::vector<mesh::MeshIndex> nodes;
    const auto &provenance = m_instancingProvenance.nodeProvenance;
    for (mesh::MeshIndex i = 0; i < provenance.size(); ++i)
        if (provenance[i].instanceIndex == instanceIndex)
            nodes.push_back(i);
    return nodes;
}

std::map<std::string, std::pair<double, double>> AnalysisSession::airGapPositioning() const
{
    std::map<std::string, std::pair<double, double>> positions;
    for (const auto &entry : m_parameters.airGapPositions) {
        if (entry.first.value >= m_model.problem().lineproplist.size())
            continue;
        const auto &boundary = m_model.problem().lineproplist[entry.first.value];
        if (!boundary)
            continue;
        positions[boundary->BdryName] = {entry.second.innerAngle, entry.second.outerAngle};
    }
    return positions;
}

std::vector<std::size_t> AnalysisSession::instanceLabelBases() const
{
    std::vector<std::size_t> bases;
    if (!m_instanced)
        return bases;
    bases.reserve(m_instanced->instances.size() + 1);
    std::size_t base = 0;
    for (const auto &instance : m_instanced->instances) {
        bases.push_back(base);
        base += templateLabelCountFor(instance.templateIndex);
    }
    bases.push_back(base);
    return bases;
}

std::size_t AnalysisSession::templateLabelCountFor(std::size_t templateIndex) const
{
    if (m_instanced && templateIndex < m_instanced->templateLabels.size() &&
        !m_instanced->templateLabels[templateIndex].empty())
        return m_instanced->templateLabels[templateIndex].size();
    std::size_t count = 0;
    for (const auto &property : m_model.problem().labellist) {
        const auto *label = dynamic_cast<const CMBlockLabel *>(property.get());
        if (label && !label->isHole())
            ++count;
    }
    return count;
}

void AnalysisSession::templateLabelsFor(std::size_t templateIndex,
                                        std::vector<CMBlockLabel> &labels,
                                        std::vector<std::size_t> &sourceIndices) const
{
    labels.clear();
    sourceIndices.clear();
    if (m_instanced && templateIndex < m_instanced->templateLabels.size() &&
        !m_instanced->templateLabels[templateIndex].empty()) {
        labels = m_instanced->templateLabels[templateIndex];
        sourceIndices.resize(labels.size());
        for (std::size_t j = 0; j < labels.size(); ++j)
            sourceIndices[j] = j;
        return;
    }
    for (std::size_t raw = 0; raw < m_model.problem().labellist.size(); ++raw) {
        const auto *label =
            dynamic_cast<const CMBlockLabel *>(m_model.problem().labellist[raw].get());
        if (label && !label->isHole()) {
            labels.push_back(*label);
            sourceIndices.push_back(raw);
        }
    }
}

mesh::SolverMesh
AnalysisSession::remapInstancedRegions(const mesh::SolverMesh &canonical) const
{
    mesh::SolverMesh mesh = canonical;
    if (!m_instanced)
        return mesh;
    std::vector<std::size_t> instanceBase(m_instanced->instances.size(), 0);
    std::size_t base = 0;
    for (std::size_t i = 0; i < m_instanced->instances.size(); ++i) {
        instanceBase[i] = base;
        base += templateLabelCountFor(m_instanced->instances[i].templateIndex);
    }
    for (std::size_t e = 0; e < mesh.elements.size(); ++e) {
        const std::size_t instance =
            m_instancingProvenance.elementProvenance[e].instanceIndex;
        if (instance >= m_instanced->instances.size())
            continue;
        const std::size_t labelCount =
            templateLabelCountFor(m_instanced->instances[instance].templateIndex);
        const std::int32_t attribute = mesh.elements[e].regionAttribute;
        if (attribute > 0 && static_cast<std::size_t>(attribute) <= labelCount)
            mesh.elements[e].regionAttribute = static_cast<std::int32_t>(
                instanceBase[instance] + static_cast<std::size_t>(attribute));
    }
    return mesh;
}

std::shared_ptr<const mesh::SolverMesh> AnalysisSession::ensureInstancedMesh()
{
    if (m_mesh && !has(m_dirty, Dirty::Mesh))
        return m_mesh;
    const std::uint64_t templateId = mesh::templateTopologyIdentity(*m_instanced);
    const std::uint64_t layoutId = mesh::instanceLayoutIdentity(*m_instanced);
    if (!m_canonicalMesh || templateId != m_templateTopologyIdentity ||
        layoutId != m_instanceLayoutIdentity) {
        auto result = m_instanced->materialize();
        m_meshDiagnostics.clear();
        if (!result.succeeded()) {
            for (const auto &diagnostic : result.diagnostics)
                m_meshDiagnostics.push_back(
                    {mesh::MeshDiagnosticSeverity::Error, diagnostic.message, "InstancedMesh",
                     static_cast<int>(diagnostic.category)});
            throw std::runtime_error("instanced mesh materialisation failed: " +
                                     result.diagnostics.front().message);
        }
        m_canonicalMesh =
            std::make_shared<const mesh::SolverMesh>(std::move(result.mesh));
        m_instancingProvenance = std::move(result.provenance);
        m_templateTopologyIdentity = templateId;
        m_instanceLayoutIdentity = layoutId;
        ++m_materializationCount;
        ++m_meshGenerations;
    }
    m_mesh = std::make_shared<const mesh::SolverMesh>(remapInstancedRegions(*m_canonicalMesh));
    m_meshTopologyIdentity = mesh::materializedTopologyIdentity(*m_mesh);
    m_materializedKeys = mesh::meshIdentities(*m_instanced, m_mesh->periodicConstraints, m_mesh->airGaps);
    m_dirty = static_cast<Dirty>(bits(m_dirty) & ~bits(Dirty::Mesh));
    return m_mesh;
}

std::shared_ptr<const mesh::LogicalMeshView> AnalysisSession::ensureInstancedView()
{
    if (m_logicalView && !has(m_dirty, Dirty::Mesh))
        return m_logicalView;
    std::vector<mesh::MaterializationDiagnostic> diagnostics;
    auto view = std::make_shared<mesh::LogicalMeshView>(
        mesh::LogicalMeshView::build(*m_instanced, diagnostics));
    if (!view->valid()) {
        m_meshDiagnostics.clear();
        for (const auto &diagnostic : diagnostics)
            m_meshDiagnostics.push_back(
                {mesh::MeshDiagnosticSeverity::Error, diagnostic.message, "LogicalMeshView",
                 static_cast<int>(diagnostic.category)});
        throw std::runtime_error(
            "instanced logical view construction failed: " +
            (diagnostics.empty() ? std::string("no diagnostic") : diagnostics.front().message));
    }
    m_logicalView = std::move(view);
    m_templateTopologyIdentity = mesh::templateTopologyIdentity(*m_instanced);
    m_instanceLayoutIdentity = mesh::instanceLayoutIdentity(*m_instanced);
    ++m_viewGenerations;
    m_dirty = static_cast<Dirty>(bits(m_dirty) & ~bits(Dirty::Mesh));
    return m_logicalView;
}

// Rotate both tensors directly from the principal axes. Inverting the
// rotated matrix via its determinant loses precision at high contrast.
static CMBlockLabel::PlanarTensor rotatePermeability(const CMMaterialProp &material,
                                                      double degrees)
{
    const double fill = material.LamFill;
    double x = material.mu_x * fill + (1. - fill);
    double y = material.mu_y * fill + (1. - fill);
    if (material.LamType == 1)
        y = material.mu_x / (fill + material.mu_x * (1. - fill));
    if (material.LamType == 2)
        x = material.mu_y / (fill + material.mu_y * (1. - fill));
    if (!(x > 0. && y > 0.) || !std::isfinite(x) || !std::isfinite(y))
        throw std::invalid_argument("invalid principal permeability in instanced material");
    const double radians = degrees * (3.14159265358979323846 / 180.);
    const double c = std::cos(radians), s = std::sin(radians);
    return {true, c*c*x + s*s*y, s*s*x + c*c*y, c*s*(x-y),
            c*c/x + s*s/y, s*s/x + c*c/y, c*s*(1./x - 1./y)};
}

void AnalysisSession::rebuildInstancedPrepared(PreparedAnalysis &candidate) const
{
    candidate.labels.clear();
    candidate.circuits.clear();
    if (!m_instanced)
        return;

    for (std::size_t i = 0; i < m_instanced->instances.size(); ++i) {
        const auto &instance = m_instanced->instances[i];
        std::vector<CMBlockLabel> templateLabels;
        std::vector<std::size_t> sourceIndices;
        auto axes = instance.transform;
        const auto field = m_instanced->displacements.find(i);
        if (field != m_instanced->displacements.end())
            axes.rotationDegrees += field->second.materialRotation(instance.transform);
        templateLabelsFor(instance.templateIndex, templateLabels, sourceIndices);
        for (std::size_t j = 0; j < templateLabels.size(); ++j) {
            CMBlockLabel label = templateLabels[j];
            const auto &material = candidate.materials.at(label.BlockType);
            if (material.mu_x != material.mu_y || material.LamType == 1 || material.LamType == 2) {
                const auto &problem = m_model.problem();
                const auto angle = axes.rotationDegrees;
                if (!material.BHpoints && material.LamType <= 2 && m_parameters.frequency == 0. &&
                    problem.problemType == PLANAR && problem.previousSolutionFile.empty()) {
                    label.tensor = rotatePermeability(material, angle);
                } else if (std::remainder(angle, 180.) != 0.) {
                    // With unchanged principal axes, preserve existing nonlinear
                    // lamination behaviour, including its warm-start fallback.
                    throw std::invalid_argument(
                        "instanced tensor rotation requires linear planar magnetostatics");
                }
            }
            if (label.MagDirFctn.empty())
                label.MagDir = axes.magneticAngle(label.MagDir);
            // Expression axes stay parallel to world axes. An explicit
            // template point travels with the magnet, including its offset.
            if (label.magnetisationOriginMetres) {
                const auto origin = *label.magnetisationOriginMetres;
                double x, y;
                const auto field = m_instanced->displacements.find(i);
                if (m_gapReference && field != m_instanced->displacements.end() && field->second.collar) {
                    // A magnet origin may be inside the *other* body. Move it
                    // with its own rigid material, including an outer rotor.
                    const auto &collar = *field->second.collar;
                    const auto inner = instance.templateIndex == m_gapReference->coupling.innerTemplate;
                    instance.transform.applyPoint(origin.re,origin.im,x,y);
                    x += inner ? collar.innerX : collar.outerX;
                    y += inner ? collar.innerY : collar.outerY;
                } else {
                    mesh::placedPoint(instance.transform, m_instanced->displacements, i,
                                      origin.re, origin.im, x, y);
                }
                if (!std::isfinite(x) || !std::isfinite(y) || label.MagDirFctn.empty() ||
                    m_model.problem().problemType != PLANAR || m_parameters.frequency != 0.)
                    throw std::invalid_argument("moving magnet origin requires a finite planar static expression");
                label.magnetisationOriginMetres = CComplex(x, y);
            }
            // Move the label with its instance so region selection by
            // coordinates matches the materialised mesh.
            double labelX = 0.0;
            double labelY = 0.0;
            const double unit = LengthConvMeters[m_model.problem().LengthUnits];
            mesh::placedPoint(instance.transform, m_instanced->displacements, i,
                              label.x * unit, label.y * unit, labelX, labelY);
            label.x = labelX / unit;
            label.y = labelY / unit;
            for (const auto &override : instance.regionOverrides) {
                if (override.sourceBlockLabel != sourceIndices[j])
                    continue;
                if (override.circuit)
                    label.InCircuit = static_cast<int>(*override.circuit);
                if (override.magnetisationRotationDegrees)
                    label.MagDir += *override.magnetisationRotationDegrees;
                if (override.currentScale)
                    label.Turns = static_cast<int>(
                        std::lround(label.Turns * *override.currentScale));
            }
            candidate.labels.push_back(std::move(label));
        }
    }

    for (std::size_t i = 0; i < candidate.labels.size(); ++i) {
        const auto &label = candidate.labels[i];
        if (label.InCircuit < 0)
            continue;
        CircuitId id{static_cast<std::size_t>(label.InCircuit)};
        requireCircuit(id);
        const auto constraint = m_parameters.circuitConstraints.at(id);
        candidate.circuits.push_back({id, i, label.Turns, constraint});
    }
}

void AnalysisSession::requireCircuit(CircuitId id) const
{
    if (id.value >= m_model.problem().circproplist.size())
        throw std::out_of_range("invalid circuit id");
}

void AnalysisSession::requireAirGap(AirGapId id) const
{
    if (id.value >= m_model.problem().lineproplist.size())
        throw std::out_of_range("invalid air-gap id");
    const auto *boundary = dynamic_cast<const CMBoundaryProp *>(m_model.problem().lineproplist[id.value].get());
    if (!boundary || (boundary->BdryFormat != 6 && boundary->BdryFormat != 7))
        throw std::invalid_argument("boundary id does not identify an air-gap element");
}

void AnalysisSession::invalidate(Dirty dirty)
{
    if (has(dirty, Dirty::Mesh | Dirty::Operator | Dirty::RightHandSide))
        m_backend->invalidateResult();
    m_dirty = m_dirty | dirty | Dirty::SolveState;
}

void AnalysisSession::setCircuitCurrent(CircuitId id, CComplex value)
{
    requireCircuit(id);
    const bool wasCurrent = m_parameters.circuitConstraints.at(id).kind ==
                            CircuitConstraintKind::PrescribedCurrent;
    m_parameters.circuitConstraints[id] = {CircuitConstraintKind::PrescribedCurrent, value};
    ++m_parameterRevision;
    invalidate(wasCurrent ? Dirty::RightHandSide : Dirty::RightHandSide | Dirty::Operator);
}

void AnalysisSession::setCircuitVoltage(CircuitId id, CComplex value)
{
    requireCircuit(id);
    m_parameters.circuitConstraints[id] = {CircuitConstraintKind::PrescribedVoltage, value};
    ++m_parameterRevision;
    invalidate(Dirty::RightHandSide | Dirty::Operator);
}

void AnalysisSession::setCircuitOpen(CircuitId id)
{
    requireCircuit(id);
    m_parameters.circuitConstraints[id] = {CircuitConstraintKind::OpenCircuit, {}};
    ++m_parameterRevision;
    invalidate(Dirty::RightHandSide | Dirty::Operator);
}

void AnalysisSession::setCircuitCoupled(CircuitId id)
{
    requireCircuit(id);
    m_parameters.circuitConstraints[id] = {CircuitConstraintKind::CoupledUnknown, {}};
    ++m_parameterRevision;
    invalidate(Dirty::RightHandSide | Dirty::Operator);
}

AnalysisSession::RotorMotion AnalysisSession::RotorMotion::fromFields(
    const std::map<std::string, double> &values)
{
    if (!values.count("rotorRadius") || !values.count("fixedRadius"))
        throw std::invalid_argument("motion requires rotorRadius and fixedRadius in metres");
    RotorMotion result{};
    for (const auto &entry : values) {
        const auto &key = entry.first;
        const double v = entry.second;
        if (!std::isfinite(v))
            throw std::invalid_argument("nonfinite motion field: " + key);
        if (key == "rotorRadius") result.rotorRadius = v;
        else if (key == "fixedRadius") result.fixedRadius = v;
        else if (key == "staticX") result.staticX = v;
        else if (key == "staticY") result.staticY = v;
        else if (key == "dynamicX") result.dynamicX = v;
        else if (key == "dynamicY") result.dynamicY = v;
        else if (key == "radialAmplitude") result.radialAmplitude = v;
        else if (key == "phaseDegrees") result.phaseDegrees = v;
        else if (key == "order") {
            if (v < 2. || v > std::numeric_limits<unsigned>::max() || std::floor(v) != v)
                throw std::invalid_argument("motion order must be an integer >= 2");
            result.order = static_cast<unsigned>(v);
        } else throw std::invalid_argument("unknown motion field: " + key);
    }
    return result;
}

void AnalysisSession::setEccentricPosition(AirGapId id, const RotorMotion &motion,
                                            double mechanicalDegrees)
{
    requireAirGap(id);
    if (!m_instanced || m_instanced->airGapCouplings.size() != 1 ||
        m_model.problem().problemType != PLANAR || m_parameters.frequency != 0.)
        throw std::logic_error("eccentric motion requires one planar static circular coupling");
    const auto &gap = m_instanced->airGapCouplings.front();
    if (!m_instanced->periodicClosures.empty() || std::abs(gap.totalArcLengthDegrees - 360.) > 1.e-8 ||
        gap.periodicity != mesh::SolverMesh::Periodicity::Periodic)
        throw std::invalid_argument("eccentric motion requires a full periodic ring");
    if (!(motion.rotorRadius > 0. && motion.rotorRadius < motion.fixedRadius &&
          motion.fixedRadius <= gap.innerRadiusMetres))
        throw std::invalid_argument("collar radii must increase up to the inner air-gap radius");
    if (m_model.problem().lineproplist.at(id.value)->BdryName != gap.boundaryName ||
        !std::isfinite(mechanicalDegrees))
        throw std::invalid_argument("incorrect eccentric boundary or angle");
    double angle = std::remainder(mechanicalDegrees, 360.);
    if (angle == -180.) angle = 180.;
    const double a = angle * (std::acos(-1.)/180.);
    // The AGE turns the rotor frame. Pull the stator-fixed offset back
    // into that frame, leaving the rotor-fixed contribution untouched.
    const double x = motion.dynamicX + std::cos(a)*motion.staticX + std::sin(a)*motion.staticY;
    const double y = motion.dynamicY - std::sin(a)*motion.staticX + std::cos(a)*motion.staticY;
    mesh::Displacement2D field;
    field.originX = gap.centerXMetres;
    field.originY = gap.centerYMetres;
    field.collar = mesh::Displacement2D::Collar{motion.rotorRadius, motion.fixedRadius, x, y};
    if (motion.order < 2 || !std::isfinite(motion.phaseDegrees))
        throw std::invalid_argument("rotor shape needs a finite phase and order >= 2");
    if (motion.radialAmplitude != 0.)
        field.harmonic = mesh::Displacement2D::Harmonic{
            motion.order, 1, motion.rotorRadius, motion.phaseDegrees, motion.radialAmplitude, 0.};
    mesh::Displacements fields;
    for (std::size_t i = 0; i < m_instanced->instances.size(); ++i)
        if (m_instanced->instances[i].templateIndex == gap.innerTemplate)
            fields.emplace(i, field);
    if (fields.empty())
        throw std::invalid_argument("missing rotor occurrences");
    // All potentially rejecting work precedes the angle update. A pure
    // dynamic orbit has identical drawn geometry and keeps eligible seeds.
    const auto &previous = m_parameters.airGapPositions.at(id);
    setDisplacements(std::move(fields));
    if (previous.innerAngle != angle || previous.outerAngle != 0.)
        setAirGapAngle(id, angle, 0.);
}

void AnalysisSession::setAirGapAngle(AirGapId id, double inner, double outer)
{
    requireAirGap(id);
    if (m_gapReference)
        throw std::logic_error("circular coupling replaced by conforming air, use annular displacement");
    if (!std::isfinite(inner) || !std::isfinite(outer))
        throw std::invalid_argument("air-gap angles must be finite");
    m_parameters.airGapPositions[id] = {inner, outer};
    ++m_parameterRevision;
    invalidate(Dirty::AirGapCoupling | Dirty::Operator);
}

void AnalysisSession::setFrequency(double frequency)
{
    if (!std::isfinite(frequency) || frequency < 0)
        throw std::invalid_argument("frequency must be finite and nonnegative");
    m_parameters.frequency = frequency;
    ++m_parameterRevision;
    invalidate(Dirty::PreparedMaterials | Dirty::Operator | Dirty::RightHandSide);
}

void AnalysisSession::setTime(double time)
{
    if (!std::isfinite(time))
        throw std::invalid_argument("time must be finite");
    m_parameters.time = time;
    ++m_parameterRevision;
    invalidate(Dirty::SolveState);
}

void AnalysisSession::setNativeWarmStart(bool enabled)
{
    if (m_parameters.nativeWarmStart == enabled)
        return;
    m_parameters.nativeWarmStart = enabled;
    ++m_parameterRevision;
    invalidate(Dirty::NativeWarmStart);
}

void AnalysisSession::setInitialState(std::shared_ptr<const AcceptedState> state)
{
    if (state && isNewtonMethod(m_nativeSolver))
        throw std::invalid_argument("Newton methods cannot import an accepted state");
    if (state && state->modelRevision != m_modelRevision)
        throw std::invalid_argument("initial solution belongs to another model revision");
    m_parameters.initialState = std::move(state);
    ++m_parameterRevision;
    invalidate(Dirty::InitialState);
}

void AnalysisSession::setMaterialProperty(MaterialId id, MaterialProperty property,
                                          const MaterialPropertyValue &value)
{
    if (m_gapReference && id.value == m_gapReference->air.value)
        throw std::invalid_argument("the conforming gap material is fixed for this session");
    if (id.value >= m_model.m_problem->blockproplist.size())
        throw std::out_of_range("invalid material id");
    auto *material = dynamic_cast<CMMaterialProp *>(m_model.m_problem->blockproplist[id.value].get());
    if (!material)
        throw std::invalid_argument("material id does not identify a magnetic material");

    switch (property) {
    case MaterialProperty::RelativePermeabilityX: material->mu_x = as<double>(value, "mu_x"); break;
    case MaterialProperty::RelativePermeabilityY: material->mu_y = as<double>(value, "mu_y"); break;
    case MaterialProperty::Coercivity: material->H_c = as<double>(value, "coercivity"); break;
    case MaterialProperty::Conductivity: material->Cduct = as<double>(value, "conductivity"); break;
    case MaterialProperty::LaminationType: material->LamType = as<int>(value, "lamination type"); break;
    case MaterialProperty::LaminationFill: material->LamFill = as<double>(value, "lamination fill"); break;
    case MaterialProperty::LaminationThickness: material->Lam_d = as<double>(value, "lamination thickness"); break;
    case MaterialProperty::AppliedCurrentDensity: material->J = as<CComplex>(value, "current density"); break;
    case MaterialProperty::BHCurve: {
        const auto &curve = as<BHCurve>(value, "B-H curve");
        if (curve.fluxDensity.size() != curve.fieldStrength.size())
            throw std::invalid_argument("B-H curve arrays must have equal length");
        material->Bdata = curve.fluxDensity;
        material->Hdata = curve.fieldStrength;
        material->BHpoints = static_cast<int>(curve.fluxDensity.size());
        material->clearSlopes();
        break;
    }
    }
    m_parameters.initialState.reset();
    ++m_modelRevision;
    invalidate(Dirty::PreparedMaterials | Dirty::Operator | Dirty::RightHandSide);
}

void AnalysisSession::updateSolveParameters(const std::function<void(SolveParameters &)> &update)
{
    SolveParameters candidate = m_parameters;
    update(candidate);
    if (!std::isfinite(candidate.frequency) || candidate.frequency < 0 || !std::isfinite(candidate.time))
        throw std::invalid_argument("invalid frequency or time in solve parameter update");
    for (const auto &entry : candidate.circuitConstraints)
        requireCircuit(entry.first);
    for (const auto &entry : candidate.airGapPositions) {
        requireAirGap(entry.first);
        if (!std::isfinite(entry.second.innerAngle) || !std::isfinite(entry.second.outerAngle))
            throw std::invalid_argument("air-gap angles must be finite");
    }
    if (candidate.initialState && candidate.initialState->modelRevision != m_modelRevision)
        throw std::invalid_argument("initial solution belongs to another model revision");

    Dirty changed = Dirty::SolveState;
    if (candidate.frequency != m_parameters.frequency)
        changed = changed | Dirty::PreparedMaterials | Dirty::Operator | Dirty::RightHandSide;
    if (!sameConstraints(candidate.circuitConstraints, m_parameters.circuitConstraints)) {
        changed = changed | Dirty::RightHandSide;
        if (candidate.circuitConstraints.size() != m_parameters.circuitConstraints.size())
            throw std::invalid_argument("missing circuit constraint");
        for (const auto &entry : candidate.circuitConstraints)
            if (entry.second.kind != CircuitConstraintKind::PrescribedCurrent ||
                m_parameters.circuitConstraints.at(entry.first).kind != entry.second.kind)
                changed = changed | Dirty::Operator;
    }
    if (candidate.airGapPositions.size() != m_parameters.airGapPositions.size())
        throw std::invalid_argument("missing air-gap position");
    if (!sameAirGaps(candidate.airGapPositions, m_parameters.airGapPositions))
        changed = changed | Dirty::AirGapCoupling | Dirty::Operator;
    if (candidate.nativeWarmStart != m_parameters.nativeWarmStart)
        changed = changed | Dirty::NativeWarmStart;
    if (candidate.initialState != m_parameters.initialState)
        changed = changed | Dirty::InitialState;

    m_parameters = std::move(candidate);
    ++m_parameterRevision;
    invalidate(changed);
}

void AnalysisSession::rebuildMaterials(PreparedAnalysis &candidate) const
{
    candidate.materials.clear();
    candidate.materials.reserve(m_model.problem().blockproplist.size());
    for (const auto &property : m_model.problem().blockproplist) {
        const auto *material = dynamic_cast<const CMMaterialProp *>(property.get());
        if (!material)
            throw std::invalid_argument("magnetic model contains a non-magnetic material");
        candidate.materials.emplace_back(*material);
        auto &prepared = candidate.materials.back();
        prepared.clearSlopes();
        if (prepared.BHpoints > 0)
            prepared.GetSlopes(m_parameters.frequency * 2.0 * 3.14159265358979323846);
    }
    candidate.frequency = m_parameters.frequency;
}

void AnalysisSession::rebuildCircuits(PreparedAnalysis &candidate) const
{
    candidate.circuits.clear();
    for (std::size_t labelIndex = 0; labelIndex < m_model.problem().labellist.size(); ++labelIndex) {
        const auto *label = dynamic_cast<const CMBlockLabel *>(m_model.problem().labellist[labelIndex].get());
        if (!label || label->InCircuit < 0)
            continue;
        CircuitId id{static_cast<std::size_t>(label->InCircuit)};
        requireCircuit(id);
        const auto constraint = m_parameters.circuitConstraints.at(id);
        candidate.circuits.push_back({id, labelIndex, label->Turns, constraint});
    }
}

void AnalysisSession::prepareIdentities(PreparedAnalysis &candidate,
                                        const mesh::MeshIdentities &keys, Dirty edits) const
{
    auto &state = candidate.identities;
    const bool moved = state.geometry != keys.geometry;
    const bool interfaceChanged = state.interfaceData != keys.interfaceData;
    const bool movedOrigin = moved && std::any_of(candidate.labels.begin(), candidate.labels.end(),
        [](const CMBlockLabel &label) { return label.magnetisationOriginMetres.has_value(); });
    if (movedOrigin || state.orientation != keys.orientation ||
        has(edits, Dirty::PreparedMaterials | Dirty::MaterialFrames))
        ++state.frames;
    if (interfaceChanged || has(edits, Dirty::AirGapCoupling))
        ++state.coupling;
    if (has(edits, Dirty::PreparedMaterials | Dirty::RegionAssignment))
        ++state.coefficients;
    // A drive edit can alter a nonlinear tangent, even with identical
    // geometry and B-H tables. A revision is never a numeric factor key.
    const bool nonlinearDrive = has(edits, Dirty::RightHandSide) &&
        std::any_of(candidate.materials.begin(), candidate.materials.end(),
                    [](const CMMaterialProp &material) { return material.BHpoints > 0; });
    if (has(edits, Dirty::Operator) || moved || interfaceChanged || nonlinearDrive)
        ++state.system;
    // Includes prescribed-value shifts and circuit-wide area normalization.
    if (has(edits, Dirty::RightHandSide | Dirty::Operator) || moved || interfaceChanged)
        ++state.load;
    static_cast<mesh::MeshIdentities &>(state) = keys;
}

static std::size_t solverMeshBytes(const femm::mesh::SolverMesh &mesh)
{
    std::size_t bytes = sizeof(femm::mesh::SolverMesh);
    bytes += mesh.nodes.size() * sizeof(femm::mesh::SolverMesh::Node);
    bytes += mesh.elements.size() * sizeof(femm::mesh::SolverMesh::Element);
    bytes += mesh.edges.size() * sizeof(femm::mesh::SolverMesh::Edge);
    bytes += mesh.periodicConstraints.size() * sizeof(femm::mesh::SolverMesh::PeriodicConstraint);
    for (const auto &gap : mesh.airGaps) {
        bytes += sizeof(femm::mesh::SolverMesh::AirGap);
        bytes += gap.quadraturePoints.size() * sizeof(femm::mesh::SolverMesh::AirGapQuadraturePoint);
        bytes += gap.innerRing.size() * sizeof(femm::mesh::SolverMesh::AirGapRingPoint);
        bytes += gap.outerRing.size() * sizeof(femm::mesh::SolverMesh::AirGapRingPoint);
        bytes += gap.nodeIndices.size() * sizeof(femm::mesh::MeshIndex);
    }
    return bytes;
}

AnalysisDiagnostics AnalysisSession::diagnostics(bool includeExpanded) const
{
    auto result = m_diagnostics;
    result.views = m_viewGenerations;
    result.materializations = m_materializationCount;
    if (m_nativeInstanced && m_logicalView) {
        result.storedBytes = m_logicalView->storedByteCount();
        if (includeExpanded)
            result.expandedBytes = m_logicalView->expandedByteCount();
    } else if (m_mesh) {
        result.storedBytes = result.expandedBytes = solverMeshBytes(*m_mesh);
    }
    return result;
}

void AnalysisSession::synchronize()
{
    using Path = AnalysisDiagnostics::Path;
    const auto before = m_prepared.identities;
    const auto work = m_backend->preparationWork();
    AnalysisDiagnostics::Synchronization sync;
    sync.requested = dirty();
    sync.path = !m_instanced ? Path::Conventional : m_nativeInstanced ? Path::Native : Path::Materialized;
    const auto start = SessionClock::now();
    synchronizeInputs();
    sync.seconds = secondsSince(start);
    const auto after = m_backend->preparationWork();
    sync.work = {after.orderings - work.orderings, after.imports - work.imports,
                 after.coordinateRefreshes - work.coordinateRefreshes,
                 after.orderingSeconds - work.orderingSeconds};
    const auto &keys = m_prepared.identities;
    sync.reference = keys.reference != before.reference;
    sync.layout = keys.layout != before.layout;
    sync.geometry = keys.geometry != before.geometry;
    sync.frames = keys.frames != before.frames;
    sync.interfaceTopology = keys.interfaceTopology != before.interfaceTopology;
    sync.coupling = keys.coupling != before.coupling;
    sync.coefficients = keys.coefficients != before.coefficients;
    sync.system = keys.system != before.system;
    sync.load = keys.load != before.load;
    m_diagnostics.sync = sync;
}

void AnalysisSession::synchronizeInputs()
{
    commitTransforms();
    if (m_dirty == Dirty::None || m_dirty == Dirty::SolveState)
        return;

    const Dirty requested = m_dirty;

    if (m_instanced && m_nativeInstanced) {
        const auto view = ensureInstancedView();
        PreparedAnalysis candidate = m_prepared;
        if (has(m_dirty, Dirty::PreparedMaterials))
            rebuildMaterials(candidate);
        rebuildInstancedPrepared(candidate);
        if (has(m_dirty, Dirty::AirGapCoupling))
            candidate.airGapPositions = m_parameters.airGapPositions;
        const Dirty rebuilt = static_cast<Dirty>(bits(requested) & ~bits(Dirty::SolveState));
        prepareIdentities(candidate, view->identities(), requested);
        m_backend->synchronizeNative(m_model, m_parameters, candidate, view,
                                     instanceLabelBases(), airGapPositioning(), rebuilt);
        m_prepared = std::move(candidate);
        m_dirty = Dirty::SolveState;
        return;
    }

    const auto immutableMesh = ensureMesh();
    PreparedAnalysis candidate = m_prepared;
    if (has(m_dirty, Dirty::PreparedMaterials))
        rebuildMaterials(candidate);
    if (m_instanced) {
        rebuildInstancedPrepared(candidate);
    } else if (has(m_dirty, Dirty::PreparedCircuits) || has(m_dirty, Dirty::RightHandSide)) {
        rebuildCircuits(candidate);
    }
    if (has(m_dirty, Dirty::AirGapCoupling))
        candidate.airGapPositions = m_parameters.airGapPositions;

    const Dirty rebuilt = static_cast<Dirty>(bits(requested) & ~bits(Dirty::SolveState));
    prepareIdentities(candidate, m_materializedKeys, requested);
    m_backend->synchronize(m_model, m_parameters, candidate, immutableMesh,
                           m_meshTopologyIdentity, rebuilt);
    m_prepared = std::move(candidate);
    m_dirty = Dirty::SolveState;
}

TrialSolution AnalysisSession::solve()
{
    synchronize();
    const auto start = SessionClock::now();
    TrialSolution result = m_backend->solve(m_model, m_parameters, m_prepared);
    m_diagnostics.solveSeconds = secondsSince(start);
    m_diagnostics.lastSolve = m_diagnostics.sync.path;
    ++m_diagnostics.solves;
    result.id = m_nextSolutionId++;
    result.sessionId = m_sessionId;
    result.modelRevision = m_modelRevision;
    result.parameterRevision = m_parameterRevision;
    result.time = m_parameters.time;
    m_dirty = Dirty::None;
    return result;
}

void AnalysisSession::validateTrial(const TrialSolution &solution) const
{
    if (!m_pendingTransforms.empty() || solution.sessionId != m_sessionId ||
        solution.modelRevision != m_modelRevision || solution.parameterRevision != m_parameterRevision ||
        solution.id == 0)
        throw std::invalid_argument("trial solution is stale or does not belong to this session");
}

std::shared_ptr<const AcceptedState> AnalysisSession::acceptSolution(const TrialSolution &solution)
{
    validateTrial(solution);
    if (isNewtonMethod(m_nativeSolver))
        throw std::invalid_argument("Newton methods use native warm starts instead of accepted states");
    auto accepted = std::make_shared<AcceptedState>(AcceptedState{solution.modelRevision,
                                                                  solution.parameterRevision,
                                                                  solution.time,
                                                                  solution.backendState});
    m_parameters.initialState = accepted;
    ++m_parameterRevision;
    invalidate(Dirty::InitialState);
    return accepted;
}

} // namespace femm
