// Full-field control for the rotating band. The sliding machine consists
// of eight welded quadrants. The independent redraw uses one complete
// disk with a different pitch and ordinary air elements across the gap.
#include "NativeCircuitEnergyEquivalence.h"
#include "CBoundaryProp.h"
#include "CPointProp.h"
#include "fpproc.h"
#include "mesh/PlanarLoad.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <set>
#include <stdexcept>

namespace {
using namespace femm;
using namespace femm::mesh;
const double pi = std::acos(-1.), rad = pi/180.;
constexpr double rotor = .040, stator = .044, middle = .042;

void check(bool condition, const std::string &message)
{
    if (!condition) throw std::runtime_error(message);
}

struct Pose {
    double degrees = 0., x = .0006, y = -.0003;
};

std::unique_ptr<FemmProblem> problem(bool sliding)
{
    auto p = std::make_unique<FemmProblem>(FileType::MagneticsFile);
    p->LengthUnits = LengthMeters;
    p->Depth = .08;
    p->Precision = 1.e-11;
    auto pin = std::make_unique<CMPointProp>();
    pin->PointName = "outside";
    pin->A = 0.;
    p->nodeproplist.push_back(std::move(pin));
    for (const std::string name : {"Air", "Coil", "Iron"}) {
        auto m = std::make_unique<CMMaterialProp>();
        m->BlockName = name;
        m->mu_x = m->mu_y = name == "Iron" ? 50. : 1.;
        p->blockproplist.push_back(std::move(m));
    }
    for (const std::string name : {"field", "armature"}) {
        auto c = std::make_unique<CMCircuit>();
        c->CircName = name;
        c->CircType = 1;
        c->Amps = name == "field" ? 40. : 24.;
        p->circproplist.push_back(std::move(c));
    }
    if (sliding) {
        auto gap = std::make_unique<CMBoundaryProp>();
        gap->BdryName = "band";
        gap->BdryFormat = 6;
        p->lineproplist.push_back(std::move(gap));
    }
    return p;
}

CMBlockLabel label(int material, int circuit = -1, int turns = 1)
{
    CMBlockLabel l;
    l.BlockType = material;
    l.BlockTypeName = material == 0 ? "Air" : material == 1 ? "Coil" : "Iron";
    l.InCircuit = circuit;
    l.Turns = turns;
    return l;
}

void edges(SolverMesh &m)
{
    std::set<std::pair<MeshIndex,MeshIndex>> unique;
    for (const auto &e : m.elements)
        for (int k = 0; k < 3; ++k)
            unique.insert(std::minmax(e.nodes[k], e.nodes[(k+1)%3]));
    for (auto edge : unique) m.edges.push_back({edge.first, edge.second});
}

void placeLabels(const SolverMesh &mesh, std::vector<CMBlockLabel> &labels)
{
    std::set<int> seen;
    for (const auto &e : mesh.elements) {
        if (!seen.insert(e.regionAttribute).second) continue;
        auto &l = labels.at(e.regionAttribute-1);
        l.x = l.y = 0.;
        for (auto i : e.nodes) {
            l.x += mesh.nodes[i].x/3.;
            l.y += mesh.nodes[i].y/3.;
        }
    }
    check(seen.size() == labels.size(), "unused region in control");
}

// Draw two separate annular meshes meeting a fixed circular sliding band.
InstancedMesh machine(int level)
{
    InstancedMesh m;
    const int count = 16*level;
    const double halfWidth = .001/level;
    for (int side : {0,1}) {
        m.templates.emplace_back();
        auto &t = m.templates.back();
        auto &mesh = t.localMesh;
        t.seams = {{"start", {}}, {"end", {}}, {"band", {}}};
        m.templateLabels.push_back({label(2), label(1, side, 80), label(0)});
        std::vector<MeshIndex> last;
        if (!side) {
            mesh.nodes.push_back({0.,0.});
            last.assign(count+1,0);
            for (int s : {0,1}) t.seams[s].orderedNodes.push_back(0);
        }
        auto row = [&](double r, int region, bool band, bool pin = false) {
            std::vector<MeshIndex> line;
            for (int j = 0; j <= count; ++j) {
                const double a = .5*pi*j/count;
                const MeshIndex v = mesh.nodes.size();
                mesh.nodes.push_back({r*std::cos(a),r*std::sin(a),pin ? 2 : 0});
                line.push_back(v);
                if (!j || last.empty()) continue;
                const auto p = last[j-1], q = last[j];
                if (j%2 || p == q) {
                    mesh.elements.push_back({{p, v-1, v}, region});
                    if (p != q) mesh.elements.push_back({{p,v,q}, region});
                } else {
                    mesh.elements.push_back({{p,v-1,q}, region});
                    mesh.elements.push_back({{q,v-1,v}, region});
                }
            }
            t.seams[0].orderedNodes.push_back(line.front());
            t.seams[1].orderedNodes.push_back(line.back());
            if (band) t.seams[2].orderedNodes = line;
            last = std::move(line);
        };
        if (!side) {
            for (int k = 1; k <= 6*level; ++k) row(.032*k/(6*level), 1, false);
            for (int k = 1; k <= 2*level; ++k) row(.032+.008*k/(2*level), 2, false);
            for (int k = 1; k <= level; ++k)
                row(rotor + (.002-halfWidth)*k/level, 3, k == level);
        } else {
            row(middle+halfWidth, 3, true);
            for (int k = 1; k <= level; ++k) row(middle+halfWidth+(.002-halfWidth)*k/level, 3, false);
            for (int k = 1; k <= 2*level; ++k) row(stator+.008*k/(2*level), 2, false);
            for (int k = 1; k <= 2*level; ++k) row(.052+.008*k/(2*level), 1, false, k == 2*level);
        }
        edges(mesh);
        placeLabels(mesh, m.templateLabels.back());
        for (std::size_t j = 0; j < 4; ++j) {
            MeshInstance instance;
            instance.templateIndex = side;
            instance.transform.rotationDegrees = j*90.;
            instance.seamConnections.push_back({1, 4*side + (j+1)%4, 0});
            InstanceRegionOverride drive;
            drive.sourceBlockLabel = 1;
            drive.currentScale = (side ? (j == 0 || j == 3) : j < 2) ? 1. : -1.;
            instance.regionOverrides.push_back(drive);
            m.instances.push_back(instance);
        }
    }
    AirGapCoupling gap;
    gap.innerTemplate = 0;
    gap.outerTemplate = 1;
    gap.innerSeam = gap.outerSeam = 2;
    gap.innerRadiusMetres = middle-halfWidth;
    gap.outerRadiusMetres = middle+halfWidth;
    gap.boundaryName = "band";
    m.airGapCouplings.push_back(gap);
    return m;
}

// Redraw from physical radii. Align a fresh stator grid to the nearest
// rotor column and interpolate the remaining angle in meshed air.
InstancedMesh drawing(int level, Pose p)
{
    InstancedMesh m;
    m.instances.emplace_back();
    m.templates.emplace_back();
    // Each quadrant carries its own signed 80 turns. Combining the
    // two like-polarity regions would halve the current density.
    m.templateLabels = {{label(2),label(0),label(1,0,80),label(1,0,80),
                         label(1,0,-80),label(1,0,-80),label(1,1,80),label(1,1,-80),
                         label(1,1,-80),label(1,1,80),label(2)}};
    auto &mesh = m.templates.front().localMesh;
    const int n = 80*level;
    const double step = 2*pi/n, angle = std::remainder(p.degrees,360.)*rad;
    const int shift = std::lround(angle/step);
    mesh.nodes.push_back({p.x,p.y});
    std::vector<MeshIndex> previous(n,0);
    auto layer = [&](double r, int region, bool pin = false) {
        std::vector<MeshIndex> current;
        const double w = std::clamp((stator-r)/(stator-rotor),0.,1.);
        for (int j = 0; j < n; ++j) {
            const double a = j*step + w*angle + (1.-w)*shift*step;
            current.push_back(mesh.nodes.size());
            mesh.nodes.push_back({w*p.x+r*std::cos(a),w*p.y+r*std::sin(a),pin ? 2 : 0});
        }
        for (int j = 0; j < n; ++j) {
            const int k = (j+1)%n, statorIndex = (j+shift+n)%n;
            const int attr = region == 3 ? 3 + j/(n/4) :
                region == 5 ? 7 + statorIndex/(n/4) : region;
            const auto a = previous[j], b = current[j], c = current[k], d = previous[k];
            if (j%2 && a != d) {
                mesh.elements.push_back({{a,b,d}, attr});
                mesh.elements.push_back({{d,b,c}, attr});
            } else {
                mesh.elements.push_back({{a,b,c}, attr});
                if (a != d) mesh.elements.push_back({{a,c,d}, attr});
            }
        }
        previous = std::move(current);
    };
    for (int k = 1; k <= 8*level; ++k) layer(.032*k/(8*level), 1);
    for (int k = 1; k <= 3*level; ++k) layer(.032+.008*k/(3*level), 3);
    for (int k = 1; k <= 4*level; ++k) layer(rotor+.004*k/(4*level), 2);
    for (int k = 1; k <= 3*level; ++k) layer(stator+.008*k/(3*level), 5);
    for (int k = 1; k <= 2*level; ++k) layer(.052+.008*k/(2*level), 11, k == 2*level);
    edges(mesh);
    placeLabels(mesh, m.templateLabels.back());
    return m;
}

struct Run {
    std::shared_ptr<FSolverAnalysisBackend> backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session;
    Run(InstancedMesh m, bool sliding, bool native)
        : session(ModelDefinition(problem(sliding)), backend)
    {
        session.setNativeInstanced(native);
        session.setInstancedMesh(std::move(m));
    }
    void open(FPProc &post) {
        const auto &model = session.model().problem();
        check(session.nativeInstanced() ? post.OpenNativeDocument(model,*backend) :
              post.OpenDocument(model,backend->solvedSolver(),backend->solvedSystem()), "postprocessing");
    }
};

double coenergy(FPProc &post)
{
    for (auto &l : post.blocklist) l.IsSelected = true;
    CComplex band = 0.;
    if (!post.agelist.empty())
        check(post.gapTimeAvgStoredEnergyIntegral("band",band) == FPProcError::NoError, "band energy");
    return post.BlockIntegral(17).re + band.re;
}

void convergence()
{
    double first = 0., error = 0.;
    for (int level : {1,2,3}) {
        Pose pose;
        Run band(machine(level),true,true), redraw(drawing(level,pose),false,false);
        Displacement2D f;
        f.collar = Displacement2D::Collar{rotor,middle-.001/level-1.e-12,pose.x,pose.y};
        band.session.setDisplacements({{0,f},{1,f},{2,f},{3,f}});
        band.session.solve();
        redraw.session.solve();
        FPProc a,b;
        band.open(a);
        redraw.open(b);
        const double w = coenergy(a), ref = coenergy(b);
        error = std::abs(w-ref)/ref;
        if (level == 1) first = error;
        std::cout << "K2 level=" << level << " band_J=" << w << " redraw_J=" << ref
                  << " relative=" << error << " flux=" << a.GetFluxLinkage(0).re
                  << " redraw_flux=" << b.GetFluxLinkage(0).re << std::endl;
    }
    check(error < first && error < .01, "band did not converge to redraw");
}
} // namespace

int main()
{
    try {
        std::cout << std::setprecision(12);
        convergence();
    } catch (const std::exception &e) {
        std::cerr << "eccentric machine: " << e.what() << '\n';
        return 1;
    }
}
