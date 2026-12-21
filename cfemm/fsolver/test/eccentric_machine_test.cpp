// Full-field control for the rotating band. The sliding machine consists
// of eight welded quadrants. The independent redraw uses one complete
// disk with a different pitch and ordinary air elements across the gap.
#include "LinearMotionCheck.h"
#include "NonlinearMotionCheck.h"
#include "CBoundaryProp.h"
#include "CPointProp.h"
#include "FullRingTraction.h"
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
    double amplitude = 0., phase = 0.;
    unsigned order = 2;
};

enum class Drive { Balanced, Open, Reversed, Independent, Saturated, NonlinearSlot };

std::unique_ptr<FemmProblem> problem(bool sliding, Drive drive)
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
        if (name == "Coil") m->Cduct = 56.;
        if (name == "Iron" && (drive == Drive::Saturated || drive == Drive::NonlinearSlot)) {
            m->mu_x = m->mu_y = 1000.;
            m->Bdata = {0.,.5,1.,1.5,2.};
            m->Hdata = {0.,100.,500.,2000.,10000.};
            m->BHpoints = 5;
        }
        p->blockproplist.push_back(std::move(m));
    }
    for (const std::string name : {"field", "armature", "slot"}) {
        if (name == "slot" && drive != Drive::Independent && drive != Drive::NonlinearSlot) continue;
        auto c = std::make_unique<CMCircuit>();
        c->CircName = name;
        c->CircType = 1;
        double amps = name == "field" ? 40. : name == "slot" ? -12. : 24.;
        if (drive == Drive::Open && name == "armature") amps = 0.;
        if (drive == Drive::Saturated) amps *= 2.;
        if (drive == Drive::NonlinearSlot) amps *= 1.75;
        c->Amps = amps;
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
InstancedMesh drawing(int level, Pose p, int air = 1, int solid = 1)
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
            const double radius = r + w*std::min(r/rotor,1.)*p.amplitude*
                std::cos(p.order*(j*step-p.phase*rad));
            current.push_back(mesh.nodes.size());
            mesh.nodes.push_back({w*p.x+radius*std::cos(a),w*p.y+radius*std::sin(a),pin ? 2 : 0});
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
    const int ns = level*solid, na = level*air;
    for (int k = 1; k <= 8*ns; ++k) layer(.032*k/(8*ns), 1);
    for (int k = 1; k <= 3*ns; ++k) layer(.032+.008*k/(3*ns), 3);
    for (int k = 1; k <= 4*na; ++k) layer(rotor+.004*k/(4*na), 2);
    for (int k = 1; k <= 3*ns; ++k) layer(stator+.008*k/(3*ns), 5);
    for (int k = 1; k <= 2*ns; ++k) layer(.052+.008*k/(2*ns), 11, k == 2*ns);
    edges(mesh);
    placeLabels(mesh, m.templateLabels.back());
    return m;
}

struct Run {
    std::shared_ptr<FSolverAnalysisBackend> backend = std::make_shared<FSolverAnalysisBackend>();
    AnalysisSession session;
    Run(InstancedMesh m, bool sliding, bool native, Drive drive = Drive::Balanced)
        : session(ModelDefinition(problem(sliding,drive)), backend)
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

void sweep()
{
    using Motion = AnalysisSession::RotorMotion;
    for (const auto &motion : {Motion{rotor,.041-1.e-12,.00045,-.0002},
                               Motion{rotor,.041-1.e-12,0.,0.,.00045,-.0002},
                               Motion{rotor,.041-1.e-12,.00025,.0001,.0003,-.00015}}) {
        Run reused(machine(1),true,true);
        auto &s = reused.session;
        reused.backend->setNativeLinearQualification(true);
        s.setNativeWarmStart(true);
        const auto id = s.model().airGap("band");
        const bool dynamicOnly = motion.staticX == 0. && motion.staticY == 0.;
        std::size_t step = 0;
        double worst = 0.;
        for (double degrees : {0., 13.125, 373.125, -6.375, -366.375, 359.5, 0.}) {
            s.setEccentricPosition(id, motion, degrees);
            const auto trial = s.solve();
            const double a = degrees*rad;
            const double x = motion.staticX + motion.dynamicX*std::cos(a) - motion.dynamicY*std::sin(a);
            const double y = motion.staticY + motion.dynamicX*std::sin(a) + motion.dynamicY*std::cos(a);
            const auto view = s.logicalView();
            double u,v;
            view->nodeCoordinates(view->nodeFor(0,0),u,v);
            check(std::hypot(u*std::cos(a)-v*std::sin(a)-x, u*std::sin(a)+v*std::cos(a)-y) < 1.e-14,
                  "physical centre differs from specified orbit");
            const auto &report = reused.backend->nativeSolveReport();
            const bool eligible = step && (dynamicOnly || step == 2 || step == 4);
            check(report.first.seedUsed == eligible, "wrong seed eligibility at " + std::to_string(step));
            Run fresh(machine(1),true,false);
            fresh.session.setEccentricPosition(fresh.session.model().airGap("band"),motion,degrees);
            auto checkField = xfemm_test::compareNodalSolutions(fresh.session.solve(), trial);
            check(checkField.passed,checkField.message);
            worst = std::max(worst,checkField.maxAbsoluteError);
            if (step == 1 || step == 3) {
                Run independent(drawing(1,{degrees,x,y}),false,false);
                independent.session.solve();
                FPProc a,b;
                reused.open(a);
                independent.open(b);
                const double w = coenergy(a), ref = coenergy(b);
                std::cout << "K3 angle=" << degrees << " band_J=" << w << " redraw_J=" << ref << std::endl;
                check(std::abs(w-ref) < .03*ref, "rotated redraw coenergy mismatch");
            }
            check(reused.backend->preparationWork().orderings == 1 && !s.materializationCount(),
                  "unexpected ordering or expansion during sweep");
            ++step;
        }
        check(s.viewGenerationCount() == (dynamicOnly ? 1u : 5u), "unexpected geometry refresh");
        const auto before = s.logicalView();
        auto invalid = motion;
        invalid.dynamicX = .003;
        try {
            s.setEccentricPosition(id, invalid, 25.);
            throw std::runtime_error("accepted collapsed orbit");
        } catch (const std::runtime_error &e) {
            check(std::string(e.what()).find("clearance") != std::string::npos &&
                  s.logicalView() == before && s.airGapPositioning().at("band").first == 0. &&
                  reused.backend->hasNativeSessionResult(), "failed motion changed pose or solution");
        }
        std::cout << "K3 static_x=" << motion.staticX << " dynamic_x=" << motion.dynamicX
                  << " views=" << s.viewGenerationCount() << " max_dA=" << worst << std::endl;
    }
}

// Compare Cartesian B in the stator frame at common physical locations.
// The inner probes are on the rotating side of the sliding band.
double fieldError(FPProc &band, FPProc &redraw, double angle)
{
    band.Smooth = redraw.Smooth = true;
    double delta = 0., norm = 0.;
    for (double r : {.04075,.04325}) {
        const double a = r < middle ? angle : 0.;
        for (int j = 0; j < 64; ++j) {
            const double t = (j+.37)*2*pi/64;
            CMPointVals b, ref;
            check(band.GetPointValues(r*std::cos(t-a),r*std::sin(t-a),b) &&
                  redraw.GetPointValues(r*std::cos(t),r*std::sin(t),ref), "missing field probe");
            const double dx = b.B1.re*std::cos(a)-b.B2.re*std::sin(a)-ref.B1.re;
            const double dy = b.B1.re*std::sin(a)+b.B2.re*std::cos(a)-ref.B2.re;
            delta += dx*dx+dy*dy;
            norm += ref.B1.re*ref.B1.re+ref.B2.re*ref.B2.re;
        }
    }
    return std::sqrt(delta/norm);
}

void oval()
{
    constexpr int level = 2, count = 16*level;
    Run band(machine(level),true,true);
    auto &s = band.session;
    const auto id = s.model().airGap("band");
    AnalysisSession::RotorMotion motion{rotor,middle-.001/level-1.e-12};
    motion.radialAmplitude = .0002;
    motion.phaseDegrees = 22.5;
    for (unsigned order : {2u,3u}) {
        motion.order = order;
        for (double degrees : {13.125,-28.75}) {
            s.setEccentricPosition(id,motion,degrees);
            s.solve();
            const auto view = s.logicalView();
            double lo = stator, hi = 0.;
            for (int i = 0; i < 4; ++i) {
                for (int j = 0; j <= count; ++j) {
                    double x,y;
                    view->nodeCoordinates(view->nodeFor(i,1+(8*level-1)*(count+1)+j),x,y);
                    const double theta = (90.*(i+double(j)/count)+degrees)*rad;
                    const double radius = rotor+motion.radialAmplitude*
                        std::cos(order*(theta-(motion.phaseDegrees+degrees)*rad));
                    const double gap = stator-std::hypot(x,y);
                    check(std::abs(gap-(stator-radius)) < 1.e-14, "incorrect rotor phase");
                    lo = std::min(lo,gap);
                    hi = std::max(hi,gap);
                }
            }
            check(std::abs(lo-.0038) < 1.e-14 && std::abs(hi-.0042) < 1.e-14, "wrong extrema");
            Run other(drawing(level,{degrees,0.,0.,motion.radialAmplitude,motion.phaseDegrees,order}),
                      false,false);
            other.session.solve();
            FPProc a,b;
            band.open(a);
            other.open(b);
            const double field = fieldError(a,b,degrees*rad);
            const double ref = coenergy(b), energy = std::abs(coenergy(a)-ref)/ref;
            std::cout << "K4 order=" << order << " angle=" << degrees << " B_relative=" << field
                      << " energy_relative=" << energy << std::endl;
            check(field < .05 && energy < .03, "shape disagrees with rotated redraw");
        }
    }
    check(band.backend->preparationWork().orderings == 1, "shape reordered graph");
    motion.radialAmplitude = .002;
    try {
        s.setEccentricPosition(id,motion,0.);
        throw std::runtime_error("accepted oversized lobe");
    } catch (const std::runtime_error &e) {
        check(std::string(e.what()).find("clearance") != std::string::npos, e.what());
    }
}

PlanarLoad ageLoad(FPProc &post)
{
    return xfemm_test::motionLoad(post,"band");
}

// Split the rotor-side air from the four solids so the moving middle
// row of the collar has its own factors. Leave stator air with its tile.
std::shared_ptr<ElementPartition> collarPlan(const LogicalMeshView &view, bool global)
{
    std::vector<ElementPartition::Range> ranges;
    for (MeshIndex e = 0; e < view.elementCount(); ++e) {
        const auto tile = view.elementProvenance(e).instanceIndex;
        const auto owner = tile < 4 && view.elementRegionAttribute(e) == 3 ?
            (global ? ElementPartition::Global : tile+8) : tile;
        if (ranges.empty() || ranges.back().owner != owner)
            ranges.push_back({e,e+1,owner});
        else
            ++ranges.back().end;
    }
    return std::make_shared<ElementPartition>(view,std::move(ranges));
}

// Run the same absolute motion sequence on every path. The materialised
// session solves again at each point so the G5 control cannot go stale.
void linearMotion()
{
    using Motion = AnalysisSession::RotorMotion;
    for (const auto policy : {NativeRecovery::None, NativeRecovery::KeepFactors, NativeRecovery::Implicit})
        for (bool global : {false,true}) {
            const bool ordinary = policy == NativeRecovery::None;
            if (ordinary && global) continue;
            Run flat(machine(2),true,false), run(machine(2),true,true);
            run.session.prepareMesh();
            if (!ordinary)
                run.backend->setNativeAssemblyPartition(
                    collarPlan(*run.session.logicalView(),global),{},true,policy,true);
            const auto compare = [&](const char *pose, Motion m, double angle, std::size_t hits) {
                for (auto *s : {&flat.session,&run.session})
                    s->setEccentricPosition(s->model().airGap("band"),m,angle);
                const auto result = xfemm_test::compareCircuitEnergySessions(
                    flat.session,*flat.backend,run.session,*run.backend);
                check(result.passed,result.message);
                xfemm_test::checkMotionSolve(*run.backend,policy,global ? 8 : 12,global ? 512 : 0,hits);
                check(flat.backend->preparationWork().orderings == 1,"materialised ordering changed");
                FPProc a,b;
                flat.open(a);
                run.open(b);
                const auto f = ageLoad(a), g = ageLoad(b);
                const double force = std::hypot(f.fx-g.fx,f.fy-g.fy), torque = std::abs(f.torque-g.torque);
                check(force < 1.e-5 && torque < 1.e-5,"recovered AGE load mismatch");
                std::cout << "N3 pose=" << pose << " angle=" << angle
                          << " air=" << (ordinary ? "none" : global ? "global" : "panels")
                          << " path=" << (ordinary ? "native" :
                                policy == NativeRecovery::Implicit ? "implicit" : "explicit");
                xfemm_test::logMotionSolve(result,*run.backend,result.baseline.maximumHError,force,torque);
            };
            Motion m{rotor+1.e-12,.0415-1.e-12,0.,0.,.0003,-.00015};
            compare("initial",m,0.,0);
            compare("rigid",m,13.125,global ? 8 : 12);
            m.fixedRadius = .04125;
            compare("collar",m,13.125,8);
            m.staticX = .0002;
            compare("mixed",m,-6.375,4);
            m.radialAmplitude = .00012;
            compare("oval",m,-6.375,4);
            m.phaseDegrees = 17.;
            m.order = 3;
            compare("lobed",m,0.,4);
        }
}

void motionReuse()
{
    using Motion = AnalysisSession::RotorMotion;
    using Source = NativeReuseStatistics::Source;
    Run control(machine(2),true,true), cached(machine(2),true,true);
    control.session.prepareMesh();
    cached.session.prepareMesh();
    auto plan = collarPlan(*control.session.logicalView(),false);
    control.backend->setNativeAssemblyPartition(plan,{},true,NativeRecovery::KeepFactors);
    control.backend->setNativePartitionTracing(true);
    cached.backend->setNativeAssemblyPartition(plan,{},true,NativeRecovery::KeepFactors,true);

    // N1 compares independently assembled rows on the forced-rebuild side.
    // For this fixture every tile has a distinct exact operator.
    enum class Change { Cold, Angle, Collar, Rotor, Wrap, Current };
    const auto compare = [&](const char *name, Motion m, double degrees, Change change) {
        for (auto *s : {&control.session,&cached.session}) {
            s->setEccentricPosition(s->model().airGap("band"),m,degrees);
            if (change == Change::Current)
                s->setCircuitCurrent(s->model().circuit("armature"),-12.);
        }
        const auto x = control.session.solve(), y = cached.session.solve();
        const auto field = xfemm_test::compareNodalSolutions(x,y);
        check(field.passed,field.message);
        const auto &changes = control.backend->nativePartitionChanges();
        const auto &a = control.backend->nativeSolveReport().first.retained;
        const auto &b = cached.backend->nativeSolveReport().first.retained;
        const auto &r = b.reuse;
        check(a.recovered && b.recovered && a.reuse.factorBuilds == 12 && a.reuse.schurBuilds == 12 &&
              a.reuse.loadBuilds == 12 && !a.reuse.factorHits && !a.reuse.schurHits &&
              r.decisions.size() == 12 && r.loadBuilds == 12 && changes.domains.size() == 12 &&
              changes.cold == (change == Change::Cold), "incomplete motion controls");
        std::size_t factors = 0, schurs = 0;
        for (const auto &item : changes.domains) {
            const auto id = item.first;
            const auto &d = item.second;
            const auto &decision = r.decisions.at(id);
            const bool moving = (change == Change::Rotor && (id < 4 || id >= 8)) ||
                                (change == Change::Collar && id >= 8);
            check((d.touchedElements != 0) == moving && (d.movedNodes != 0) == moving &&
                  d.factorInvalid() == (changes.cold || moving) &&
                  d.schurInvalid() == (changes.cold || moving), "wrong extent of motion");
            check(decision.factor == (d.factorInvalid() ? Source::Built : Source::SameOwner) &&
                  decision.schur == (d.schurInvalid() ? Source::Built : Source::SameOwner),
                  "cache disagrees with independently rebuilt owner " + std::to_string(id));
            if (change == Change::Current)
                check(d.loadInvalid() == (id >= 4 && id < 8), "wrong coil invalidation");
            factors += d.factorInvalid();
            schurs += d.schurInvalid();
        }
        check(r.factorBuilds == factors && r.schurBuilds == schurs &&
              r.factorHits == 12-factors && r.schurHits == 12-schurs &&
              !r.withinSolveHits && (change != Change::Angle || changes.interfaceChanged) &&
              (change != Change::Wrap || !changes.interfaceChanged),
              "incorrect motion reuse");
        for (auto *run : {&control,&cached})
            check(!run->session.materializationCount() && run->backend->nativeOrderingBuildCount() == 1 &&
                  !run->backend->nativeSolveReport().first.seedUsed, "unexpected expansion, ordering or seed");

        FPProc p,q;
        control.open(p);
        cached.open(q);
        const auto f = ageLoad(p), g = ageLoad(q);
        const double force = std::hypot(f.fx-g.fx,f.fy-g.fy), torque = std::abs(f.torque-g.torque);
        const double energy = std::abs(coenergy(p)-coenergy(q));
        const double fluxDensity = fieldError(p,q,0.); // both use the same drawn frame
        double flux = 0.;
        for (int i : {0,1}) {
            const double delta = abs(p.GetFluxLinkage(i)-q.GetFluxLinkage(i));
            check(delta < 1.e-9, "different recovered circuit linkages");
            flux = std::max(flux,delta);
        }
        check(force < 1.e-7 && torque < 1.e-8 && energy < 1.e-8 &&
              fluxDensity < 1.e-7, "different recovered motion fields or loads");
        std::cout << "N2 pose=" << name << " angle=" << degrees << " moved=" << changes.movedNodes
                  << " builds=" << factors << " hits=" << r.factorHits << " dA=" << field.maxAbsoluteError
                  << " relB=" << fluxDensity << " dF=" << force << " dT=" << torque
                  << " dW=" << energy << " dFlux=" << flux << " R=" << b.fullResidual << std::endl;
    };
    Motion m{rotor+1.e-12,.0415-1.e-12,0.,0.,.0003,-.00015};
    compare("initial",m,0.,Change::Cold);
    for (double angle : {13.125,-6.375,359.5,0.})
        compare("rigid",m,angle,Change::Angle);
    m.fixedRadius = .04125;
    compare("collar",m,0.,Change::Collar);
    m.staticX = .0002;
    for (double angle : {0.,13.125,-6.375,0.})
        compare("mixed",m,angle,Change::Rotor);
    m.dynamicX = m.dynamicY = 0.;
    compare("static",m,0.,Change::Rotor);
    compare("static",m,13.125,Change::Rotor);
    compare("wrap",m,373.125,Change::Wrap);
    compare("static",m,0.,Change::Rotor);
    m.radialAmplitude = .00012;
    compare("oval",m,0.,Change::Rotor);
    m.phaseDegrees = 17.;
    m.order = 3;
    compare("lobed",m,0.,Change::Rotor);
    auto invalid = m;
    invalid.dynamicX = .003;
    auto &s = cached.session;
    const auto before = s.logicalView();
    try {
        s.setEccentricPosition(s.model().airGap("band"),invalid,25.);
        throw std::runtime_error("accepted collapsed orbit");
    } catch (const std::runtime_error &e) {
        check(std::string(e.what()).find("clearance") != std::string::npos &&
              s.logicalView() == before && cached.backend->hasNativeSessionResult(),
              "rejected motion damaged previous solution");
    }
    compare("reversal",m,0.,Change::Current);
}

PlanarLoad weightedLoad(FPProc &post)
{
    // Iron core and all four moving coil regions in the conforming drawing.
    check(post.blocklist.size() == 11, "unexpected redraw labels");
    for (std::size_t i = 0; i < post.blocklist.size(); ++i)
        post.blocklist[i].IsSelected = i == 0 || (i >= 2 && i <= 5);
    post.bHasMask = false;
    check(post.MakeMask() && post.bHasMask, "redraw rotor mask");
    return {post.BlockIntegral(18).re,post.BlockIntegral(19).re,post.BlockIntegral(22).re,0.,0.};
}

double work(int level, Pose p)
{
    Run redraw(drawing(level,p),false,false);
    redraw.session.solve();
    FPProc post;
    redraw.open(post);
    return coenergy(post);
}

PlanarLoad derivative(int level, Pose p, double step, double degrees)
{
    auto central = [&](double Pose::*member, double h) {
        auto left = p, right = p;
        left.*member -= h;
        right.*member += h;
        return (work(level,right)-work(level,left))/(2*h);
    };
    // Independent translations in stator axes and a rotation holding C fixed.
    return {central(&Pose::x,step),central(&Pose::y,step),
            central(&Pose::degrees,degrees)/rad,p.x,p.y};
}

double winding(FPProc &post, int circuit)
{
    double value = 0.;
    for (auto &l : post.blocklist) l.IsSelected = false;
    for (auto &l : post.blocklist) {
        if (l.InCircuit != circuit) continue;
        l.IsSelected = true;
        const double area = post.BlockIntegral(5).re;
        check(area > 0., "empty coil");
        value += l.Turns*post.BlockIntegral(1).re/area;
        l.IsSelected = false;
    }
    return value;
}

// Combine the independent stator quadrant from K6 with the same five-point
// steel law as its saturation case. Keep the original full annulus.
void nonlinearMotion()
{
    using Path = xfemm_test::NewtonPath;
    using Motion = AnalysisSession::RotorMotion;
    using Field = xfemm_test::NonlinearField;
    constexpr int level = 2;
    const auto sliding = [] {
        auto mesh = machine(level);
        mesh.instances[4].regionOverrides[0].circuit = 2;
        return mesh;
    };
    struct Point {
        const char *name;
        Motion motion;
        double angle, slot;
        bool eligible;
    };
    Motion m{rotor+1.e-12,.0415-1.e-12,0.,0.,.0003,-.00015};
    std::vector<Point> points{{"initial",m,0.,42.,false},{"rigid",m,13.125,42.,true}};
    m.fixedRadius = .04125;
    points.push_back({"collar",m,13.125,42.,false});
    m.staticX = .0002;
    points.push_back({"mixed",m,-6.375,42.,false});
    points.push_back({"asymmetric",m,-6.375,37.,true});
    m.radialAmplitude = .00012;
    points.push_back({"oval",m,-6.375,37.,false});
    points.push_back({"repeat",m,-6.375,37.,true});
    m.phaseDegrees = 17.;
    m.order = 3;
    points.push_back({"lobed",m,0.,37.,false});
    const auto drive = [](Run &run, const Point &p) {
        auto &s = run.session;
        s.setEccentricPosition(s.model().airGap("band"),p.motion,p.angle);
        s.setCircuitCurrent(s.model().circuit("slot"),p.slot);
    };
    // Redraw at the physical centre. The dynamic displacement is specified
    // in the rotor frame, while the redraw takes stator-frame coordinates.
    std::vector<Field> controls;
    for (const auto &p : points) {
        Run fresh(sliding(),true,true,Drive::NonlinearSlot);
        fresh.session.setNativeWarmStart(true);
        drive(fresh,p);
        // Keep the original G5 controls independent of the checked M7
        // stopping rule. Compare converged fields across the two rules.
        Run flat(sliding(),true,false,Drive::NonlinearSlot), band(sliding(),true,true,Drive::NonlinearSlot);
        drive(flat,p);
        drive(band,p);
        xfemm_test::CircuitEnergyOptions options;
        options.field.maximumRelativeResidual = .02;
        TrialSolution materialised;
        const auto same = xfemm_test::compareCircuitEnergySessions(
            flat.session,*flat.backend,band.session,*band.backend,options,&materialised);
        check(same.passed,same.message);
        const auto &f = p.motion;
        const double angle = p.angle*rad;
        Pose pose{p.angle,f.staticX+f.dynamicX*std::cos(angle)-f.dynamicY*std::sin(angle),
                  f.staticY+f.dynamicX*std::sin(angle)+f.dynamicY*std::cos(angle),
                  f.radialAmplitude,f.phaseDegrees,f.order};
        auto d = drawing(level,pose);
        d.templateLabels[0][6].InCircuit = 2;
        Run redraw(std::move(d),false,false,Drive::NonlinearSlot);
        redraw.session.setCircuitCurrent(redraw.session.model().circuit("slot"),p.slot);
        FPProc a,b;
        controls.push_back(xfemm_test::solveMotion(fresh.session,*fresh.backend,Path::Ordinary,
                            "fresh",p.name,false,"band",{70.,42.,p.slot},nullptr,a));
        const auto &field = controls.back();
        const auto nodal = xfemm_test::compareNodalSolutions(materialised,field.trial);
        check(nodal.passed,nodal.message);
        check(field.peak > 1.5 && field.peak <= 2.,"iron outside saturation test range");
        redraw.session.solve();
        redraw.open(b);
        const auto stress = weightedLoad(b);
        const double ref = coenergy(b), energy = std::abs(coenergy(a)-ref)/ref;
        const auto &age = field.load;
        const double force = .1+.15*std::max(std::abs(stress.fx),std::abs(stress.fy));
        double flux = 0.;
        for (int i : {0,1,2}) {
            const double truth = b.GetFluxLinkage(i).re;
            const double diff = std::abs(field.flux[i]-truth);
            const double limit = 2.e-6+.05*std::abs(truth);
            check(diff < limit && std::abs(winding(a,i)-winding(b,i)) < limit,
                  "independent nonlinear linkage mismatch");
            flux = std::max(flux,diff);
        }
        std::cout << "N4 redraw=" << p.name << " Fx=" << stress.fx << " Fy=" << stress.fy
                  << " torque=" << stress.torque << " relW=" << energy << " dFlux=" << flux
                  << " dA=" << nodal.maxAbsoluteError << " g5_dB=" << same.baseline.maximumBError
                  << " g5_dH=" << same.baseline.maximumHError << std::endl;
        check(energy < .03 && std::abs(age.fx-stress.fx) < force && std::abs(age.fy-stress.fy) < force &&
              std::abs(age.torque-stress.torque) < .02+.15*std::abs(stress.torque),
              "independent nonlinear stress mismatch");
    }
    struct Method { Path path; bool global; const char *name; };
    for (const auto method : {Method{Path::Ordinary,false,"ordinary"},
                              Method{Path::Exact,false,"panels"}, Method{Path::Exact,true,"global"},
                              Method{Path::Hybrid,true,"hybrid"}, Method{Path::Lagged,false,"lagged"}}) {
        const auto path = method.path;
        for (bool warm : {false,true}) {
            Run run(sliding(),true,true,Drive::NonlinearSlot);
            auto &s = run.session;
            auto &backend = *run.backend;
            s.setNativeWarmStart(true);
            s.prepareMesh();
            if (path != Path::Ordinary) {
                const auto plan = collarPlan(*s.logicalView(),method.global);
                if (path == Path::Exact)
                    backend.setNativeNewtonPartition(plan,false,{},true);
                else if (path == Path::Hybrid)
                    backend.setNativeHybridPartition(plan);
                else
                    backend.setNativeLaggedPartition(plan);
            }
            const std::string name = std::string(method.name) + (warm ? "-warm" : "-cold");
            for (std::size_t i = 0; i < points.size(); ++i) {
                const auto &p = points[i];
                if (!warm && i) {
                    s.setNativeWarmStart(false);
                    s.setNativeWarmStart(true);
                }
                drive(run,p);
                FPProc post;
                const auto field = xfemm_test::solveMotion(s,backend,path,name,p.name,warm && p.eligible,
                                      "band",{70.,42.,p.slot},&controls[i],post);
                check(field.peak > 1.5 && field.peak <= 2.,"lost in-range saturation");
                if (std::string(p.name) == "oval")
                    xfemm_test::rejectMotion(s,backend,"band",p.motion,field);
                if (warm && std::string(p.name) == "repeat")
                    check(backend.nativeSolveReport().first.assemblies == 1,
                          "rejected motion lost the converged seed");
            }
        }
    }
}

void drives()
{
    struct Case { const char *name; Drive drive; Pose p; };
    for (const auto &c : {Case{"cancellation",Drive::Open,{0.,0.,0.}},
                          Case{"open",Drive::Open,{23.,.00045,0.}},
                          Case{"reversed",Drive::Reversed,{-14.,-.00045,0.}},
                          Case{"independent",Drive::Independent,{6.,0.,.00045}},
                          Case{"saturated",Drive::Saturated,{9.,0.,-.00045}}}) {
        constexpr int level = 2;
        const Pose p = c.p;
        auto m = machine(level), d = drawing(level,p);
        if (c.drive == Drive::Reversed) {
            m.templateLabels[1][1].Turns *= -1;
            for (int i = 6; i <= 9; ++i) d.templateLabels[0][i].Turns *= -1;
        }
        if (c.drive == Drive::Independent) {
            m.instances[4].regionOverrides[0].circuit = 2;
            d.templateLabels[0][6].InCircuit = 2;
        }
        Run band(m,true,true,c.drive), flat(m,true,false,c.drive), redraw(d,false,false,c.drive);
        for (auto *s : {&band.session,&flat.session})
            s->setEccentricPosition(s->model().airGap("band"),
                {rotor,middle-.001/level-1.e-12,p.x,p.y},p.degrees);
        std::cout << "K6 drive=" << c.name << std::endl;
        xfemm_test::CircuitEnergyOptions options;
        options.field.maximumRelativeResidual = .02;
        const auto result = xfemm_test::compareCircuitEnergySessions(
            flat.session,*flat.backend,band.session,*band.backend,options);
        check(result.passed,result.message);
        redraw.session.solve();
        FPProc a,b,f;
        band.open(a);
        flat.open(f);
        redraw.open(b);
        const double ref = coenergy(b), delta = std::abs(coenergy(a)-ref)/ref;
        const auto age = ageLoad(a), stress = weightedLoad(b);
        std::cout << "K6 energy_error=" << delta << " Fx=" << age.fx << " Fy=" << age.fy
                  << " T=" << age.torque << " refFx=" << stress.fx << " refFy=" << stress.fy
                  << " refT=" << stress.torque << " dA=" << result.baseline.nodal.maxAbsoluteError
                  << " dB=" << result.baseline.maximumBError << std::endl;
        const auto &expected = band.session.model().problem().circproplist;
        for (std::size_t i = 0; i < expected.size(); ++i) {
            const auto &id = dynamic_cast<const CMCircuit &>(*expected[i]);
            for (auto *post : {&a,&b,&f}) {
                const auto &circuit = post->circproplist.at(i);
                check(circuit.CircName == id.CircName && abs(circuit.Amps-id.Amps) < 1.e-12,
                      "changed excitation or phase");
            }
            const auto v = f.GetVoltageDrop(i);
            const double flux = a.GetFluxLinkage(i).re, truth = b.GetFluxLinkage(i).re;
            std::cout << "K6 coil=" << id.CircName << " I=" << id.Amps.re << " V=" << v.re
                      << " flux=" << flux << " redraw=" << truth << std::endl;
            check(abs(a.GetVoltageDrop(i)-v) < 1.e-10+1.e-6*abs(v) &&
                  std::abs(flux-f.GetFluxLinkage(i).re) < 1.e-9+1.e-5*std::abs(flux),
                  "public postprocessors disagree");
            check(std::abs(flux-truth) < 2.e-6+.05*std::abs(truth) &&
                  std::abs(winding(a,i)-winding(b,i)) < 2.e-6+.05*std::abs(truth),
                  "independent linkage or signed winding mismatch");
            if (i == 1 && c.drive == Drive::Open)
                check(p.degrees == 0. ? std::abs(flux) < 1.e-8 : std::abs(flux) > .001,
                      "unexpected open circuit signal");
        }
        if (c.drive == Drive::Saturated) {
            double peak = 0.;
            for (auto &e : a.meshelem)
                if (e.blk == 2) peak = std::max(peak,std::hypot(e.B1.re,e.B2.re));
            std::cout << "K6 iron_peak=" << peak << std::endl;
            check(peak > 1.5, "saturation control did not reach knee");
        }
        const double force = .1+.15*std::max(std::abs(stress.fx),std::abs(stress.fy));
        check(delta < .03 && std::abs(age.fx-stress.fx) < force && std::abs(age.fy-stress.fy) < force &&
              std::abs(age.torque-stress.torque) < .02+.15*std::abs(stress.torque),
              "independent drive mismatch");
    }
}

void loads()
{
    // Align the unperturbed redraw columns. Neither angular perturbation
    // changes connectivity or selects a different winding sector.
    for (const auto &p : {Pose{9.,0.,0.}, Pose{9.,.0006,-.0003}}) {
        double firstForce = 0., firstTorque = 0.;
        for (int level : {1,2,3}) {
            Run band(machine(level),true,true), other(drawing(level,p),false,false);
            band.session.setEccentricPosition(band.session.model().airGap("band"),
                {rotor,middle-.001/level-1.e-12,p.x,p.y},p.degrees);
            band.session.solve();
            other.session.solve();
            FPProc a,b;
            band.open(a);
            other.open(b);
            const auto log = [&](const std::string &method, PlanarLoad f) {
                std::cout << "K6," << p.x << ',' << p.y << ',' << level << ',' << method
                          << ',' << f.fx << ',' << f.fy << ',' << f.about(0.,0.).torque
                          << ',' << f.about(p.x,p.y).torque << std::endl;
            };
            const auto age = ageLoad(a), stress = weightedLoad(b);
            log("AGE",age);
            log("weighted",stress);
            std::vector<PlanarLoad> comparisons{age,stress};
            b.Smooth = true;
            for (double r : {.0416,.042,.0424}) {
                for (int n : {1024,2048}) {
                    const auto t = xfemm_test::integrateFullRingTraction(b,"",r,n,false);
                    const PlanarLoad contour{t.fx,t.fy,t.torque,0.,0.};
                    comparisons.push_back(contour);
                    log(std::to_string(r)+"-"+std::to_string(n),contour);
                }
            }
            const auto coarse = derivative(level,p,.00008,.2);
            const auto fine = derivative(level,p,.00004,.1);
            log("work80",coarse);
            log("work40",fine);
            const auto distance = [](PlanarLoad x, PlanarLoad y) {
                return std::max(std::abs(x.fx-y.fx),std::abs(x.fy-y.fy));
            };
            check(distance(coarse,fine) < .0001 && std::abs(coarse.torque-fine.torque) < .00001,
                  "virtual work step sensitivity");
            const double df = distance(age,fine);
            const double dt = std::abs(age.about(p.x,p.y).torque-fine.torque);
            if (level == 1) {
                firstForce = df;
                firstTorque = dt;
            }
            if (level == 3) {
                check(dt < firstTorque && (!p.x || df < firstForce), "loads did not converge");
                for (int air : {1,2}) {
                    Run refined(drawing(level,p,air,3-air),false,false);
                    refined.session.solve();
                    FPProc post;
                    refined.open(post);
                    comparisons.push_back(weightedLoad(post));
                    log(air == 2 ? "finerAir" : "finerSolid",comparisons.back());
                }
                // Rotate about O instead of holding C fixed. This path
                // includes the translation term in the work derivative.
                const auto orbit = [&](double h) {
                    const double a = h*rad;
                    return work(level,{p.degrees+h,p.x*std::cos(a)-p.y*std::sin(a),
                                       p.x*std::sin(a)+p.y*std::cos(a)});
                };
                for (double h : {.2,.1}) {
                    const double torque = (orbit(h)-orbit(-h))/(2*h*rad);
                    std::cout << "K6 orbit_deg=" << h << " torque_O=" << torque << std::endl;
                    check(std::abs(torque-fine.about(0.,0.).torque) < .00001, "orbit work mismatch");
                }
            }
            for (const auto &f : comparisons) {
                check(distance(f,fine) < (p.x ? .1/(level*level) : 1.e-6) &&
                      std::abs(f.about(p.x,p.y).torque-fine.torque) < .015/(level*level) &&
                      std::abs(f.about(0.,0.).torque-fine.about(0.,0.).torque) < .015/(level*level),
                      "load disagrees with fixed-current virtual work");
            }
        }
    }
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

int main(int argc, char **argv)
{
    try {
        std::cout << std::setprecision(12);
        if (argc == 2 && std::string(argv[1]) == "--nonlinear-motion") {
            nonlinearMotion();
            return 0;
        }
        if (argc == 2 && std::string(argv[1]) == "--linear-motion") {
            linearMotion();
            return 0;
        }
        if (argc == 2 && std::string(argv[1]) == "--motion-reuse") {
            motionReuse();
            return 0;
        }
        if (argc == 2 && std::string(argv[1]) == "--loads") {
            drives();
            loads();
            return 0;
        }
        check(argc == 1, "unknown eccentric machine option");
        oval();
        sweep();
        convergence();
    } catch (const std::exception &e) {
        std::cerr << "eccentric machine: " << e.what() << '\n';
        return 1;
    }
}
