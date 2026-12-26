#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"
#include "NativeMachineOutputs.h"
#include "FemmReader.h"
#include "TangleMesherBackend.h"
#include "TriangleMesherBackend.h"
#include "fpproc.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace py = pybind11;

namespace {

class PythonSession {
public:
    PythonSession(const std::string &filename, const std::string &cache, bool rotorFrame)
    {
        m_solver = std::make_shared<femm::FSolverAnalysisBackend>();
        std::string extension = filename.size() >= 5 ? filename.substr(filename.size() - 5) : "";
        std::transform(extension.begin(), extension.end(), extension.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        if (extension == ".json") {
            m_session = femm::AnalysisSession::fromTiledModelFile(filename, m_solver, cache, rotorFrame);
            return;
        }
        if (rotorFrame) throw std::invalid_argument("rotor_frame requires a tiled JSON model");
        if (!cache.empty())
            throw std::invalid_argument("template_cache requires a tiled JSON model");
        std::unique_ptr<femm::FemmProblem> owned(
            new femm::FemmProblem(femm::FileType::MagneticsFile));
        std::shared_ptr<femm::FemmProblem> view(owned.get(), [](femm::FemmProblem *) {});
        std::ostringstream errors;
        femm::MagneticsReader reader(view, errors);
        if (reader.parse(filename) != femm::F_FILE_OK)
            throw std::runtime_error("could not load magnetic problem: " + errors.str());
        m_session.reset(new femm::AnalysisSession(
            femm::ModelDefinition(std::move(owned)), m_solver));
    }

    void setBackend(const std::string &name)
    {
        if (name == "triangle")
            m_session->setMesher(std::make_shared<fmesher::TriangleMesherBackend>());
        else if (name == "tangle")
            m_session->setMesher(std::make_shared<fmesher::TangleMesherBackend>());
        else
            throw std::invalid_argument("backend must be 'triangle' or 'tangle'");
    }

    std::size_t mesh() { return m_session->prepareMesh(); }

    void setRotationalInstances(double centerX, double centerY, std::size_t count, double angle)
    {
        m_session->setRotationalInstances(centerX, centerY, count, angle);
    }

    void setInstanceOverride(std::size_t instance, std::size_t sourceLabel, std::size_t circuit,
                             std::optional<double> rotation, std::optional<double> scale)
    {
        if (instance == 0 || sourceLabel == 0)
            throw std::invalid_argument("instance and source label indices start at 1");
        femm::mesh::InstanceRegionOverride change;
        change.sourceBlockLabel = sourceLabel - 1;
        if (circuit != 0)
            change.circuit = circuit - 1;
        change.magnetisationRotationDegrees = rotation;
        change.currentScale = scale;
        m_session->addInstanceRegionOverride(instance - 1, change);
    }

    py::dict instancedInfo() const
    {
        const auto &instanced = m_session->instancedMesh();
        py::dict out;
        out["templateTopologyIdentity"] = m_session->templateTopologyIdentity();
        out["instanceLayoutIdentity"] = m_session->instanceLayoutIdentity();
        out["meshTopologyIdentity"] = m_session->meshTopologyIdentity();
        out["instanceCount"] = instanced ? instanced->instances.size() : 0;
        out["materializationCount"] = m_session->materializationCount();
        out["viewGenerationCount"] = m_session->viewGenerationCount();
        out["newtonCholmod"] = m_solver->newtonCholmodAvailable();
        out["nativeOutputExpansions"] = m_solver->nativeOutputExpansions();
        out["nativeOrderingBuildCount"] = m_solver->nativeOrderingBuildCount();
        const auto state = m_session->diagnostics();
        out["minimumClearanceMetres"] = state.quality.minimumClearanceMetres.value_or(NAN);
        out["minimumAreaRatio"] = state.quality.minimumAreaRatio;
        out["minimumAngleDegrees"] = state.quality.minimumAngleDegrees;
        out["movementRejected"] = state.placement == femm::AnalysisDiagnostics::Placement::Rejected;
        out["postProcessorReady"] = static_cast<bool>(m_post);
        return out;
    }

    void setNativeSolver(const std::string &method, const std::string &partition, const std::string &air)
    {
        m_session->setNativeSolver(method, partition, air);
        reject();
    }

    void setTemplateOrdering(bool enabled) { m_solver->setTemplateOrdering(enabled); }
    void setNativeStiffnessCache(bool enabled) { m_solver->setNativeStiffnessCache(enabled); }
    void setNativeVolumeBatching(bool enabled) { m_solver->setNativeVolumeBatching(enabled); }
    void setNativeMultigrid(bool enabled) { m_solver->setNativeMultigrid(enabled); }

    void makeConformingGap(const std::string &gap, const std::string &air, unsigned layers,
                           bool outer, double degrees, const std::array<double,3> &limits)
    {
        m_session->makeConformingGap(m_session->model().airGap(gap),m_session->model().material(air),
                                     layers,outer,degrees,{limits[0],limits[1],limits[2]});
        reject();
    }

    void setAnnularDisplacement(double inner, double outer, double dx, double dy,
                                bool movingOuter, bool seed, std::optional<double> degrees)
    {
        m_session->setAnnularDisplacement(inner,outer,dx,dy,movingOuter,seed,degrees);
        reject();
    }

    void setCartesianDisplacements(const std::vector<std::array<double,9>> &rows)
    {
        femm::mesh::Displacements fields;
        const auto &mesh = m_session->instancedMesh();
        for (const auto &row : rows) {
            if (!mesh || !(row[0] >= 1 && row[0] <= mesh->instances.size() && std::floor(row[0]) == row[0]))
                throw std::invalid_argument("expected one-based instance numbers");
            femm::mesh::Displacement2D field;
            std::copy_n(row.begin()+1,4,field.dx.begin());
            std::copy_n(row.begin()+5,4,field.dy.begin());
            if (!fields.emplace(static_cast<std::size_t>(row[0])-1,field).second)
                throw std::invalid_argument("duplicate instance number");
        }
        m_session->setDisplacements(std::move(fields));
        reject();
    }

    void setEccentricPosition(const std::string &name, double angle,
                              const std::map<std::string, double> &values)
    {
        const auto motion = femm::AnalysisSession::RotorMotion::fromFields(values);
        m_session->setEccentricPosition(m_session->model().airGap(name), motion, angle);
        reject();
    }

    void setNativeInstanced(bool enabled)
    {
        const bool changed = enabled != m_session->nativeInstanced();
        m_session->setNativeInstanced(enabled);
        if (changed) reject();
    }
    void setNativeWarmStart(bool enabled) { m_session->setNativeWarmStart(enabled); }

    void setCircuit(const std::string &name, const std::string &kind,
                    std::complex<double> value)
    {
        const auto id = m_session->model().circuit(name);
        const CComplex native(value.real(), value.imag());
        if (kind == "current") m_session->setCircuitCurrent(id, native);
        else if (kind == "voltage") m_session->setCircuitVoltage(id, native);
        else if (kind == "open") m_session->setCircuitOpen(id);
        else if (kind == "coupled") m_session->setCircuitCoupled(id);
        else throw std::invalid_argument(
            "constraint must be current, voltage, open, or coupled");
        reject();
    }

    void setAgePosition(const std::string &name, double inner, double outer)
    {
        m_session->setAirGapAngle(m_session->model().airGap(name), inner, outer);
        reject();
    }

    void setFrequency(double value) { m_session->setFrequency(value); }
    void setTime(double value) { m_session->setTime(value); }

    py::dict solve()
    {
        reject();
        auto trial = std::make_unique<femm::TrialSolution>(m_session->solve());
        const bool native = m_solver->hasNativeSessionResult();
        if (!native) {
            auto post = std::make_unique<FPProc>();
            if (!post->OpenDocument(m_session->model().problem(), m_solver->solvedSolver(),
                                    m_solver->solvedSystem()))
                throw std::runtime_error("could not initialize in-memory post-processor");
            m_post = std::move(post);
        }
        m_trial = std::move(trial);
        const auto &mesh = m_solver->solvedSolver();
        py::dict out;
        out["success"] = true;
        out["id"] = m_trial->id;
        out["time"] = m_trial->time;
        out["nodeCount"] = mesh.NumNodes;
        out["elementCount"] = mesh.NumEls;
        out["meshGenerationCount"] = m_session->meshGenerationCount();
        out["solveCount"] = m_solver->solveCount();
        out["operatorAssemblyCount"] = m_solver->operatorAssemblyCount();
        out["rightHandSideAssemblyCount"] = m_solver->rightHandSideAssemblyCount();
        out["nativeInstanced"] = native;
        out["nativeSolver"] = m_session->nativeSolver();
        out["nativePartition"] = m_session->nativePartition();
        const auto stats = m_solver->nativeStatistics();
        out["coldRetry"] = stats.coldRetry;
        out["assemblies"] = stats.assemblies;
        out["iterations"] = stats.iterations;
        out["retainedDofs"] = stats.retainedDofs;
        out["factorBuilds"] = stats.factorBuilds;
        out["factorHits"] = stats.factorHits;
        out["symbolicHits"] = stats.symbolicHits;
        out["laggedBuilds"] = stats.laggedBuilds;
        out["interfaceFactors"] = stats.interfaceFactors;
        out["gramPatterns"] = stats.gramPatterns;
        out["residual"] = stats.residual;
        const auto &first = m_solver->nativeSolveReport().first;
        const auto &work = stats.coldRetry ? m_solver->nativeSolveReport().coldRetry : first;
        out["stiffnessReuses"] = work.stiffnessReuses;
        out["volumeBatches"] = work.volumeBatches;
        out["warmStartUsed"] = first.seedUsed &&
                               first.status == femm::NativeStaticSolveReport::Status::Converged;
        return out;
    }

    py::dict machineOutputs(const std::string &gap, bool peak, bool windingForce) const
    {
        m_session->validateTrial(requireTrial());
        const auto values = femm::NativeMachineOutputs::evaluate(*m_solver, gap, peak, windingForce);
        py::list circuits;
        for (const auto &c : values.circuits) {
            py::dict row;
            row["name"] = c.name;
            row["current"] = c.current;
            row["voltage"] = c.voltage;
            row["linkage"] = c.linkage;
            circuits.append(row);
        }
        py::dict out;
        out["circuits"] = circuits;
        out["gapCopies"] = values.gapCopies;
        out["antiperiodic"] = values.antiperiodic;
        out["torque"] = values.torque;
        out["fx"] = values.fx;
        out["fy"] = values.fy;
        out["peakSteel"] = values.peakSteel;
        out["windingFx"] = values.windingFx;
        out["windingFy"] = values.windingFy;
        return out;
    }

    py::dict result()
    {
        const auto &trial = requireTrial();
        if (!trial.circuits.empty())
            requirePost();
        py::dict out;
        out["id"] = trial.id;
        out["time"] = trial.time;
        py::array_t<std::complex<double>> current(trial.circuits.size());
        py::array_t<std::complex<double>> flux(trial.circuits.size());
        py::array_t<std::complex<double>> voltage(trial.circuits.size());
        auto cu = current.mutable_unchecked<1>();
        auto fl = flux.mutable_unchecked<1>();
        auto vo = voltage.mutable_unchecked<1>();
        for (py::ssize_t i = 0; i < static_cast<py::ssize_t>(trial.circuits.size()); ++i) {
            const auto &c = trial.circuits[static_cast<std::size_t>(i)];
            cu(i) = {c.current.re, c.current.im};
            const auto linkage = m_post->GetFluxLinkage(c.id.value);
            fl(i) = {linkage.re, linkage.im};
            vo(i) = c.terminalVoltage
                  ? std::complex<double>(c.terminalVoltage->re, c.terminalVoltage->im)
                  : std::complex<double>(NAN, NAN);
        }
        out["current"] = current;
        out["fluxLinkage"] = flux;
        out["terminalVoltage"] = voltage;
        const std::vector<double> empty;
        const auto &real = trial.real;
        out["A"] = vectorArray(real ? real->nodal.magneticVectorPotential : empty);
        out["x"] = vectorArray(real ? real->nodal.x : empty);
        out["y"] = vectorArray(real ? real->nodal.y : empty);
        return out;
    }

    void accept()
    {
        m_accepted = m_session->acceptSolution(requireTrial());
        m_session->setInitialState(m_accepted);
    }

    void reject() { m_trial.reset(); m_post.reset(); }

    py::array_t<std::complex<double>> pointValues(const py::array_t<double> &points)
    {
        requirePost();
        auto in = points.unchecked<2>();
        py::array_t<std::complex<double>> out(
            std::vector<py::ssize_t>{in.shape(0), 14});
        auto values = out.mutable_unchecked<2>();
        for (py::ssize_t i = 0; i < in.shape(0); ++i) {
            CMPointVals v;
            if (!m_post->GetPointValues(in(i, 0), in(i, 1), v)) {
                for (int j = 0; j < 14; ++j) values(i, j) = {NAN, NAN};
                continue;
            }
            values(i,0)={v.A.re,v.A.im}; values(i,1)={v.B1.re,v.B1.im};
            values(i,2)={v.B2.re,v.B2.im}; values(i,3)=v.c; values(i,4)=v.E;
            values(i,5)={v.H1.re,v.H1.im}; values(i,6)={v.H2.re,v.H2.im};
            values(i,7)={v.Je.re,v.Je.im}; values(i,8)={v.Js.re,v.Js.im};
            values(i,9)={v.mu1.re,v.mu1.im}; values(i,10)={v.mu2.re,v.mu2.im};
            values(i,11)=v.Pe; values(i,12)=v.Ph; values(i,13)=v.ff;
        }
        return out;
    }

    void smooth(bool enabled) { requirePost(); m_post->Smooth = enabled; }
    void clearContour() { requirePost(); m_post->contour.clear(); }
    void addContour(const py::array_t<double> &points) {
        requirePost(); auto in=points.unchecked<2>();
        for(py::ssize_t i=0;i<in.shape(0);++i) m_post->contour.emplace_back(in(i,0),in(i,1));
    }
    py::array_t<std::complex<double>> lineIntegral(int type) {
        requirePost(); if(type<0||type>5) throw std::invalid_argument("line integral type must be 0..5");
        CComplex z[4]{}; m_post->LineIntegral(type,z); int count=(type==3&&m_post->Frequency!=0)?4:(type==2?2:(type==0||type==1||type==5?2:1));
        py::array_t<std::complex<double>> out(count); auto a=out.mutable_unchecked<1>();
        if(type==2){a(0)=z[0].re;a(1)=z[0].im;} else for(int i=0;i<count;++i)a(i)={z[i].re,z[i].im}; return out;
    }
    void selectBlock(double x,double y){requirePost();int e=m_post->InTriangle(x,y);if(e>=0)m_post->blocklist[m_post->meshelem[e].lbl].IsSelected=true;m_post->bHasMask=false;}
    void groupSelectBlock(int group){requirePost();for(auto &label:m_post->blocklist)if(label.InGroup==group)label.IsSelected=true;m_post->bHasMask=false;}
    void selectAllBlocks(){requirePost();for(auto &label:m_post->blocklist)label.IsSelected=true;m_post->bHasMask=false;}
    void clearBlock(){requirePost();for(auto &label:m_post->blocklist)label.IsSelected=false;m_post->bHasMask=false;}
    std::complex<double> blockIntegral(int type){requirePost();if(type>=18&&type<=23)m_post->MakeMask();auto z=m_post->BlockIntegral(type);return {z.re,z.im};}
    py::object gapIntegral(const std::string &name, int type)
    {
        requirePost();
        CComplex x, y;
        FPProcError status;
        switch (type) {
        case 0: {
            double torque = 0.;
            status = m_post->gapDCTorqueIntegral(name, torque);
            x = torque;
            break;
        }
        case 1: status = m_post->gapDCForceIntegral(name, x, y); break;
        case 2: status = m_post->gapTimeAvgStoredEnergyIntegral(name, x); break;
        case 3: status = m_post->gap2XTorqueIntegral(name, x); break;
        case 4: status = m_post->gap2XForceIntegral(name, x, y); break;
        case 5: status = m_post->gapIncrementalTorqueIntegral(name, x); break;
        case 6: status = m_post->gapIncrementalForceIntegral(name, x, y); break;
        default: throw std::invalid_argument("gap integral type must be 0..6");
        }
        if (status != FPProcError::NoError)
            throw std::invalid_argument("could not evaluate air-gap integral for " + name);
        if (type == 1 || type == 4 || type == 6)
            return py::make_tuple(std::complex<double>(x.re, x.im), std::complex<double>(y.re, y.im));
        return py::cast(std::complex<double>(x.re, x.im));
    }
    py::array_t<double> problemInfo(){requirePost();py::array_t<double> o(4);auto a=o.mutable_unchecked<1>();a(0)=m_post->problemType;a(1)=m_post->Frequency;a(2)=m_post->Depth;a(3)=m_post->LengthConv[m_post->LengthUnits];return o;}
    py::array_t<std::complex<double>> circuitProps(const std::string &name){requirePost();int k=-1;for(std::size_t i=0;i<m_post->circproplist.size();++i)if(m_post->circproplist[i].CircName==name)k=i;if(k<0)throw std::invalid_argument("unknown circuit");py::array_t<std::complex<double>>o(3);auto a=o.mutable_unchecked<1>();auto c=m_post->circproplist[k].Amps,v=m_post->GetVoltageDrop(k),f=m_post->GetFluxLinkage(k);a(0)={c.re,c.im};a(1)={v.re,v.im};a(2)={f.re,f.im};return o;}
    int numNodes(){requirePost();return m_post->numNodes();}
    int numElements(){requirePost();return m_post->numElements();}

private:
    static py::array_t<double> vectorArray(const std::vector<double> &source)
    {
        py::array_t<double> result(source.size());
        auto values = result.mutable_unchecked<1>();
        for (py::ssize_t i = 0; i < static_cast<py::ssize_t>(source.size()); ++i)
            values(i) = source[static_cast<std::size_t>(i)];
        return result;
    }

    const femm::TrialSolution &requireTrial() const
    {
        if (!m_trial) throw std::logic_error("there is no trial solution; call solve first");
        return *m_trial;
    }
    void requirePost()
    {
        if (m_post)
            return;
        requireTrial();
        auto post = std::make_unique<FPProc>();
        if (!post->OpenNativeDocument(m_session->model().problem(), *m_solver))
            throw std::runtime_error("could not initialize native in-memory post-processor");
        m_post = std::move(post);
    }

    std::unique_ptr<femm::AnalysisSession> m_session;
    std::shared_ptr<femm::FSolverAnalysisBackend> m_solver;
    std::unique_ptr<femm::TrialSolution> m_trial;
    std::shared_ptr<const femm::AcceptedState> m_accepted;
    std::unique_ptr<FPProc> m_post;
};

} // namespace

PYBIND11_MODULE(_xfemm, module)
{
    module.doc() = "Native xfemm analysis session";
    py::class_<PythonSession>(module, "NativeSession")
        .def(py::init<const std::string &, const std::string &, bool>(),
             py::arg("filename"), py::arg("template_cache") = "", py::arg("rotor_frame") = false)
        .def("set_backend", &PythonSession::setBackend)
        .def("mesh", &PythonSession::mesh)
        .def("set_rotational_instances", &PythonSession::setRotationalInstances)
        .def("set_instance_override", &PythonSession::setInstanceOverride)
        .def("instanced_info", &PythonSession::instancedInfo)
        .def("machine_outputs", &PythonSession::machineOutputs)
        .def("set_native_stiffness_cache", &PythonSession::setNativeStiffnessCache)
        .def("set_native_volume_batching", &PythonSession::setNativeVolumeBatching)
        .def("set_native_multigrid", &PythonSession::setNativeMultigrid)
        .def("set_native_solver", &PythonSession::setNativeSolver)
        .def("set_template_ordering", &PythonSession::setTemplateOrdering)
        .def("make_conforming_gap", &PythonSession::makeConformingGap)
        .def("set_annular_displacement", &PythonSession::setAnnularDisplacement)
        .def("set_cartesian_displacements", &PythonSession::setCartesianDisplacements)
        .def("set_eccentric_position", &PythonSession::setEccentricPosition)
        .def("set_native_instanced", &PythonSession::setNativeInstanced)
        .def("set_native_warm_start", &PythonSession::setNativeWarmStart)
        .def("set_circuit", &PythonSession::setCircuit)
        .def("set_age_position", &PythonSession::setAgePosition)
        .def("set_frequency", &PythonSession::setFrequency)
        .def("set_time", &PythonSession::setTime)
        .def("solve", &PythonSession::solve)
        .def("result", &PythonSession::result)
        .def("accept", &PythonSession::accept)
        .def("reject", &PythonSession::reject)
        .def("getpointvalues", &PythonSession::pointValues)
        .def("smooth", &PythonSession::smooth)
        .def("clearcontour", &PythonSession::clearContour)
        .def("addcontour", &PythonSession::addContour)
        .def("lineintegral", &PythonSession::lineIntegral)
        .def("selectblock", &PythonSession::selectBlock)
        .def("groupselectblock", &PythonSession::groupSelectBlock)
        .def("selectallblocks", &PythonSession::selectAllBlocks)
        .def("clearblock", &PythonSession::clearBlock)
        .def("blockintegral", &PythonSession::blockIntegral)
        .def("gapintegral", &PythonSession::gapIntegral)
        .def("getprobleminfo", &PythonSession::problemInfo)
        .def("getcircuitprops", &PythonSession::circuitProps)
        .def("nummeshnodes", &PythonSession::numNodes)
        .def("numelements", &PythonSession::numElements);
}
