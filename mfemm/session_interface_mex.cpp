#include "mex.h"

#define CLASS_HANDLE_SIGNATURE 0xA51E5510
#include "postproc/class_handle.hpp"

#include "AnalysisSession.h"
#include "FSolverAnalysisBackend.h"
#include "NativeMachineOutputs.h"
#include "FemmReader.h"
#include "TangleMesherBackend.h"
#include "TriangleMesherBackend.h"
#include "postproc/fpproc_interface.h"

#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

std::string stringValue(const mxArray *value, const char *name)
{
    if (!mxIsChar(value))
        throw std::invalid_argument(std::string(name) + " must be a character vector");
    if (mxIsEmpty(value)) return {};
    char *text = mxArrayToString(value);
    if (!text) throw std::runtime_error("could not convert character vector");
    std::string result(text);
    mxFree(text);
    return result;
}

double scalarValue(const mxArray *value, const char *name)
{
    if (!mxIsNumeric(value) || mxGetNumberOfElements(value) != 1)
        throw std::invalid_argument(std::string(name) + " must be a numeric scalar");
    return mxGetScalar(value);
}

CComplex inputComplex(const mxArray *value, const char *name)
{
    const double real = scalarValue(value, name);
    const double imaginary = mxIsComplex(value) ? *mxGetPi(value) : 0.0;
    return CComplex(real, imaginary);
}

bool booleanValue(const mxArray *value)
{
    if (mxIsLogical(value) && mxGetNumberOfElements(value) == 1)
        return mxIsLogicalScalarTrue(value);
    const double number = scalarValue(value, "enabled");
    if (mxIsComplex(value) || (number != 0 && number != 1))
        throw std::invalid_argument("enabled must be true or false");
    return number == 1;
}

double realScalar(const mxArray *value, const char *name)
{
    if (mxIsComplex(value)) throw std::invalid_argument(std::string(name) + " must be real");
    return scalarValue(value,name);
}

class SessionGateway {
public:
    void backend(const std::string &name)
    {
        if (name == "triangle")
            m_session->setMesher(std::make_shared<fmesher::TriangleMesherBackend>());
        else if (name == "tangle")
            m_session->setMesher(std::make_shared<fmesher::TangleMesherBackend>());
        else
            throw std::invalid_argument("backend must be 'triangle' or 'tangle'");
    }

    static std::unique_ptr<SessionGateway> create(const std::string &filename)
    {
        std::unique_ptr<SessionGateway> result(new SessionGateway);
        std::unique_ptr<femm::FemmProblem> owned(new femm::FemmProblem(femm::FileType::MagneticsFile));
        // The reader's shared_ptr is a non-owning view; ownership moves directly
        // from this gateway factory into ModelDefinition after parsing.
        std::shared_ptr<femm::FemmProblem> problem(owned.get(), [](femm::FemmProblem *) {});
        std::ostringstream errors;
        femm::MagneticsReader reader(problem, errors);
        if (reader.parse(filename) != femm::F_FILE_OK)
            throw std::runtime_error("could not load magnetic problem: " + errors.str());
        result->m_solver = std::make_shared<femm::FSolverAnalysisBackend>();
        result->m_session.reset(new femm::AnalysisSession(
            femm::ModelDefinition(std::move(owned)), result->m_solver));
        return result;
    }

    /**
     * Create a session from a tiled-model JSON file. The session model is the
     * shared property set (no tile geometry); each tile is meshed once through
     * Tangle and assembled into the session's instanced mesh.
     */
    static std::unique_ptr<SessionGateway> createTiled(const std::string &filename, const std::string &cache,
                                                       bool rotorFrame)
    {
        std::unique_ptr<SessionGateway> result(new SessionGateway);
        result->m_solver = std::make_shared<femm::FSolverAnalysisBackend>();
        result->m_session = femm::AnalysisSession::fromTiledModelFile(filename, result->m_solver, cache, rotorFrame);
        return result;
    }

    void setTemplateOrdering(bool enabled) { m_solver->setTemplateOrdering(enabled); }
    void setNativeStiffnessCache(bool enabled) { m_solver->setNativeStiffnessCache(enabled); }
    void setNativeVolumeBatching(bool enabled) { m_solver->setNativeVolumeBatching(enabled); }
    void setNativeMultigrid(bool enabled) { m_solver->setNativeMultigrid(enabled); }

    void instanceRotational(double centerX, double centerY, double instanceCount,
                            double totalAngle)
    {
        if (instanceCount < 1 || instanceCount != std::floor(instanceCount) ||
            instanceCount >= std::ldexp(1., std::numeric_limits<std::size_t>::digits))
            throw std::invalid_argument("instance count must be a positive integer");
        m_session->setRotationalInstances(centerX, centerY,
                                          static_cast<std::size_t>(instanceCount), totalAngle);
    }

    mxArray *instanceInfo() const
    {
        const char *fields[] = {"templateTopologyIdentity", "instanceLayoutIdentity",
                                "meshTopologyIdentity", "materializationCount",
                                "instanceCount", "viewGenerationCount", "nativeOrderingBuildCount",
                                "postProcessorReady", "minimumClearanceMetres", "minimumAreaRatio",
                                "newtonCholmod", "nativeOutputExpansions",
                                "minimumAngleDegrees", "movementRejected"};
        mxArray *out = mxCreateStructMatrix(1, 1, sizeof(fields)/sizeof(fields[0]), fields);
        mxSetField(out, 0, "templateTopologyIdentity",
                   mxCreateDoubleScalar(static_cast<double>(m_session->templateTopologyIdentity())));
        mxSetField(out, 0, "instanceLayoutIdentity",
                   mxCreateDoubleScalar(static_cast<double>(m_session->instanceLayoutIdentity())));
        mxSetField(out, 0, "meshTopologyIdentity",
                   mxCreateDoubleScalar(static_cast<double>(m_session->meshTopologyIdentity())));
        mxSetField(out, 0, "materializationCount",
                   mxCreateDoubleScalar(static_cast<double>(m_session->materializationCount())));
        const auto &instanced = m_session->instancedMesh();
        mxSetField(out, 0, "instanceCount",
                   mxCreateDoubleScalar(instanced ? static_cast<double>(instanced->instances.size())
                                                  : 0.0));
        mxSetField(out, 0, "viewGenerationCount", mxCreateDoubleScalar(m_session->viewGenerationCount()));
        mxSetField(out, 0, "nativeOrderingBuildCount",
                   mxCreateDoubleScalar(m_solver->nativeOrderingBuildCount()));
        const auto state = m_session->diagnostics();
        mxSetField(out, 0, "minimumClearanceMetres",
                   mxCreateDoubleScalar(state.quality.minimumClearanceMetres.value_or(mxGetNaN())));
        mxSetField(out, 0, "minimumAreaRatio", mxCreateDoubleScalar(state.quality.minimumAreaRatio));
        mxSetField(out, 0, "minimumAngleDegrees", mxCreateDoubleScalar(state.quality.minimumAngleDegrees));
        mxSetField(out, 0, "movementRejected",
                   mxCreateLogicalScalar(state.placement == femm::AnalysisDiagnostics::Placement::Rejected));
        mxSetField(out, 0, "newtonCholmod", mxCreateLogicalScalar(m_solver->newtonCholmodAvailable()));
        mxSetField(out, 0, "nativeOutputExpansions", mxCreateDoubleScalar(m_solver->nativeOutputExpansions()));
        mxSetField(out, 0, "postProcessorReady",
                   mxCreateLogicalScalar(m_trial && !m_nativePostPending && !m_externalPost));
        return out;
    }

    void instanceOverride(double instance, double sourceLabel, double circuit,
                          double magRotation, double currentScale)
    {
        femm::mesh::InstanceRegionOverride override;
        override.sourceBlockLabel = static_cast<std::size_t>(sourceLabel);
        if (circuit >= 0)
            override.circuit = static_cast<std::size_t>(circuit);
        if (!std::isnan(magRotation))
            override.magnetisationRotationDegrees = magRotation;
        if (!std::isnan(currentScale))
            override.currentScale = currentScale;
        m_session->addInstanceRegionOverride(static_cast<std::size_t>(instance), override);
    }

    femm::AnalysisSession &session() { return *m_session; }
    const femm::AnalysisSession &session() const { return *m_session; }
    const femm::FSolverAnalysisBackend &solver() const { return *m_solver; }
    femm::TrialSolution &trial() {
        if (!m_trial) throw std::logic_error("there is no trial solution; call solve first");
        return *m_trial;
    }
    const femm::TrialSolution &trial() const {
        if (!m_trial) throw std::logic_error("there is no trial solution; call solve first");
        return *m_trial;
    }
    void solve() {
        reject();
        auto trial = std::make_unique<femm::TrialSolution>(m_session->solve());
        m_nativePostPending = m_solver->hasNativeSessionResult();
        if (!m_nativePostPending &&
            !m_postProcessor.processor().OpenDocument(m_session->model().problem(),
                                                      m_solver->solvedSolver(), m_solver->solvedSystem()))
            throw std::runtime_error("could not initialize in-memory post-processor");
        m_trial = std::move(trial);
    }
    void writeSolution(const std::string &path) { trial(); m_solver->writeSolution(path); }
    void accept() { m_accepted = m_session->acceptSolution(trial()); m_session->setInitialState(m_accepted); }
    void reject() {
        m_trial.reset();
        m_nativePostPending = false;
        m_externalPost = false;
        m_postProcessor.processor().NewDocument();
    }
    void restore(std::shared_ptr<const femm::AcceptedState> state) {
        m_accepted = std::move(state); m_session->setInitialState(m_accepted);
    }
    std::shared_ptr<const femm::AcceptedState> accepted() const { return m_accepted; }
    void openDocument(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
        m_externalPost = true;
        m_postProcessor.opendocument(nlhs, plhs, nrhs, prhs);
    }
    FPProc_interface &postProcessor() {
        if (!m_externalPost) trial();
        if (m_nativePostPending && !m_externalPost) {
            openNativePost(m_postProcessor.processor());
            m_nativePostPending = false;
        }
        return m_postProcessor;
    }
    FPProc &resultPost(std::unique_ptr<FPProc> &temporary) {
        if (!m_externalPost)
            return postProcessor().processor();
        // A legacy document explicitly opened for display is not the trial result.
        temporary = std::make_unique<FPProc>();
        if (m_solver->hasNativeSessionResult())
            openNativePost(*temporary);
        else if (!temporary->OpenDocument(m_session->model().problem(), m_solver->solvedSolver(),
                                          m_solver->solvedSystem()))
            throw std::runtime_error("could not initialize trial post-processor");
        return *temporary;
    }

private:
    SessionGateway() = default;
    void openNativePost(FPProc &post) {
        if (!post.OpenNativeDocument(m_session->model().problem(), *m_solver))
            throw std::runtime_error("could not initialize native in-memory post-processor");
    }
    std::unique_ptr<femm::AnalysisSession> m_session;
    std::shared_ptr<femm::FSolverAnalysisBackend> m_solver;
    std::unique_ptr<femm::TrialSolution> m_trial;
    std::shared_ptr<const femm::AcceptedState> m_accepted;
    FPProc_interface m_postProcessor;
    bool m_nativePostPending = false;
    bool m_externalPost = false;
};

bool dispatchPostProcessor(const std::string &command, FPProc_interface &post,
                           int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (command == "getpointvals") post.getpointvals(nlhs, plhs, nrhs, prhs);
    else if (command == "clearcontour") post.clearcontour();
    else if (command == "addcontour") post.addcontour(nlhs, plhs, nrhs, prhs);
    else if (command == "selectblock") post.selectblock(nlhs, plhs, nrhs, prhs);
    else if (command == "groupselectblock") post.groupselectblock(nlhs, plhs, nrhs, prhs);
    else if (command == "clearblock") post.clearblock();
    else if (command == "blockintegral") post.blockintegral(nlhs, plhs, nrhs, prhs);
    else if (command == "gapintegral") post.gapintegral(nlhs, plhs, nrhs, prhs);
    else if (command == "lineintegral") post.lineintegral(nlhs, plhs, nrhs, prhs);
    else if (command == "smoothon") post.smoothon();
    else if (command == "smoothoff") post.smoothoff();
    else if (command == "getprobleminfo") post.getprobleminfo(nlhs, plhs, nrhs, prhs);
    else if (command == "getcircuitprops") post.getcircuitprops(nlhs, plhs, nrhs, prhs);
    else if (command == "numnodes") post.numnodes(nlhs, plhs, nrhs, prhs);
    else if (command == "numelements") post.numelements(nlhs, plhs, nrhs, prhs);
    else if (command == "getelements") post.getelements(nlhs, plhs, nrhs, prhs);
    else if (command == "getvertices") post.getvertices(nlhs, plhs, nrhs, prhs);
    else if (command == "getcentroids") post.getcentroids(nlhs, plhs, nrhs, prhs);
    else if (command == "getareas") post.getareas(nlhs, plhs, nrhs, prhs);
    else if (command == "getvolumes") post.getvolumes(nlhs, plhs, nrhs, prhs);
    else if (command == "numgroupelements") post.numgroupelements(nlhs, plhs, nrhs, prhs);
    else if (command == "getgroupelements") post.getgroupelements(nlhs, plhs, nrhs, prhs);
    else if (command == "getgroupvertices") post.getgroupvertices(nlhs, plhs, nrhs, prhs);
    else if (command == "getgroupcentroids") post.getgroupcentroids(nlhs, plhs, nrhs, prhs);
    else if (command == "getgroupareas") post.getgroupareas(nlhs, plhs, nrhs, prhs);
    else if (command == "getgroupvolumes") post.getgroupvolumes(nlhs, plhs, nrhs, prhs);
    else if (command == "getgapb") post.getgapb(nlhs, plhs, nrhs, prhs);
    else if (command == "getgapa") post.getgapa(nlhs, plhs, nrhs, prhs);
    else if (command == "getgapharmonics") post.getgapharmonics(nlhs, plhs, nrhs, prhs);
    else if (command == "numgapharmonics") post.numgapharmonics(nlhs, plhs, nrhs, prhs);
    else return false;
    return true;
}

mxArray *trialStruct(SessionGateway &gateway)
{
    const auto &trial = gateway.trial();
    std::unique_ptr<FPProc> temporary;
    FPProc *post = nullptr;
    if (!trial.circuits.empty())
        post = &gateway.resultPost(temporary);
    const char *fields[] = {"id", "time", "current", "fluxLinkage",
                            "terminalVoltage", "A", "x", "y"};
    mxArray *out = mxCreateStructMatrix(1, 1, 8, fields);
    mxSetField(out, 0, "id", mxCreateDoubleScalar(static_cast<double>(trial.id)));
    mxSetField(out, 0, "time", mxCreateDoubleScalar(trial.time));
    const mwSize count = trial.circuits.size();
    mxArray *current = mxCreateDoubleMatrix(count, 1, mxCOMPLEX);
    mxArray *flux = mxCreateDoubleMatrix(count, 1, mxCOMPLEX);
    mxArray *voltage = mxCreateDoubleMatrix(count, 1, mxCOMPLEX);
    for (mwSize i = 0; i < count; ++i) {
        mxGetPr(current)[i] = trial.circuits[i].current.re; mxGetPi(current)[i] = trial.circuits[i].current.im;
        const auto linkage = post->GetFluxLinkage(trial.circuits[i].id.value);
        mxGetPr(flux)[i] = linkage.re; mxGetPi(flux)[i] = linkage.im;
        if (trial.circuits[i].terminalVoltage) {
            mxGetPr(voltage)[i] = trial.circuits[i].terminalVoltage->re;
            mxGetPi(voltage)[i] = trial.circuits[i].terminalVoltage->im;
        } else mxGetPr(voltage)[i] = mxGetNaN();
    }
    mxSetField(out, 0, "current", current); mxSetField(out, 0, "fluxLinkage", flux);
    mxSetField(out, 0, "terminalVoltage", voltage);
    const std::vector<double> empty;
    const auto &a = trial.real ? trial.real->nodal.magneticVectorPotential : empty;
    mxArray *nodes = mxCreateDoubleMatrix(a.size(), 1, mxREAL);
    for (mwSize i = 0; i < a.size(); ++i) mxGetPr(nodes)[i] = a[i];
    mxSetField(out, 0, "A", nodes);
    const auto &xValues = trial.real ? trial.real->nodal.x : empty;
    const auto &yValues = trial.real ? trial.real->nodal.y : empty;
    mxArray *x = mxCreateDoubleMatrix(xValues.size(), 1, mxREAL);
    mxArray *y = mxCreateDoubleMatrix(yValues.size(), 1, mxREAL);
    for (mwSize i = 0; i < xValues.size(); ++i) {
        mxGetPr(x)[i] = xValues[i];
        mxGetPr(y)[i] = yValues[i];
    }
    mxSetField(out, 0, "x", x); mxSetField(out, 0, "y", y);
    return out;
}

mxArray *machineOutputsStruct(const femm::NativeMachineOutputs &values)
{
    const char *fields[] = {"circuits", "gapCopies", "antiperiodic", "torque", "fx", "fy",
                            "peakSteel", "windingFx", "windingFy"};
    mxArray *out = mxCreateStructMatrix(1, 1, sizeof(fields)/sizeof(fields[0]), fields);
    const char *columns[] = {"name", "current", "voltage", "linkage"};
    mxArray *circuits = mxCreateStructMatrix(values.circuits.size(), 1, 4, columns);
    for (std::size_t i = 0; i < values.circuits.size(); ++i) {
        const auto &c = values.circuits[i];
        mxSetField(circuits, i, "name", mxCreateString(c.name.c_str()));
        mxSetField(circuits, i, "current", mxCreateDoubleScalar(c.current));
        mxSetField(circuits, i, "voltage", mxCreateDoubleScalar(c.voltage));
        mxSetField(circuits, i, "linkage", mxCreateDoubleScalar(c.linkage));
    }
    mxSetField(out, 0, "circuits", circuits);
    mxSetField(out, 0, "gapCopies", mxCreateDoubleScalar(values.gapCopies));
    mxSetField(out, 0, "antiperiodic", mxCreateLogicalScalar(values.antiperiodic));
    mxSetField(out, 0, "torque", mxCreateDoubleScalar(values.torque));
    mxSetField(out, 0, "fx", mxCreateDoubleScalar(values.fx));
    mxSetField(out, 0, "fy", mxCreateDoubleScalar(values.fy));
    mxSetField(out, 0, "peakSteel", mxCreateDoubleScalar(values.peakSteel));
    mxSetField(out, 0, "windingFx", mxCreateDoubleScalar(values.windingFx));
    mxSetField(out, 0, "windingFy", mxCreateDoubleScalar(values.windingFy));
    return out;
}

mxArray *solveStatusStruct(const SessionGateway &gateway)
{
    const auto &trial = gateway.trial();
    const auto &session = gateway.session();
    const auto &solver = gateway.solver();
    const char *fields[] = {"success", "id", "time", "nodeCount", "elementCount",
                            "meshGenerationCount", "solveCount", "operatorAssemblyCount",
                            "rightHandSideAssemblyCount", "nativeInstanced", "warmStartUsed",
                            "nativeSolver", "nativePartition", "coldRetry",
                            "assemblies", "iterations", "retainedDofs", "factorBuilds",
                            "factorHits", "symbolicHits", "laggedBuilds", "interfaceFactors", "gramPatterns",
                            "stiffnessReuses", "volumeBatches", "residual"};
    mxArray *out = mxCreateStructMatrix(1, 1, sizeof(fields)/sizeof(fields[0]), fields);
    mxSetField(out, 0, "success", mxCreateLogicalScalar(true));
    mxSetField(out, 0, "id", mxCreateDoubleScalar(static_cast<double>(trial.id)));
    mxSetField(out, 0, "time", mxCreateDoubleScalar(trial.time));
    const auto &mesh = solver.solvedSolver();
    mxSetField(out, 0, "nodeCount", mxCreateDoubleScalar(mesh.NumNodes));
    mxSetField(out, 0, "elementCount", mxCreateDoubleScalar(mesh.NumEls));
    mxSetField(out, 0, "meshGenerationCount", mxCreateDoubleScalar(session.meshGenerationCount()));
    mxSetField(out, 0, "solveCount", mxCreateDoubleScalar(solver.solveCount()));
    mxSetField(out, 0, "operatorAssemblyCount", mxCreateDoubleScalar(solver.operatorAssemblyCount()));
    mxSetField(out, 0, "rightHandSideAssemblyCount",
               mxCreateDoubleScalar(solver.rightHandSideAssemblyCount()));
    mxSetField(out, 0, "nativeInstanced", mxCreateLogicalScalar(solver.hasNativeSessionResult()));
    const auto stats = solver.nativeStatistics();
    mxSetField(out, 0, "nativeSolver", mxCreateString(session.nativeSolver().c_str()));
    mxSetField(out, 0, "nativePartition", mxCreateString(session.nativePartition().c_str()));
    mxSetField(out, 0, "coldRetry", mxCreateLogicalScalar(stats.coldRetry));
    mxSetField(out, 0, "assemblies", mxCreateDoubleScalar(stats.assemblies));
    mxSetField(out, 0, "iterations", mxCreateDoubleScalar(stats.iterations));
    mxSetField(out, 0, "retainedDofs", mxCreateDoubleScalar(stats.retainedDofs));
    mxSetField(out, 0, "factorBuilds", mxCreateDoubleScalar(stats.factorBuilds));
    mxSetField(out, 0, "factorHits", mxCreateDoubleScalar(stats.factorHits));
    mxSetField(out, 0, "symbolicHits", mxCreateDoubleScalar(stats.symbolicHits));
    mxSetField(out, 0, "laggedBuilds", mxCreateDoubleScalar(stats.laggedBuilds));
    mxSetField(out, 0, "interfaceFactors", mxCreateDoubleScalar(stats.interfaceFactors));
    mxSetField(out, 0, "gramPatterns", mxCreateDoubleScalar(stats.gramPatterns));
    mxSetField(out, 0, "residual", mxCreateDoubleScalar(stats.residual));
    const auto &first = solver.nativeSolveReport().first;
    const auto &work = stats.coldRetry ? solver.nativeSolveReport().coldRetry : first;
    mxSetField(out, 0, "stiffnessReuses", mxCreateDoubleScalar(work.stiffnessReuses));
    mxSetField(out, 0, "volumeBatches", mxCreateDoubleScalar(work.volumeBatches));
    mxSetField(out, 0, "warmStartUsed",
               mxCreateLogicalScalar(first.seedUsed &&
                                     first.status == femm::NativeStaticSolveReport::Status::Converged));
    return out;
}

} // namespace

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
try {
    if (nrhs < 1) throw std::invalid_argument("first input must be a command");
    const std::string command = stringValue(prhs[0], "command");
    if (command == "new") {
        if (nrhs != 2 || nlhs != 1) throw std::invalid_argument("new requires one filename and one output");
        plhs[0] = convertPtr2Mat(SessionGateway::create(stringValue(prhs[1], "filename")).release());
        return;
    }
    if (command == "newtiled") {
        if (nrhs < 2 || nrhs > 4 || nlhs != 1)
            throw std::invalid_argument("newtiled requires a filename, optional cache path, rotor frame flag and one output");
        const auto cache = nrhs >= 3 ? stringValue(prhs[2], "cache filename") : std::string();
        plhs[0] = convertPtr2Mat(SessionGateway::createTiled(
            stringValue(prhs[1], "filename"), cache, nrhs == 4 && booleanValue(prhs[3])).release());
        return;
    }
    if (nrhs < 2) throw std::invalid_argument("second input must be a session handle");
    if (command == "delete") { destroyObject<SessionGateway>(prhs[1]); return; }
    SessionGateway *gateway = convertMat2Ptr<SessionGateway>(prhs[1]);
    auto &session = gateway->session();
    if (command == "backend") gateway->backend(stringValue(prhs[2], "backend"));
    else if (command == "mesh") {
        const auto count = session.prepareMesh();
        if (nlhs) plhs[0] = mxCreateDoubleScalar(count);
    } else if (command == "machineoutputs") {
        if (nrhs != 5 || nlhs != 1)
            throw std::invalid_argument("expected gap, peak and winding force flags and one output");
        session.validateTrial(gateway->trial());
        plhs[0] = machineOutputsStruct(femm::NativeMachineOutputs::evaluate(
            gateway->solver(), stringValue(prhs[2], "gap"), booleanValue(prhs[3]), booleanValue(prhs[4])));
    } else if (command == "nativesolver") {
        if (nrhs != 5 || nlhs) throw std::invalid_argument("expected method, partition and air material");
        session.setNativeSolver(stringValue(prhs[2], "method"), stringValue(prhs[3], "partition"),
                                stringValue(prhs[4], "rotor air material"));
        gateway->reject();
    } else if (command == "templateordering" || command == "nativestiffnesscache" ||
               command == "nativevolumebatching" || command == "nativemultigrid") {
        if (nrhs != 3 || nlhs) throw std::invalid_argument("expected one boolean flag");
        const bool enabled = booleanValue(prhs[2]);
        if (command == "templateordering") gateway->setTemplateOrdering(enabled);
        else if (command == "nativestiffnesscache") gateway->setNativeStiffnessCache(enabled);
        else if (command == "nativevolumebatching") gateway->setNativeVolumeBatching(enabled);
        else gateway->setNativeMultigrid(enabled);
    } else if (command == "bridge") {
        if (nrhs != 8 || nlhs || !mxIsDouble(prhs[7]) || mxIsComplex(prhs[7]) ||
            mxIsSparse(prhs[7]) || mxGetNumberOfElements(prhs[7]) != 3)
            throw std::invalid_argument("expected gap, air, layers, moving side, angle and three limits");
        const double layers = realScalar(prhs[4],"layers");
        if (!(layers >= 1 && layers <= 256 && layers == std::floor(layers)))
            throw std::invalid_argument("expected 1..256 whole layers");
        const double *limits = mxGetPr(prhs[7]);
        session.makeConformingGap(session.model().airGap(stringValue(prhs[2],"gap")),
                                  session.model().material(stringValue(prhs[3],"air")),
                                  static_cast<unsigned>(layers),booleanValue(prhs[5]),
                                  realScalar(prhs[6],"angle"),{limits[0],limits[1],limits[2]});
        gateway->reject();
    } else if (command == "annular") {
        if (nrhs != 9 || nlhs) throw std::invalid_argument("invalid annular arguments");
        std::optional<double> angle;
        if (!mxIsEmpty(prhs[8])) angle = realScalar(prhs[8],"angle");
        session.setAnnularDisplacement(realScalar(prhs[2],"inner radius"),realScalar(prhs[3],"outer radius"),
                                       realScalar(prhs[4],"dx"),realScalar(prhs[5],"dy"),
                                       booleanValue(prhs[6]),booleanValue(prhs[7]),angle);
        gateway->reject();
    } else if (command == "cartesian") {
        if (nrhs != 3 || nlhs || !mxIsDouble(prhs[2]) || mxIsComplex(prhs[2]) ||
            mxIsSparse(prhs[2]) || mxGetNumberOfDimensions(prhs[2]) != 2 ||
            (mxGetM(prhs[2]) && mxGetN(prhs[2]) != 9))
            throw std::invalid_argument("expected rows of one index and eight real coefficients");
        const auto &mesh = session.instancedMesh();
        femm::mesh::Displacements fields;
        const auto n = mxGetM(prhs[2]);
        const auto *values = mxGetPr(prhs[2]);
        for (mwSize i=0; i<n; ++i) {
            const auto id = values[i];
            if (!mesh || !(id >= 1 && id <= mesh->instances.size() && std::floor(id) == id))
                throw std::invalid_argument("expected one-based instance numbers");
            femm::mesh::Displacement2D field;
            for (int j=0; j<4; ++j) {
                field.dx[j] = values[i+(j+1)*n];
                field.dy[j] = values[i+(j+5)*n];
            }
            if (!fields.emplace(static_cast<std::size_t>(id)-1,field).second)
                throw std::invalid_argument("duplicate instance number");
        }
        session.setDisplacements(std::move(fields));
        gateway->reject();
    } else if (command == "eccentric") {
        if (nrhs != 5 || nlhs || !mxIsStruct(prhs[4]) || mxGetNumberOfElements(prhs[4]) != 1 ||
            mxIsComplex(prhs[3]))
            throw std::invalid_argument("expected gap name, real angle and scalar motion struct");
        std::map<std::string, double> values;
        for (int i = 0; i < mxGetNumberOfFields(prhs[4]); ++i) {
            const auto *field = mxGetFieldByNumber(prhs[4], 0, i);
            const auto *name = mxGetFieldNameByNumber(prhs[4], i);
            if (!field || mxIsComplex(field))
                throw std::invalid_argument("motion requires real scalar fields");
            values.emplace(name, scalarValue(field, name));
        }
        const auto motion = femm::AnalysisSession::RotorMotion::fromFields(values);
        session.setEccentricPosition(session.model().airGap(stringValue(prhs[2], "gap name")),
                                      motion, scalarValue(prhs[3], "mechanical angle"));
        gateway->reject();
    } else if (command == "nativeinstanced" || command == "nativewarmstart") {
        if (nrhs != 3) throw std::invalid_argument(command + " requires one boolean");
        const bool enabled = booleanValue(prhs[2]);
        if (command == "nativeinstanced") {
            const bool changed = enabled != session.nativeInstanced();
            session.setNativeInstanced(enabled);
            if (changed) gateway->reject();
        } else session.setNativeWarmStart(enabled);
    }
    else if (command == "frequency") session.setFrequency(scalarValue(prhs[2], "frequency"));
    else if (command == "time") session.setTime(scalarValue(prhs[2], "time"));
    else if (command == "circuit") {
        const auto id = session.model().circuit(stringValue(prhs[2], "circuit name"));
        const std::string kind = stringValue(prhs[3], "constraint");
        if (kind == "current") session.setCircuitCurrent(id, inputComplex(prhs[4], "value"));
        else if (kind == "voltage") session.setCircuitVoltage(id, inputComplex(prhs[4], "value"));
        else if (kind == "open") session.setCircuitOpen(id);
        else if (kind == "coupled") session.setCircuitCoupled(id);
        else throw std::invalid_argument("constraint must be current, voltage, open, or coupled");
        gateway->reject();
    } else if (command == "age") {
        session.setAirGapAngle(session.model().airGap(stringValue(prhs[2], "AGE name")),
                               scalarValue(prhs[3], "inner angle"), scalarValue(prhs[4], "outer angle"));
        gateway->reject();
    }
    else if (command == "instance") gateway->instanceRotational(
        scalarValue(prhs[2], "centerX"), scalarValue(prhs[3], "centerY"),
        scalarValue(prhs[4], "instanceCount"), scalarValue(prhs[5], "totalAngle"));
    else if (command == "instanceinfo") plhs[0] = gateway->instanceInfo();
    else if (command == "instanceoverride") gateway->instanceOverride(
        scalarValue(prhs[2], "instance"), scalarValue(prhs[3], "sourceLabel"),
        scalarValue(prhs[4], "circuit"), scalarValue(prhs[5], "magRotation"),
        scalarValue(prhs[6], "currentScale"));
    else if (command == "solve") { gateway->solve(); if (nlhs) plhs[0] = solveStatusStruct(*gateway); }
    else if (command == "result") plhs[0] = trialStruct(*gateway);
    else if (command == "export") gateway->writeSolution(stringValue(prhs[2], "solution path"));
    else if (command == "opendocument") gateway->openDocument(nlhs, plhs, nrhs, prhs);
    else if (command == "accept") gateway->accept();
    else if (command == "reject") gateway->reject();
    else if (command == "state") {
        const auto state = gateway->accepted();
        if (!state) { plhs[0] = mxCreateDoubleMatrix(0, 0, mxREAL); return; }
        const char *fields[] = {"modelRevision", "parameterRevision", "time", "backendState"};
        plhs[0] = mxCreateStructMatrix(1, 1, 4, fields);
        mxSetField(plhs[0],0,"modelRevision",mxCreateDoubleScalar(state->modelRevision));
        mxSetField(plhs[0],0,"parameterRevision",mxCreateDoubleScalar(state->parameterRevision));
        mxSetField(plhs[0],0,"time",mxCreateDoubleScalar(state->time));
        mxSetField(plhs[0],0,"backendState",mxCreateString(state->backendState.c_str()));
    } else if (command == "restore") {
        const mxArray *value = prhs[2];
        if (!mxIsStruct(value)) throw std::invalid_argument("saved state must be a struct");
        std::shared_ptr<femm::AcceptedState> state(new femm::AcceptedState);
        const mxArray *field = mxGetField(value, 0, "modelRevision");
        if (!field) throw std::invalid_argument("saved state has no modelRevision");
        state->modelRevision = static_cast<std::uint64_t>(scalarValue(field, "modelRevision"));
        field = mxGetField(value, 0, "parameterRevision");
        if (!field) throw std::invalid_argument("saved state has no parameterRevision");
        state->parameterRevision = static_cast<std::uint64_t>(scalarValue(field, "parameterRevision"));
        field = mxGetField(value, 0, "time");
        if (!field) throw std::invalid_argument("saved state has no time");
        state->time = scalarValue(field, "time");
        field = mxGetField(value, 0, "backendState");
        if (!field) throw std::invalid_argument("saved state has no backendState");
        state->backendState = stringValue(field, "backendState");
        gateway->restore(state);
    } else if (!dispatchPostProcessor(command, gateway->postProcessor(),
                                      nlhs, plhs, nrhs, prhs))
        throw std::invalid_argument("unknown session command: " + command);
} catch (const std::exception &error) {
    mexErrMsgIdAndTxt("MFEMM:session:error", "%s", error.what());
}
