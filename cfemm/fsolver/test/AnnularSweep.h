// Extended, opt-in RNFoundry full-ring displacement experiment.
// Included with the existing G5.5 fixture and independent drawing helpers.
// Differentiate the discrete coenergy with respect to a translation
// at fixed currents. In the air layers the only explicit derivative is
// the metric term. Invert the collar map to obtain each node's velocity.
CComplex annularWork(const FPProc &post, double dx, double dy)
{
    constexpr double mu0 = 4.*3.14159265358979323846e-7;
    constexpr double lo = .056501, hi = .058499, width = hi-lo;
    const double a = width*width-dx*dx-dy*dy;
    std::vector<double> velocity;
    for (const auto &node : post.meshnode) {
        const double x = node.x, y = node.y;
        const double b = width*hi-x*dx-y*dy;
        const double c = hi*hi-x*x-y*y;
        velocity.push_back(c <= 0. ? 0. : std::hypot(x-dx,y-dy) <= lo ? 1. :
                           c/(b+std::sqrt(b*b-a*c)));
    }
    CComplex work;
    for (const auto &e : post.meshelem) {
        const auto &p = post.meshnode[e.p[0]];
        const auto &q = post.meshnode[e.p[1]];
        const auto &r = post.meshnode[e.p[2]];
        const double u = velocity[e.p[1]]-velocity[e.p[0]];
        const double v = velocity[e.p[2]]-velocity[e.p[0]];
        if (!u && !v) continue;
        check(post.blockproplist[post.blocklist[e.lbl].BlockType].BlockName == "Air",
              "non-air work term");
        const double x = u*(r.y-p.y)-v*(q.y-p.y);
        const double y = v*(q.x-p.x)-u*(r.x-p.x);
        const double t = .5*(e.B1.re*e.B1.re-e.B2.re*e.B2.re);
        const double h = e.B1.re*e.B2.re;
        work -= CComplex(t*x+h*y,h*x-t*y)*(.5*post.Depth/mu0);
    }
    return work;
}

void annularSweep(const std::string &input, const std::string &external,
                  const std::string &mode, unsigned layers, double angle, int first, int last)
{
    using Clock = std::chrono::steady_clock;
    const auto elapsed = [](Clock::time_point t) {
        return std::chrono::duration<double>(Clock::now()-t).count();
    };
    const bool wave = mode.find("wave") != std::string::npos;
    const bool work = mode.find("work") != std::string::npos;
    const bool redraw = mode.find("redraw") == 0;
    const bool nonlinear = mode.find("nonlinear") != std::string::npos;
    const bool screen = mode == "screen" || mode == "band";
    const bool warm = mode.find("warm") != std::string::npos;
    const bool fine = mode.find("fine") != std::string::npos;
    auto start = Clock::now();
    tiled::TiledModel model;
    std::vector<tiled::TiledDiagnostic> errors;
    check(tiled::loadTiledModelJson(readFile(input),model,errors),"missing gap fixture");
    model.precision = 1.e-12;
    if (!nonlinear) linearizeSteel(model.materialProps);
    const double amps = nonlinear ? 5. : 1.25;
    const auto drive = [&](AnalysisSession &session) {
        for (int j=1;j<=3;++j)
            session.setCircuitCurrent(session.model().circuit(std::to_string(j)),j==1 ? amps : -.5*amps);
    };
    std::unique_ptr<AnalysisSession> session;
    std::shared_ptr<FSolverAnalysisBackend> backend;
    const char *name = "ID: 2 - gap";
    if (!redraw) {
        fmesher::TangleMesherBackend mesher;
        mesh::MeshingOptions sizing;
        if (fine)
            refineCoggingTileMesh(model,model.minAngle,.125,.0004,.000125);
        else {
            model.minAngle = 15.;
            sizing.defaultElementSize = .001428125;
            sizing.forceMaximumElementArea = true;
        }
        auto meshed = fmesher::meshTiledModel(model,mesher,sizing);
        check(meshed.ok,"failed to mesh gap fixture");
        backend = std::make_shared<FSolverAnalysisBackend>();
        backend->setTemplateOrdering(true);
        backend->setNativeStiffnessCache(true);
        backend->setNativeVolumeBatching(true);
        backend->setNativeMultigrid(default_backend_kind() == BackendKind::Petsc);
        session = std::make_unique<AnalysisSession>(ModelDefinition(sessionProblem(model)),backend);
        session->setInstancedMesh(std::move(meshed.instanced));
        session->setNativeInstanced(true);
        if (mode != "band")
            session->makeConformingGap(session->model().airGap(name), session->model().material("Air"),
                                       layers,false,angle);
        session->setNativeWarmStart(true);
        if (!nonlinear) session->setNativeSolver("linear");
        drive(*session);
    }
    double meshTime = elapsed(start);
    struct Pose { double percent, transverse, degrees; };
    std::vector<Pose> positions;
    if (wave) {
        for (int i=0; i<=last; ++i) positions.push_back({double(first),0.,angle+i*2.5});
    } else if (work) {
        positions.push_back({double(first),0.,angle});
        for (double h : {-.5,-.25,.25,.5}) {
            positions.push_back({first+h,0.,angle});
            positions.push_back({double(first),h,angle});
        }
    } else if (first == -1) {
        for (double p : {0.,5.,10.,25.,45.,75.,90.,95.}) positions.push_back({p,0.,angle});
    } else {
        for (int p=first; p<=last; ++p) positions.push_back({double(p),0.,angle});
    }
    for (auto pose : positions) {
        const auto percent = pose.percent;
        angle = pose.degrees;
        const double dx = .002*percent/100., dy = .002*pose.transverse/100.;
        start = Clock::now();
        if (redraw) {
            auto problem = staticDrawing(external,dx,dy,angle*std::acos(-1.)/180.,true);
            if (nonlinear) {
                for (auto &base : problem->blockproplist) {
                    const auto &m = dynamic_cast<const CMMaterialProp &>(*base);
                    if (m.BlockName == "1117 Steel") base = std::make_unique<CMMaterialProp>(*model.materialProps.at(2));
                    else if (m.H_c) base = std::make_unique<CMMaterialProp>(*model.materialProps.at(1));
                }
            }
            if (mode.find("refine") != std::string::npos)
                for (auto &label : problem->labellist)
                    if (!label->isHole() && label->MaxArea > 0.) label->MaxArea *= .64;
            backend = std::make_shared<FSolverAnalysisBackend>();
            session = std::make_unique<AnalysisSession>(ModelDefinition(std::move(problem)),
                std::make_shared<fmesher::TangleMesherBackend>(),backend);
            drive(*session);
            session->prepareMesh();
            meshTime = elapsed(start);
        } else {
            try {
                if (mode == "band") {
                    AnalysisSession::RotorMotion motion{.056501,.05716666666666667-1.e-6};
                    motion.staticX = dx;
                    session->setEccentricPosition(session->model().airGap(name),motion,angle);
                } else session->setAnnularDisplacement(.056501,.058499,dx,dy,false,warm,angle);
            } catch (const std::exception &e) {
                std::cout << "rejected percent=" << percent << " angle=" << angle << " reason=" << e.what() << std::endl;
                continue;
            }
        }
        const double edit = redraw ? 0. : elapsed(start);
        const auto q = session->diagnostics().quality;
        std::cout << std::setprecision(15) << "pose percent=" << percent << " angle=" << angle
                  << " dy_m=" << dy << " clearance_m=" << .002-std::hypot(dx,dy) << " ratio=" << q.minimumAreaRatio
                  << " min_deg=" << q.minimumAngleDegrees << " mesh_s=" << meshTime
                  << " edit_s=" << edit << std::endl;
        meshTime = 0.;
        if (screen) continue;
        start = Clock::now();
        const auto trial = session->solve();
        const double solve = elapsed(start);
        start = Clock::now();
        FPProc post;
        const auto &solver = backend->solvedSolver();
        if (redraw)
            xfemm_test::prepareCircuitPostprocessor(post,session->model().problem(),solver,solver,
                trial.real->nodal.magneticVectorPotential);
        else {
            check(post.OpenNativeDocument(session->model().problem(),*backend),"opening bridge solution");
            if (nonlinear) checkSteel(model,solver);
        }
        check(post.agelist.empty(),"unexpected sliding elements");
        for (auto &b : post.blocklist) b.IsSelected = true;
        const double energy = post.BlockIntegral(2).re, coenergy = post.BlockIntegral(17).re;
        for (auto &b : post.blocklist) {
            const auto &mat = post.blockproplist.at(b.BlockType);
            b.IsSelected = std::hypot(b.x-dx,b.y-dy) < .0565 && (mat.H_c || mat.BHpoints || mat.BlockName=="1117 Steel");
        }
        check(post.MakeMask() && post.bHasMask,"missing stress mask");
        const double fx = post.BlockIntegral(18).re, fy = post.BlockIntegral(19).re;
        const double torque = post.BlockIntegral(22).re;
        const auto derivative = redraw ? CComplex(NAN,NAN) : annularWork(post,dx,dy);
        double peak = 0.;
        for (const auto &e : post.meshelem)
            if (post.blockproplist.at(post.blocklist.at(e.lbl).BlockType).BHpoints)
                peak = std::max(peak,std::hypot(e.B1.re,e.B2.re));
        const auto &stats = solver.planarStatistics;
        const auto &attempt = backend->nativeSolveReport();
        std::cout << "load percent=" << percent << " nodes=" << post.meshnode.size()
                  << " elements=" << post.meshelem.size() << " fx=" << fx << " fy=" << fy
                  << " torque_O=" << torque << " torque_C=" << torque-dx*fy+dy*fx
                  << " work_x=" << derivative.re << " work_y=" << derivative.im
                  << " energy=" << energy << " coenergy=" << coenergy << " peak_T=" << peak;
        for (int j=0;j<3;++j) std::cout << " flux" << j << "=" << post.GetFluxLinkage(j).re;
        std::cout << " post_s=" << elapsed(start) << " solve_s=" << solve
                  << " assembly_s=" << stats.assemblySeconds << " linear_s=" << stats.linearSeconds
                  << " iterations=" << stats.iterations << " assemblies=" << stats.assemblies
                  << " orderings=" << backend->preparationWork().orderings
                  << " seeded=" << attempt.first.seedUsed
                  << " retry=" << (attempt.coldRetry.status != NativeStaticSolveReport::Status::NotRun)
                  << " trial_T=" << attempt.first.peakIsotropicB << std::endl;
    }
}
