// Extended, opt-in RNFoundry full-ring displacement experiment.
// Included with the existing G5.5 fixture and independent drawing helpers.
// Differentiate the discrete coenergy with respect to a translation
// at fixed currents. In the air layers the only explicit derivative is
// the metric term. Invert the collar map to obtain each node's velocity.
CComplex annularWork(const FPProc &post, double dx, double dy, double lo, double hi)
{
    constexpr double mu0 = 4.*3.14159265358979323846e-7;
    const double width = hi-lo;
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

// Compare a fixed physical sector on both sides of the meshing experiment.
// This machine's drawn gap is bounded by two circles, even across slot mouths.
// Use whole air triangles selected by centroid. Areas are not clipped.
std::string annularGapStatistics(const FPProc &post, double dx)
{
    const double pi = std::acos(-1.);
    double area = 0., minimum = 180.;
    std::vector<double> spans, shapes, heights;
    for (const auto &element : post.meshelem) {
        const auto &p = post.meshnode[element.p[0]];
        const auto &q = post.meshnode[element.p[1]];
        const auto &r = post.meshnode[element.p[2]];
        const double x = (p.x+q.x+r.x)/3., y = (p.y+q.y+r.y)/3.;
        const double radius = std::hypot(x,y);
        if (std::abs(std::atan2(y,x)) > pi/18. || radius > .0585 ||
            std::hypot(x-dx,y) < .0565 ||
            post.blockproplist.at(post.blocklist.at(element.lbl).BlockType).BlockName != "Air")
            continue;
        const double twice = std::abs((q.x-p.x)*(r.y-p.y)-(q.y-p.y)*(r.x-p.x));
        const double a = std::hypot(q.x-p.x,q.y-p.y);
        const double b = std::hypot(r.x-p.x,r.y-p.y);
        const double c = std::hypot(r.x-q.x,r.y-q.y);
        const double longest = std::max({a,b,c});
        check(twice > 0., "degenerate gap triangle");
        const auto tangent = [&](const auto &v) { return (x*v.y-y*v.x)/radius; };
        const double width = std::max({tangent(p),tangent(q),tangent(r)}) -
                             std::min({tangent(p),tangent(q),tangent(r)});
        spans.push_back(width*1.e6);
        shapes.push_back(longest*longest/twice);
        heights.push_back(twice/longest*1.e6);
        minimum = std::min(minimum,180./pi*std::asin(std::min(1.,twice/std::max({a*b,a*c,b*c}))));
        area += .5*twice*1.e6;
    }
    check(!spans.empty(), "empty near-clearance window");
    std::ostringstream out;
    out << std::setprecision(12) << " gap_triangles=" << spans.size()
        << " gap_mm2=" << area << " gap_min_deg=" << minimum;
    const auto describe = [&](const char *name, std::vector<double> &values) {
        std::sort(values.begin(),values.end());
        out << ' ' << name << "_p50=" << values[(values.size()-1)/2]
            << ' ' << name << "_p90=" << values[9*(values.size()-1)/10]
            << ' ' << name << "_max=" << values.back();
    };
    describe("span_um",spans);
    describe("altitude_um",heights);
    describe("aspect",shapes);
    return out.str();
}

void annularSweep(const std::string &input, const std::string &external,
                  const std::string &mode, unsigned layers, double angle, int first, int last,
                  const std::string &traceFile)
{
    using Clock = std::chrono::steady_clock;
    const auto elapsed = [](Clock::time_point t) {
        return std::chrono::duration<double>(Clock::now()-t).count();
    };
    const std::vector<std::string> modes{"cold","warm","redraw","fine-warm","screen","band","thin",
        "nonlinear","nonlinear-warm","redraw-nonlinear","nonlinear-gram-warm","fine-nonlinear-gram-warm",
        "gap-warm","fine-gap-warm","redraw-gap","gap-cold","gap-local-warm","gap-local-cold",
        "gap-input-warm","gap-core-warm","gap-budget-warm","gap-budget-cold",
        "gap-core-cold","gap-manual-warm","gap-manual-cold",
        "fine-mask-warm","redraw-mask","wave","redraw-wave","work-warm","fine-wave","redraw-refine","fine-work-warm"};
    check(std::find(modes.begin(),modes.end(),mode) != modes.end() &&
          first >= -1 && first <= 100 && last >= 0 && last <= 360,
          "unknown annular mode or invalid range");
    const bool gapStudy = mode.find("gap") != std::string::npos;
    const bool core = mode.find("core") != std::string::npos;
    const bool manual = mode.find("gap-manual") == 0;
    const bool budget = manual || mode.find("gap-budget") == 0;
    const bool gram = mode.find("gram") != std::string::npos;
    const bool thin = mode == "thin";
    const bool band = mode == "band" || thin;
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
    // The core cases leave up to 25 micrometres of air rigid on
    // either side. Use the identical map for the virtual work check.
    const double lo = core ? .056525 : .056501;
    const double hi = core ? .058475 : .058499;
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
        // The budget experiment compares explicit regional limits with
        // automatic sizing. Change only the temporary mesher input.
        struct StudyMesher : fmesher::MesherBackend {
            fmesher::TangleMesherBackend tangle;
            bool automatic = true;
            const char *name() const override { return tangle.name(); }
            mesh::MeshResult mesh(FemmProblem &problem, const mesh::MeshingRequest &request) override
            {
                if (!automatic) problem.DoSmartMesh = false;
                return tangle.mesh(problem,request);
            }
        } mesher;
        mesher.automatic = !manual;
        mesh::MeshingOptions sizing;
        if (fine)
            refineCoggingTileMesh(model,model.minAngle,.125,.0004,.000125);
        else if (mode.find("gap-input") != 0) {
            if (!budget) model.minAngle = 15.;
            sizing.defaultElementSize = budget ? .0022 : .001428125;
            // Tangle's forced global area replaces even smaller label caps.
            // Preserve the coarse ceiling while allowing local refinement.
            const bool local = mode.find("gap-local") == 0;
            sizing.forceMaximumElementArea = !local && !manual;
        }
        auto meshed = fmesher::meshTiledModel(model,mesher,sizing);
        check(meshed.ok,"failed to mesh gap fixture");
        if (band)
            for (auto &label : meshed.instanced.templateLabels.at(
                     meshed.instanced.airGapCouplings.at(0).innerTemplate))
                if (!label.MagDirFctn.empty()) label.magnetisationOriginMetres = CComplex();
        backend = std::make_shared<FSolverAnalysisBackend>();
        backend->setTemplateOrdering(true);
        backend->setNativeStiffnessCache(true);
        backend->setNativeVolumeBatching(true);
        backend->setNativeMultigrid(!gram && default_backend_kind() == BackendKind::Petsc);
        session = std::make_unique<AnalysisSession>(ModelDefinition(sessionProblem(model)),backend);
        session->setInstancedMesh(std::move(meshed.instanced));
        session->setNativeInstanced(true);
        if (!band)
            session->makeConformingGap(session->model().airGap(name), session->model().material("Air"),
                                       layers,false,angle);
        session->setNativeWarmStart(true);
        if (!nonlinear) session->setNativeSolver("linear");
        if (gram) session->setNativeSolver("newton-gram");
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
    } else if (gapStudy && first == -1) {
        for (double p : {0.,45.,75.,90.,95.}) positions.push_back({p,0.,angle});
    } else if (first == -1) {
        for (double p : {0.,5.,10.,25.,45.,75.,90.,95.}) positions.push_back({p,0.,angle});
    } else {
        for (int p=first; p<=last; ++p) positions.push_back({double(p),0.,angle});
    }
    check(traceFile.empty() || (!redraw && !band && !screen && positions.size()==1),
          "trace export requires a single conforming pose");
    const bool compareMasks = mode.find("mask") != std::string::npos;
    std::vector<bool> lastMask;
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
                if (band) {
                    AnalysisSession::RotorMotion motion{.056501,model.couplings.at(0).innerRadiusMetres-1.e-6};
                    motion.staticX = dx;
                    session->setEccentricPosition(session->model().airGap(name),motion,angle);
                } else session->setAnnularDisplacement(lo,hi,dx,dy,false,warm,angle);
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
        if (!traceFile.empty()) {
            std::ofstream file(traceFile);
            file << "side,angle,A,radius,cx,cy,dx,dy,depth\n" << std::setprecision(17);
            const auto &gap = model.couplings.at(0);
            const auto &strip = session->instancedMesh()->templates.back().localMesh;
            for (int side = 0; side < 2; ++side) {
                const auto radius = side ? gap.outerRadiusMetres : gap.innerRadiusMetres;
                const auto fraction = (hi-radius)/(hi-lo);
                const double cx = fraction*dx, cy = fraction*dy;
                std::size_t seen = 0;
                for (const auto &node : post.meshnode) {
                    if (std::abs(std::hypot(node.x-cx,node.y-cy)-radius) > 1.e-11) continue;
                    file << side << ',' << std::atan2(node.y-cy,node.x-cx) << ',' << node.A.re << ','
                         << radius << ',' << cx << ',' << cy << ',' << dx << ',' << dy << ','
                         << post.Depth << '\n';
                    ++seen;
                }
                check(seen*(layers+1)==strip.nodes.size(),"ambiguous circular trace");
            }
            file.close();
            check(bool(file),"writing potential traces");
            if (!nonlinear) {
                // Native-endian temporary file for the independent linear
                // interface experiment. No mesh is retained by the session.
                std::ofstream body(traceFile+".p1",std::ios::binary);
                const auto record = [&](std::initializer_list<double> values) {
                    body.write(reinterpret_cast<const char *>(values.begin()),
                               values.size()*sizeof(double));
                };
                record({double(post.meshnode.size()),double(post.meshelem.size()),dx,dy,post.Depth});
                for (const auto &node : post.meshnode)
                    record({node.x,node.y,node.A.re});
                std::size_t removed = 0;
                for (const auto &e : post.meshelem) {
                    const auto &mat = post.blockproplist.at(post.blocklist.at(e.lbl).BlockType);
                    // The DC wire model uses unit permeability (native_static2d).
                    check(!mat.BHpoints && mat.LamFill == 1. && mat.mu_x == mat.mu_y &&
                          (mat.LamType == 0 || (mat.LamType == 3 && mat.mu_x == 1.)),
                          "modal export requires linear isotropic regions");
                    const bool air = std::size_t(e.lbl)+1 == post.blocklist.size();
                    removed += air;
                    record({double(e.p[0]),double(e.p[1]),double(e.p[2]),mat.mu_x,double(air)});
                }
                body.close();
                check(body && removed == strip.elements.size(),"incorrect strip ownership");
            }
        }
        check(post.agelist.size() == (band ? 1u : 0u),"unexpected sliding elements");
        for (auto &b : post.blocklist) b.IsSelected = true;
        double energy = post.BlockIntegral(2).re, coenergy = post.BlockIntegral(17).re;
        double fx, fy, torque;
        if (band) {
            CComplex stored, x, y;
            check(post.gapTimeAvgStoredEnergyIntegral(name,stored) == FPProcError::NoError &&
                  post.gapDCTorqueIntegral(name,torque) == FPProcError::NoError &&
                  post.gapDCForceIntegral(name,x,y) == FPProcError::NoError,"missing AGE load");
            fx = x.re;
            fy = y.re;
            energy += stored.re;
            coenergy += stored.re;
        } else {
            for (auto &b : post.blocklist) {
                const auto &mat = post.blockproplist.at(b.BlockType);
                b.IsSelected = std::hypot(b.x-dx,b.y-dy) < .0565 &&
                               (mat.H_c || mat.BHpoints || mat.BlockName=="1117 Steel");
            }
            check(post.MakeMask() && post.bHasMask,"missing stress mask");
            fx = post.BlockIntegral(18).re;
            fy = post.BlockIntegral(19).re;
            torque = post.BlockIntegral(22).re;
        }
        std::ostringstream maskData;
        if (compareMasks) {
            // FPProc::MakeMask uses its default regional coefficients for
            // both 0 and 5, but thresholds the nodal solution only for 0.
            // Check that correspondence point by point before comparing.
            std::vector<bool> cut;
            for (const auto &node : post.meshnode) cut.push_back(node.msk != 0.);
            post.WeightingScheme = 5;
            post.bHasMask = false;
            check(post.MakeMask() && post.bHasMask,"missing continuous mask");
            const bool comparable = !redraw && !lastMask.empty();
            if (comparable)
                check(lastMask.size()==cut.size() && backend->preparationWork().orderings==1,
                      "mask comparison requires preserved numbering");
            std::size_t changes = 0;
            for (std::size_t j=0; j<cut.size(); ++j) {
                const double value = post.meshnode[j].msk;
                check(std::isfinite(value) && cut[j]==(value>.5),"inconsistent thresholded mask");
                if (comparable && lastMask[j]!=cut[j]) ++changes;
            }
            if (comparable) maskData << " mask_changes=" << changes;
            if (!redraw) lastMask = std::move(cut);
            const double unroundedX = post.BlockIntegral(18).re;
            const double unroundedY = post.BlockIntegral(19).re;
            maskData << std::setprecision(15) << " unrounded_fx=" << unroundedX
                     << " unrounded_fy=" << unroundedY
                     << " unrounded_torque_C=" << post.BlockIntegral(22).re-dx*unroundedY+dy*unroundedX;
        }
        const auto derivative = (redraw || band) ? CComplex(NAN,NAN) : annularWork(post,dx,dy,lo,hi);
        double peak = 0.;
        for (const auto &e : post.meshelem)
            if (post.blockproplist.at(post.blocklist.at(e.lbl).BlockType).BHpoints)
                peak = std::max(peak,std::hypot(e.B1.re,e.B2.re));
        const auto &stats = solver.planarStatistics;
        const auto &attempt = backend->nativeSolveReport();
        const auto counters = backend->nativeStatistics();
        const auto &accepted = counters.coldRetry ? attempt.coldRetry : attempt.first;
        std::size_t symbolic = 0;
        for (const auto &step : accepted.newtonSteps) symbolic += step.symbolicBuilds;
        std::cout << "load percent=" << percent << " nodes=" << post.meshnode.size()
                  << " elements=" << post.meshelem.size() << " fx=" << fx << " fy=" << fy
                  << " torque_O=" << torque << " torque_C=" << torque-dx*fy+dy*fx
                  << maskData.str() << " work_x=" << derivative.re << " work_y=" << derivative.im
                  << " energy=" << energy << " coenergy=" << coenergy << " peak_T=" << peak;
        for (int j=0;j<3;++j) std::cout << " flux" << j << "=" << post.GetFluxLinkage(j).re;
        const auto postSeconds = elapsed(start);
        if (gapStudy) std::cout << annularGapStatistics(post,dx);
        std::cout << " post_s=" << postSeconds << " solve_s=" << solve
                  << " assembly_s=" << stats.assemblySeconds << " linear_s=" << stats.linearSeconds
                  << " iterations=" << stats.iterations << " assemblies=" << stats.assemblies
                  << " orderings=" << backend->preparationWork().orderings
                  << " seeded=" << attempt.first.seedUsed
                  << " retry=" << (attempt.coldRetry.status != NativeStaticSolveReport::Status::NotRun)
                  << " factor_builds=" << counters.factorBuilds << " factor_hits=" << counters.factorHits
                  << " symbolic_builds=" << symbolic << " symbolic_hits=" << counters.symbolicHits
                  << " gram_patterns=" << counters.gramPatterns << " h1_reuses=" << accepted.stiffnessReuses
                  << " batches=" << accepted.volumeBatches
                  << " trial_T=" << (redraw ? stats.peakIsotropicB :
                      std::max(attempt.first.peakIsotropicB,attempt.coldRetry.peakIsotropicB))
                  << std::endl;
    }
}
