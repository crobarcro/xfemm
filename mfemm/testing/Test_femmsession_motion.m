function Test_femmsession_motion (expectedCholmod)
%TEST_FEMMSESSION_MOTION Check native motion and trial lifetime on a full ring.
    root = fileparts (mfilename ('fullpath'));
    file = fullfile (root, 'tiled_motion.json');
    % A conforming connection has ordinary air elements and no AGE.
    b = xfemm.femmsession (file);
    cleanupGap = onCleanup (@() delete (b)); %#ok<NASGU>
    b.setNativeInstanced (true);
    b.setNativeWarmStart (true);
    b.setCircuit ('field', 'current', 60);
    b.setCircuit ('armature', 'current', 36);
    b.setCircuit ('slot', 'current', 31);
    mustFail (@() b.makeConformingGap ('band', 'steel', 2));
    b.makeConformingGap ('band', 'air', 2);
    b.setAnnularDisplacement (0.04001, 0.04790, 0, 0);
    b.solve ();
    base = b.result ();
    b.setAnnularDisplacement (0.04001, 0.04790, 0.0003, -0.0002, false, true);
    mustFail (@() b.result ());
    status = b.solve ();
    assert (status.warmStartUsed);
    for theta = pi/4 + (0:3) * pi/2
        for radius = [0.0275, 0.0375]
            b.selectblock (radius*cos(theta) + 0.0003, radius*sin(theta) - 0.0002);
        end
    end
    forces = [b.blockintegral(18), b.blockintegral(19), b.blockintegral(22)];
    assert (all (isfinite (forces)) && abs (forces(3)) > 1);
    mustFail (@() b.setAnnularDisplacement (0.04001, 0.04790, 0.009, 0, false, true, 7));
    check = b.instancedInfo ();
    assert (check.movementRejected && check.nativeOrderingBuildCount == 1);
    assert (abs (check.minimumClearanceMetres - (0.00789 - hypot (0.0003,0.0002))) < 1e-12);
    assert (b.blockintegral(18) == forces(1));
    b.setAnnularDisplacement (0.04001, 0.04790, 0, 0, false, true, 7);
    status = b.solve ();
    assert (~status.warmStartUsed);
    b.setAnnularDisplacement (0.04001, 0.04790, 0, 0, false, false, 0);
    b.solve ();
    restored = b.result ();
    assert (norm (base.A - restored.A, inf) < 1e-8);
    rows = zeros (check.instanceCount, 9);
    rows(:,1) = (1:check.instanceCount)';
    rows(:,2) = 0.001;
    b.setCartesianDisplacements (rows);
    b.solve ();
    moved = b.result ();
    assert (norm (base.A - moved.A, inf) < 1e-8);
    b.setCartesianDisplacements ([]);

    source = fileread (file);
    motion = struct ('rotorRadius', 0.04001, 'fixedRadius', 0.04299, ...
                     'dynamicX', 0.0003, 'staticY', -0.0002, ...
                     'radialAmplitude', 0.00012, 'phaseDegrees', 17);
    s = xfemm.femmsession (file);
    cleanup = onCleanup (@() delete (s)); %#ok<NASGU>
    mustFail (@() s.setNativeSolver ('newton'));
    s.setNativeInstanced (true);
    s.setTemplateOrdering (true);
    s.setNativeWarmStart (true);
    s.setCircuit ('field', 'current', 60);
    s.setCircuit ('armature', 'current', 36);
    s.setCircuit ('slot', 'current', 31);
    s.setEccentricPosition ('band', 13.125, motion);
    % Compare both methods on the same generated mesh.
    if strcmpi (getenv ('XFEMM_SOLVER_BACKEND'), 'petsc')
        s.setNativeMultigrid (true);
    end
    ordinary = s.solve ();
    direct = s.machineOutputs ('band', true, true);
    info = s.instancedInfo ();
    if nargin, assert (info.newtonCholmod == expectedCholmod); end
    assert (~info.postProcessorReady && info.nativeOutputExpansions == 0);
    assert (direct.gapCopies == 1 && direct.peakSteel > 0 && numel (direct.circuits) == 3);
    assert (hypot (direct.windingFx, direct.windingFy) > 0);
    circuits = s.machineOutputs ();
    assert (circuits.gapCopies == 0 && isequal (circuits.circuits, direct.circuits));
    mustFail (@() s.machineOutputs ('missing'));
    reference = s.result ();
    [ox, oy] = s.gapintegral ('band', 1);
    ot = s.gapintegral ('band', 0);
    assert (norm ([direct.fx - ox, direct.fy - oy, direct.torque - ot], inf) < 1e-10);
    for i = 1:numel (direct.circuits)
        c = direct.circuits(i);
        props = s.getcircuitprops (c.name);
        assert (norm ([c.current; c.voltage; c.linkage] - props(:), inf) < 1e-10);
    end
    s.setNativeStiffnessCache (true);
    s.setNativeVolumeBatching (true);
    s.setNativeMultigrid (false);
    for name = {'newton-amd', 'newton-gram'}
        mustFail (@() s.setNativeSolver (name{1}, 'global', 'air'));
        if ~info.newtonCholmod
            mustFail (@() s.setNativeSolver (name{1}));
            after = s.machineOutputs ('band');
            assert (after.torque == direct.torque);
            continue;
        end
        s.setNativeSolver (name{1});
        status = s.solve ();
        assert (strcmp (status.nativeSolver, name{1}) && status.interfaceFactors > 0);
        assert ((status.gramPatterns > 0) == strcmp (name{1}, 'newton-gram'));
        assert (~status.warmStartUsed && ~status.coldRetry);
        after = s.machineOutputs ('band');
        assert (abs (after.torque - ot) < 1e-6);
        check = s.result ();
        assert (norm (reference.A - check.A, inf) < 1e-7);
        repeat = s.solve ();
        assert (repeat.warmStartUsed);
    end
    s.setNativeSolver ('newton', 'panels', 'air');
    mustFail (@() s.machineOutputs ());
    first = s.solve ();
    assert (strcmp (first.nativeSolver, 'newton') && strcmp (first.nativePartition, 'panels'));
    assert (~first.warmStartUsed && ~first.coldRetry && first.residual <= 1e-11);
    assert (first.stiffnessReuses > 0 && first.volumeBatches > 0);
    assert (first.gramPatterns == 0 && first.interfaceFactors == 0);
    assert (first.factorBuilds > 0 && first.symbolicHits > 0 && first.retainedDofs < first.nodeCount);
    trial = s.result ();
    [fx, fy] = s.gapintegral ('band', 1);
    torque = s.gapintegral ('band', 0);
    fprintf ('Motion nodes %d, ordinary %.9g %.9g %.9g, recovered %.9g %.9g %.9g\n', ...
             first.nodeCount, ox, oy, ot, fx, fy, torque);
    assert (strcmp (ordinary.nativeSolver, 'ordinary'));
    assert (norm (reference.A - trial.A, inf) < 1e-7);
    assert (norm ([fx, fy, torque] - [ox, oy, ot], inf) < 1e-6);
    assert (norm ([fx, fy, torque] - [0.92310161, 2.74257021, -7.17401174]) < 1e-5);
    assert (norm (trial.current(:) - [60; 36; 31]) < 1e-10);
    mustFail (@() s.setNativeSolver ('explicit'));
    mustFail (@() s.setNativeSolver ('lagged', 'global', 'air'));
    bad = motion;
    bad.order = 2.5;
    mustFail (@() s.setEccentricPosition ('band', 25, bad));
    bad = motion;
    bad.dynamicX = 0.005;
    mustFail (@() s.setEccentricPosition ('band', 25, bad));
    info = s.instancedInfo ();
    assert (info.movementRejected && info.minimumClearanceMetres > 0);
    assert (info.minimumAreaRatio > 0 && info.minimumAngleDegrees > 0);
    after = s.result ();
    assert (isequal (after.A, trial.A) && isequal (after.fluxLinkage, trial.fluxLinkage));
    repeat = s.solve ();
    assert (repeat.warmStartUsed && repeat.assemblies == 1 && repeat.iterations == 0);
    s.setCircuit ('slot', 'current', 32);
    changed = s.solve ();
    assert (changed.warmStartUsed && ~changed.coldRetry);
    motion.staticY = 0;
    s.setEccentricPosition ('band', 15, motion);
    mustFail (@() s.result ());
    moved = s.solve ();
    assert (~moved.warmStartUsed);
    info = s.instancedInfo ();
    assert (info.nativeOrderingBuildCount == 1 && info.materializationCount == 0);
    assert (strcmp (source, fileread (file)));

    linear = xfemm.femmsession (fullfile (root, 'tiled_ring.json'));
    cleanupLinear = onCleanup (@() delete (linear)); %#ok<NASGU>
    linear.setNativeInstanced (true);
    linear.setCircuit ('phase', 'current', 1);
    linear.setNativeSolver ('explicit');
    a = linear.solve ();
    reference = linear.result ();
    linear.setNativeSolver ('implicit');
    b = linear.solve ();
    recovered = linear.result ();
    assert (a.factorBuilds > 0 && b.factorBuilds > 0);
    assert (norm (reference.A - recovered.A, inf) < 1e-7);
    fprintf ('femmsession native motion test passed.\n');
end

function mustFail (operation)
    failed = false;
    try
        operation ();
    catch err
        failed = strcmp (err.identifier, 'MFEMM:session:error');
    end
    assert (failed, 'Expected a session error');
end
