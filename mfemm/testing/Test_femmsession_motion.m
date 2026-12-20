function Test_femmsession_motion ()
%TEST_FEMMSESSION_MOTION Check native motion and trial lifetime on a full ring.
    root = fileparts (mfilename ('fullpath'));
    file = fullfile (root, 'tiled_motion.json');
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
    ordinary = s.solve ();
    reference = s.result ();
    [ox, oy] = s.gapintegral ('band', 1);
    ot = s.gapintegral ('band', 0);
    s.setNativeSolver ('newton', 'panels', 'air');
    first = s.solve ();
    assert (strcmp (first.nativeSolver, 'newton') && strcmp (first.nativePartition, 'panels'));
    assert (~first.warmStartUsed && ~first.coldRetry && first.residual <= 1e-11);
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
