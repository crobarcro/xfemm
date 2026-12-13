function Test_femmsession_tiled
%TEST_FEMMSESSION_TILED Smoke-test the tiled-magnetic JSON session loader.
%   Loads a tiled model, meshes each tile once, repeats it, and solves.

    repositoryRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    modelFile = fullfile(repositoryRoot, 'mfemm', 'testing', 'tiled_ring.json');
    cacheFile = [tempname(), '.mesh'];
    session = xfemm.femmsession(modelFile, cacheFile);
    cacheCleanup = onCleanup(@() delete(cacheFile)); %#ok<NASGU>
    reloaded = xfemm.femmsession(modelFile, cacheFile);
    reloadCleanup = onCleanup(@() delete(reloaded)); %#ok<NASGU>
    cleanup = onCleanup(@() delete(session)); %#ok<NASGU>

    elementCount = session.mesh();
    assert(elementCount > 0, 'tiled model produced an empty mesh');

    info = session.instancedInfo();
    assert(info.instanceCount == 36, 'tiled model did not create 36 instances');
    assert(info.templateTopologyIdentity ~= 0);
    assert(reloaded.mesh() == elementCount);
    loadedInfo = reloaded.instancedInfo();
    assert(info.templateTopologyIdentity == loadedInfo.templateTopologyIdentity);
    assert(info.materializationCount == 1);

    session.setCircuit('phase', 'current', 1);
    status = session.solve();
    assert(status.success, 'tiled model session solve failed');

    trial = session.result();
    phase = session.getcircuitprops('phase');
    assert(abs(phase(3)) > 1e-12);
    assert(abs(trial.fluxLinkage - phase(3)) < 1e-12);

    % A second solve reuses the materialised topology.
    second = session.solve();
    assert(second.success);
    assert(second.meshGenerationCount == 1 && second.solveCount == 2);
    info = session.instancedInfo();
    assert(info.materializationCount == 1);

    % Use a non-linear version of the same fixture to exercise warm starts.
    nonlinearFile = [tempname, '.json'];
    fileCleanup = onCleanup(@() delete(nonlinearFile)); %#ok<NASGU>
    fid = fopen(nonlinearFile, 'wt');
    assert(fid >= 0);
    text = strrep(fileread(modelFile), '"muY": 1000', ...
        '"muY": 1000, "bh": [[0,0], [0.5,400], [1,900], [1.5,2500]]');
    text = strrep(text, '"count": 36, "closure": "closed"', ...
        '"count": 6, "closure": "periodic"');
    text = strrep(text, '"minAngle": 20', ...
        '"minAngle": 20, "nativeInstanced": true, "nativeWarmStart": true');
    fprintf(fid, '%s', text);
    fclose(fid);
    savedText = fileread(nonlinearFile);

    native = xfemm.femmsession(nonlinearFile, cacheFile);
    nativeCleanup = onCleanup(@() delete(native)); %#ok<NASGU>
    native.setInstanceOverride(1, 1, 0, NaN, 2);
    native.setCircuit('phase', 'current', 10);
    count = native.mesh();
    first = native.solve();
    assert(first.nativeInstanced && ~first.warmStartUsed && first.elementCount == count);
    second = native.solve();
    assert(second.warmStartUsed);
    info = native.instancedInfo();
    assert(info.materializationCount == 0 && info.viewGenerationCount == 1);
    assert(info.nativeOrderingBuildCount == 1);
    assert(~info.postProcessorReady);
    assert(info.templateTopologyIdentity ~= 0 && info.instanceLayoutIdentity ~= 0);
    assert(native.nummeshnodes() == second.nodeCount);
    field = native.getb(0.055, 0.004);
    assert(all(isfinite(field)) && norm(field) > 0);
    circuit = native.getcircuitprops('phase');
    linkage = circuit(3);
    assert(abs(linkage) > 0);
    trial = native.result();
    assert(abs(trial.fluxLinkage - linkage) < 1e-12);
    info = native.instancedInfo();
    assert(info.postProcessorReady && info.materializationCount == 0);
    native.setNativeWarmStart(false);
    coldAgain = native.solve();
    assert(coldAgain.nativeInstanced && ~coldAgain.warmStartUsed);
    native.reject();

    native.setNativeInstanced(false);
    reference = native.solve();
    assert(~reference.nativeInstanced);
    assert(norm(native.getb(0.055, 0.004) - field) < 1e-8 + 1e-5 * norm(field));
    native.setNativeInstanced(true);
    resumed = native.solve();
    assert(resumed.nativeInstanced);
    info = native.instancedInfo();
    assert(info.materializationCount == 1);
    native.accept();
    assert(strcmp(fileread(nonlinearFile), savedText));

    fprintf('femmsession tiled model smoke test passed.\n');
end
