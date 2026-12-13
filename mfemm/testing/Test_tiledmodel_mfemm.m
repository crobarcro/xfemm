function Test_tiledmodel_mfemm ()
% Compare helper-authored and hand-authored ring fields with equal excitation.
    started = tic ();
    model = tiled_ring_example ();
    text = jsonencode (model);
    fprintf ('Tiled ring authoring and JSON encoding took %.4g s\n', toc (started));
    assert (strcmp (model.tiles{1}.geometry.labels{1}.name, 'coil1'));
    assert (numel (model.tiles{1}.geometry.nodes) == 4);
    bad = struct ('problem', newproblem_mfemm ('axisymmetric'), 'name', 'bad');
    try
        tiledmodel_mfemm ({bad});
        error ('Unexpected axisymmetric tile acceptance');
    catch err
        assert (strcmp (err.identifier, 'xfemm:TileProblem'));
    end
    testDir = fileparts (mfilename ('fullpath'));
    fixture = fullfile (testDir, 'tiled_ring.json');
    filename = [tempname(), '.json'];
    fid = fopen (filename, 'w');
    assert (fid >= 0);
    cleanup = onCleanup (@() delete (filename)); %#ok<NASGU>
    fprintf (fid, '%s', text);
    fclose (fid);
    expected = solve_ring (fixture);
    actual = solve_ring (filename);
    assert (isequal (actual.x, expected.x) && isequal (actual.y, expected.y));
    assert (norm (expected.A) > 0);
    assert (norm (actual.A - expected.A) <= 1e-8 * norm (expected.A));
end

function trial = solve_ring (filename)
    session = xfemm.femmsession (filename);
    cleanup = onCleanup (@() delete (session)); %#ok<NASGU>
    session.setNativeInstanced (true);
    session.setCircuit ('phase', 'current', 1);
    status = session.solve ();
    assert (status.success && status.nativeInstanced);
    trial = session.result ();
end
