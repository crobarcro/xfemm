function Test_tiledmodel_mfemm ()
% Compare helper-authored and hand-authored ring fields with equal excitation.
    started = tic ();
    model = tiled_ring_example ();
    text = jsonencode (model);
    fprintf ('Tiled ring authoring and JSON encoding took %.4g s\n', toc (started));
    assert (model.xfemm.version == 2);
    label = model.tiles{1}.geometry.labels{1};
    assert (strcmp (label.name, 'coil1'));
    assert (~isfield (label, 'maxArea'));
    assert (abs (pi * label.meshDiameter^2 / 4 - 1e-4) < 1e-18);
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
    cleanup = onCleanup (@() delete (filename)); %#ok<NASGU>
    write_model (filename, text);
    expected = solve_ring (fixture);
    actual = solve_ring (filename);
    assert (isequal (actual.x, expected.x) && isequal (actual.y, expected.y));
    assert (norm (expected.A) > 0);
    assert (norm (actual.A - expected.A) <= 1e-8 * norm (expected.A));

    % Use one sector and a diameter small enough to beat automatic sizing.
    model.tiles{1}.repeat.count = 1;
    model.tiles{1}.repeat.closure = 'periodic';
    model.tiles{1}.geometry.labels{1}.meshDiameter = -1;
    automatic = element_count (filename, model);
    d = 1e-4;
    model.tiles{1}.geometry.labels{1}.meshDiameter = d;
    refined = element_count (filename, model);
    assert (refined > automatic);

    model.xfemm.version = 1;
    label = rmfield (label, 'meshDiameter');
    label.maxArea = pi * d^2 / 4;
    model.tiles{1}.geometry.labels{1} = label;
    assert (element_count (filename, model) == refined);
end

function write_model (filename, text)
    fid = fopen (filename, 'w');
    assert (fid >= 0);
    fprintf (fid, '%s', text);
    fclose (fid);
end

function count = element_count (filename, model)
    write_model (filename, jsonencode (model));
    session = xfemm.femmsession (filename);
    cleanup = onCleanup (@() delete (session)); %#ok<NASGU>
    count = session.mesh ();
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
