function Test_mexhsolver
% Exercise the heat-flow MEX gateways with the selected linear solver.

    root = fileparts (fileparts (fileparts (mfilename ('fullpath'))));
    scratch = tempname ();
    mkdir (scratch);
    cleanup = onCleanup (@() rmdir (scratch, 's'));
    base = fullfile (scratch, 'Temp0');
    copyfile (fullfile(root, 'cfemm', 'hsolver', 'test', 'Temp0.feh'), [base, '.feh']);
    fmesher ([base, '.feh']);
    assert (mexhsolver (base, 0, 1) == 0);
    assert (exist ([base, '.anh'], 'file') == 2);
    fprintf ('Heat-flow MEX solve passed.\n');
end
