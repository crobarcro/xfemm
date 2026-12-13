function Test_femmsession_petsc
% Exercise backend switching and clearing gateways in a PETSc-enabled build.

    previous = getenv ('XFEMM_SOLVER_BACKEND');
    cleanup = onCleanup (@() setenv ('XFEMM_SOLVER_BACKEND', previous));

    setenv ('XFEMM_SOLVER_BACKEND', 'legacy');
    Test_femmsession;
    Test_femmsession_instanced;

    setenv ('XFEMM_SOLVER_BACKEND', 'petsc');
    Test_femmsession;
    Test_femmsession_instanced;
    % Neither test has a live analysis session now. PETSc initialization
    % must still keep the owner loaded when the user clears MEX functions.
    assert (mislocked ('session_interface_mex'));
    clear session_interface_mex
    assert (mislocked ('session_interface_mex'));
    Test_femmsession;

    setenv ('XFEMM_SOLVER_BACKEND', 'legacy');
    Test_femmsession;
    fprintf ('femmsession PETSc runtime switching and lifetime test passed.\n');
end
