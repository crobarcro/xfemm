function [objs, rules, vars] = getlibfemmrules (libfemmpath, vars, petsc)
    sources = getlibfemmsources ();
    if ~isempty (petsc)
        sources(strcmp(sources, 'linsolve/backend_factory.cpp')) = [];
    end
    [objs, rules] = mmake.sources2rules (sources, 'SourceDir', libfemmpath);
    if isempty (petsc)
        return;
    end

    % Only the factory and PETSc implementation depend on the build mode.
    % Keep those objects out of the directories shared with legacy builds.
    vars.MEXLIBS = petsc.Libraries;
    flags = [' ${MEXFLAGS} -DXFEMM_USE_PETSc -DXFEMM_PETSC_MEX ', petsc.IncludeFlags];
    if mfemmdeps.isoctave ()
        command = ['mex -c', flags, ' "${CXXFLAGSKEY}${CXXFLAGS}" "$<" -o "$@"'];
    else
        command = ['mex -c', flags, ' ${COMPILERKEY}="${COMPILER}" ', ...
                   '${OPTIMFLAGSKEY}="${OPTIMFLAGS}" ${CXXFLAGSKEY}="${CXXFLAGS}" ', ...
                   '"$<" -outdir "', petsc.ObjectDir, '"'];
    end
    for name = {'backend_factory', 'PetscLinearSystemBackend'}
        source = fullfile (libfemmpath, 'linsolve', [name{1}, '.cpp']);
        header = fullfile (libfemmpath, 'linsolve', [name{1}, '.h']);
        obj = fullfile (petsc.ObjectDir, [name{1}, '.${OBJ_EXT}']);
        objs{end+1} = obj;
        rules(end+1) = struct ('target', obj, 'deps', {{source, header}}, ...
                               'commands', {{command}});
    end
end
