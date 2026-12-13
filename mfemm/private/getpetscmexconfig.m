function config = getpetscmexconfig (mexdir)
% Discover complex PETSc and its MPI dependency for the Linux MEX build.

    config.ObjectDir = fullfile (mexdir, 'obj');
    pcpath = getenv ('PKG_CONFIG_PATH');
    restore = onCleanup (@() setenv ('PKG_CONFIG_PATH', pcpath));
    petscdir = getenv ('PETSC_DIR');
    if ~isempty (petscdir)
        setenv ('PKG_CONFIG_PATH', [fullfile(petscdir, getenv('PETSC_ARCH'), ...
                                            'lib', 'pkgconfig'), pathsep, pcpath]);
    end

    includes = pkgflags ('--cflags-only-I PETSc');
    directories = regexp (includes, '-I([^ ]+)', 'tokens');
    header = '';
    for ind = 1:numel (directories)
        candidate = fullfile (directories{ind}{1}, 'petscconf.h');
        if exist (candidate, 'file') == 2
            header = fileread (candidate);
            break;
        end
    end
    if isempty (regexp (header, '(?m)^#define\s+PETSC_USE_COMPLEX\s+1\s*$', 'once'))
        error ('MFEMM:PETSc', ['Select a complex-scalar PETSc installation using ', ...
                               'PETSC_DIR/PETSC_ARCH or PKG_CONFIG_PATH.']);
    end
    if isempty (regexp (header, '(?m)^#define\s+PETSC_USE_SHARED_LIBRARIES\s+1\s*$', 'once'))
        error ('MFEMM:PETSc', 'Select a shared PETSc build so the MEX gateways can share its state.');
    end

    config.IncludeFlags = includes;
    config.Libraries = pkgflags ('--libs PETSc');
    % Older PETSc releases, including Ubuntu 22.04's 3.15, identify Open MPI
    % through its major version macro.
    openmpi = '(?m)^#define\s+PETSC_HAVE_(OPENMPI\s+1|OMPI_MAJOR_VERSION\s+[0-9]+)\s*$';
    if ~isempty (regexp (header, openmpi, 'once'))
        config.IncludeFlags = [includes, ' ', pkgflags('--cflags-only-I ompi-c')];
        config.Libraries = [config.Libraries, ' ', pkgflags('--libs ompi-c')];
    elseif isempty (regexp (header, '(?m)^#define\s+PETSC_HAVE_MPIUNI\s+1\s*$', 'once'))
        error ('MFEMM:PETSc', 'Select a PETSc build that uses Open MPI or MPIUNI.');
    end
end

function flags = pkgflags (query)
    [status, flags] = system (['PKG_CONFIG_ALLOW_SYSTEM_CFLAGS=1 ', ...
                              'PKG_CONFIG_ALLOW_SYSTEM_LIBS=1 pkg-config ', query]);
    if status ~= 0
        error ('MFEMM:PETSc', ...
               ['pkg-config %s failed. Install complex PETSc and its Open MPI development ', ...
                'dependencies and check the pkg-config search path.'], query);
    end
    flags = strtrim (flags);
end
