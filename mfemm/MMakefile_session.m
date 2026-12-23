function [rules,vars] = MMakefile_session (varargin)

    options.DoCrossBuildWin64 = false;
    options.W64CrossBuildMexLibsDir = '';
    options.Verbose = false;
    options.Debug = false;
    options.DebugSymbols = false;
    options.ExtraMEXFLAGS = '';
    options.PetscConfig = [];
    options.UseNewtonCholmod = false;

    options = mmake.parse_pv_pairs (options, varargin);

    if options.Debug
        options.DebugSymbols = true;
    end

    if isunix || mfemmdeps.isoctave
        ismscompiler = false;
    else
        cc = mex.getCompilerConfigurations ('C');
        if strncmpi (cc.Manufacturer, 'Microsoft', 9)
            ismscompiler = true;
        else
            ismscompiler = false;
        end
    end

    thisfilepath = mfemmdeps.getmfilepath (mfilename);

    thisfilepath = strrep (thisfilepath, '\', '/');

    if ispc || options.DoCrossBuildWin64
        trilibraryflag = '-DCPU86';
    else
        trilibraryflag = '-DLINUX';
    end

    %vars.LDFLAGS = '${LDFLAGS} -lstdc++ ''-Wl,--no-undefined''';
    vars.LDFLAGS = '${LDFLAGS} ''-Wl,--no-undefined''';

    % flags that will be passed direct to mex
    vars.MEXFLAGS = ['${MEXFLAGS} -D_GLIBCXX_USE_CXX11_ABI=1 -I"postproc" -I"../cfemm/fpproc" -I"../cfemm/fsolver" -I"../cfemm/fmesher" -I"../cfemm/fmesher/triangle" -I"../cfemm/libfemm" -I"../cfemm/libfemm/liblua" ', trilibraryflag, options.ExtraMEXFLAGS];
    %vars.MEXFLAGS = ['${MEXFLAGS} -I"../cfemm/fsolver" -I"../cfemm/fmesher" -I"../cfemm/fmesher/triangle" -I"../cfemm/libfemm" -I"../cfemm/libfemm/liblua" '];

    if options.Verbose
        vars.MEXFLAGS = [vars.MEXFLAGS, ' -v'];
    end

    if options.DebugSymbols
        vars.MEXFLAGS = [vars.MEXFLAGS, ' -g'];
    end

    if options.Debug
        vars.MEXFLAGS = [vars.MEXFLAGS, ' -DDEBUG '];
    else
        vars.MEXFLAGS = [vars.MEXFLAGS, ' -DNDEBUG '];
    end
    
    if isunix && ~mfemmdeps.isoctave ()
        if options.Debug
            vars.OPTIMFLAGS = '-OO';
            vars.MEXFLAGS = [vars.MEXFLAGS, ' CXXOPTIMFLAGS="-O0" '];
        else
            vars.OPTIMFLAGS = '-O2';
            vars.MEXFLAGS = [vars.MEXFLAGS, ' CXXOPTIMFLAGS="-O2" '];
        end
    end

    if options.Verbose
        vars.MEXFLAGS = [vars.MEXFLAGS, ' -v '];
    end

    vars.CXXFLAGS = '${CXXFLAGS} -std=c++17 ';

    if mfemmdeps.isoctave
        setenv('CXXFLAGS','-std=c++17');
    end

    if ~ismscompiler
        vars.CXXFLAGS = [vars.CXXFLAGS, ' -fpermissive'];
        vars.CFLAGS = '${CFLAGS} -fpermissive';
    end

    cfemmpath = fullfile (thisfilepath, '..', 'cfemm');
    fsolverpath = fullfile (cfemmpath, 'fsolver');
    libfemmpath = fullfile (cfemmpath, 'libfemm');
    libluacomplexpath = fullfile (libfemmpath, 'liblua');
    [tanglesourcepath, writerid] = gettanglesourcedir ();
    vars.MEXFLAGS = [vars.MEXFLAGS, ' -DXFEMM_TANGLE_WRITER_ID=', writerid, ...
                     ' -DTANGLE_AS_LIBRARY -I"', ...
                     strrep(tanglesourcepath, '\', '/'), '"'];

    [libluacomplex_sources, libluacomplex_headers] = getlibluasources ();

    fsolver_sources = { ...
        'AnalysisSession.cpp', ...
        'FSolverAnalysisBackend.cpp', ...
        'fsolver.cpp', ...
        'harmonic2d.cpp', ...
        'harmonicaxi.cpp', ...
        'native_static2d.cpp', ...
        'NativeLocalSchur.cpp', ...
        'NativePartitionChanges.cpp', ...
        'NativeRetainedSystem.cpp', ...
        'static2d.cpp', ...
        'staticaxi.cpp', ...
    };

    [ libluacomplex_objs,  libluacomplex_rules ] = ...
         mmake.sources2rules ( libluacomplex_sources, ...
                               'SourceDir', libluacomplexpath );

    [ libfemm_objs, libfemm_rules, vars ] = ...
         getlibfemmrules (libfemmpath, vars, options.PetscConfig );

    fmesherpath = fullfile (cfemmpath, 'fmesher');
    fmesher_sources = {'BoundaryMatchValidator.cpp', 'fmesher.cpp', 'nosebl.cpp', ...
                       'TangleMeshConverter.cpp', 'TangleMesherBackend.cpp', ...
                       'TiledModelMesher.cpp', ...
                       'TriangleMesher.cpp', 'TriangleMesherBackend.cpp', 'writepoly.cpp'};
    [ fmesher_objs, fmesher_rules ] = mmake.sources2rules (fmesher_sources, 'SourceDir', fmesherpath);
    [ triangle_objs, triangle_rules ] = mmake.sources2rules ({'triangle.c'}, ...
                                      'SourceDir', fullfile(fmesherpath, 'triangle'));
    [ tangle_objs, tangle_rules ] = mmake.sources2rules ({'tangle.cpp', 'float256.cpp'}, ...
                                  'SourceDir', tanglesourcepath);

    % Compile the three feature-dependent sources with the gateway. This
    % keeps CHOLMOD objects out of the cache shared with ordinary gateways.
    direct_sources = {};
    if options.UseNewtonCholmod
        inc = getenv ('CHOLMOD_INCLUDE_DIR');
        if isempty (inc), inc = '/usr/include/suitesparse'; end
        lib = getenv ('CHOLMOD_LIBRARY_DIR');
        vars.MEXFLAGS = [vars.MEXFLAGS, ' -DXFEMM_ENABLE_NEWTON_CHOLMOD -I"', inc, '"'];
        if ~isfield (vars, 'MEXLIBS'), vars.MEXLIBS = ''; end
        if ~isempty (lib), vars.MEXLIBS = [vars.MEXLIBS, ' -L"', lib, '"']; end
        vars.MEXLIBS = [vars.MEXLIBS, ' -lcholmod'];
        direct = {'FSolverAnalysisBackend.cpp', 'NativeLocalSchur.cpp', 'NativeRetainedSystem.cpp'};
        fsolver_sources(ismember (fsolver_sources, direct)) = [];
        direct_sources = fullfile (fsolverpath, direct);
    end

    [ fsolver_objs, fsolver_rules ] = ...
         mmake.sources2rules ( fsolver_sources, ...
                               'SourceDir', fsolverpath );

    fpprocpath = fullfile (cfemmpath, 'fpproc');
    fpproc_sources = { ...
        'fpproc.cpp', ...
        'makemask.cpp', ...
        'CMPointVals.cpp', ...
        'CPostProcMElement.cpp', ...
        'MagneticSolutionSnapshot.cpp', ...
        'InMemorySolution.cpp', ...
        'NativeMachineOutputs.cpp', ...
    };
    [ fpproc_objs, fpproc_rules ] = ...
         mmake.sources2rules ( fpproc_sources, ...
                               'SourceDir', fpprocpath );

    vars.OBJS = [ libluacomplex_objs, ...
                  libfemm_objs, ...
                  fsolver_objs, direct_sources, ...
                  fpproc_objs, ...
                  fmesher_objs, ...
                  triangle_objs, ...
                  tangle_objs, ...
                  {'postproc/fpproc_interface.${OBJ_EXT}', ...
                   'session_interface_mex.cpp'}, ...
                ];


    if options.DoCrossBuildWin64

        vars = mfemmdeps.mmake_check_cross (options.W64CrossBuildMexLibsDir, vars);

    end

    [rules, vars] = mfemmdeps.mmake_rule_1 ( 'session_interface_mex', vars, ...
                                             'DoCrossBuildWin64', options.DoCrossBuildWin64 );
    rules(1).deps = vars.OBJS;


    rules = [ rules, fsolver_rules, fpproc_rules, fmesher_rules, triangle_rules, ...
              tangle_rules, libfemm_rules, libluacomplex_rules ];

    rules(end+1).target = 'postproc/fpproc_interface.${OBJ_EXT}';
    rules(end).deps = 'postproc/fpproc_interface.h';

    rules(end+1).target = 'tidy';
    rules(end).commands = { 'try; delete(''../cfemm/libfemm/liblua/*.${OBJ_EXT}''); catch; end;', ...
                            'try; delete(''../cfemm/libfemm/*.${OBJ_EXT}''); catch; end;', ...
                            'try; delete(''../cfemm/fsolver/*.${OBJ_EXT}''); catch; end;', ...
                            'try; delete(''../cfemm/fpproc/*.${OBJ_EXT}''); catch; end;', ...
                            'try; delete(''../cfemm/fmesher/*.${OBJ_EXT}''); catch; end;', ...
                            'try; delete(''../cfemm/fmesher/triangle/*.${OBJ_EXT}''); catch; end;', ...
                            ['try; delete(''', tanglesourcepath, '/*.${OBJ_EXT}''); catch; end;'], ...
                            'try; delete(''*.${OBJ_EXT}''); catch; end;' };
    tidyruleind = numel (rules);

    rules(end+1).target = 'clean';
    rules(end).commands = [ rules(tidyruleind).commands, ...
                            {'try; delete(''*.${MEX_EXT}''); catch; end;'} ];
                        
    if options.Verbose
        fprintf ('In %s, vars contents:\n', mfilename ());
        disp (vars);
        fprintf ('In %s, rules(1) command:\n', mfilename ());
        disp (rules(1).commands);
    end
    
end
