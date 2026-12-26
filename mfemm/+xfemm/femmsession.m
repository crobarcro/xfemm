classdef femmsession < fpproc
%FEMMSESSION Stateful, in-memory magnetic analysis session.
%   S = FEMMSESSION(FILENAME) loads a magnetic .fem problem and owns its
%   native model, mesher, solver, trial solution, and accepted state. Native
%   pointers never leave session_interface_mex; OBJECTHANDLE is an opaque
%   class handle used only by this wrapper.
%
%   A typical evaluation is:
%       s = xfemm.femmsession('motor.fem');
%       s.setBackend('tangle');
%       s.setCircuit('phase-a', 'current', 10);
%       s.setAGEPosition('airgap', rotorAngle, 0);
%       status = s.solve();
%       s.accept();                 % or s.reject()
%
%   A tiled JSON file can set nativeInstanced and nativeWarmStart in its
%   problem object. A magnetic .fem file can set [NativeInstanced] = 1 and
%   [NativeWarmStart] = 1. Both defaults are false when omitted. For .fem
%   files, use SETROTATIONALINSTANCES to construct the instanced mesh.
%
%   To solve a tiled model using its saved defaults and disable warm starts
%   for this session:
%       s = xfemm.femmsession('motor.json');
%       s.setNativeWarmStart(false);
%       s.setAGEPosition('airgap', rotorAngle, 0);
%       status = s.solve();
%       torque = s.gapintegral('airgap', 0);
%
%   The accepted state can optionally be persisted with SAVESTATE and
%   restored into another session for the same model with LOADSTATE.
%   After SOLVE, the object also provides the FPPROC interface.
%   All magnetic point, contour, block, circuit, mesh, and air-gap analysis
%   methods documented by FPPROC can be called directly on the session. The
%   native compressed path expands post-processing geometry on the first
%   request for it. SOLVE does not write an .ans file.
%
%   FEMMSESSION methods:
%     setBackend       - select 'triangle' or 'tangle' (default) meshing
%     mesh             - create the mesh now and return its element count
%     setCircuit       - set current/voltage/open/coupled circuit constraint
%     setAGEPosition   - set inner and outer AGE angles in degrees
%     setFrequency     - set analysis frequency
%     setTime          - set the evaluation time
%     setRotationalInstances - mesh one tile and repeat it by rotation
%     makeConformingGap - replace a circular coupling by triangular air
%     setAnnularDisplacement - absolute translation across deformable air
%     setCartesianDisplacements - per-instance world displacement fields
%     setEccentricPosition - apply an absolute rotor pose and shape
%     machineOutputs   - read native DC machine scalars without expansion
%     setNativeSolver  - choose a qualified native method and partition
%     setTemplateOrdering - opt into template ordering
%     setNativeInstanced - enable compressed planar instanced solving
%     setNativeWarmStart - reuse the last converged nonlinear native field
%     instancedInfo    - identities, instance count, materialisation count
%     setInstanceOverride - per-instance circuit/turns/magnetisation override
%     solve            - solve and return compact status/statistics
%     result           - explicitly return the complete latest trial data
%     accept           - accept the trial as the next initial state
%     reject           - discard the trial without advancing state
%     saveState        - save the accepted state to a MAT-file
%     loadState        - restore an accepted state from a MAT-file

    properties (Access = private, Hidden = true)
        sessionHandle
    end

    methods
        function this = femmsession(filename, varargin)
            %FEMMSESSION Load FILENAME and create a native analysis session.
            %   A .fem file is loaded as a normal problem; a .json file is a
            %   tiled-magnetic model whose tiles are meshed once and repeated.
            %   S = xfemm.femmsession(JSONFILE, CACHEFILE) creates a missing
            %   template cache or loads it without remeshing. Use a new path
            %   after changing the tile geometry or mesh sizing.
            %   Supply a third argument TRUE to evaluate rotor magnetisation
            %   functions about the moving shaft. Use '' for no cache.
            narginchk(1, 3);
            this@fpproc();
            [~, ~, extension] = fileparts(filename);
            if strcmpi(extension, '.json')
                this.sessionHandle = session_interface_mex('newtiled', filename, varargin{:});
            else
                narginchk(1, 1);
                this.sessionHandle = session_interface_mex('new', filename);
                this.FemmProblem = loadfemmfile(filename);
            end
            this.openfilename = filename;
        end

        function delete(this)
            %DELETE Release every native component owned by the gateway.
            if ~isempty(this.sessionHandle)
                session_interface_mex('delete', this.sessionHandle);
                this.sessionHandle = [];
            end
        end

        function setBackend(this, name)
            %SETBACKEND Select the 'triangle' or 'tangle' meshing backend.
            session_interface_mex('backend', this.sessionHandle, lower(name));
        end

        function count = mesh(this)
            %MESH Create/recreate the session mesh and return element count.
            count = session_interface_mex('mesh', this.sessionHandle);
        end

        function setCircuit(this, name, constraint, value)
            %SETCIRCUIT Set a named circuit constraint for the next solve.
            %   Constraint is 'current', 'voltage', 'open', or 'coupled'. A
            %   real or complex VALUE is required for current and voltage.
            if nargin < 4, value = 0; end
            session_interface_mex('circuit', this.sessionHandle, name, ...
                                   lower(constraint), value);
            this.isdocopen = false;
        end

        function setAGEPosition(this, name, innerAngle, outerAngle)
            %SETAGEPOSITION Set named AGE inner/outer angles, in degrees.
            session_interface_mex('age', this.sessionHandle, name, ...
                                   innerAngle, outerAngle);
            this.isdocopen = false;
        end

        function setFrequency(this, frequency)
            %SETFREQUENCY Set frequency in hertz for subsequent solves.
            session_interface_mex('frequency', this.sessionHandle, frequency);
        end

        function setTime(this, time)
            %SETTIME Set the user-defined time associated with the trial.
            session_interface_mex('time', this.sessionHandle, time);
        end

        function setRotationalInstances(this, centerX, centerY, instanceCount, totalAngle)
            %SETROTATIONALINSTANCES Mesh one tile and repeat it by rotation.
            %   SETROTATIONALINSTANCES(CX, CY, N, ANGLE) meshes the loaded
            %   problem once as a tile and places N instances rotated about
            %   (CX, CY) so that they cover ANGLE degrees (default 360). The
            %   tile's matched periodic boundaries become the welded seams.
            if nargin < 5, totalAngle = 360; end
            session_interface_mex('instance', this.sessionHandle, centerX, ...
                                   centerY, instanceCount, totalAngle);
        end

        function info = instancedInfo(this)
            %INSTANCEDINFO Return instancing identities and counters.
            %   VIEWGENERATIONCOUNT and NATIVEORDERINGBUILDCOUNT report
            %   compressed topology builds. POSTPROCESSORREADY indicates
            %   whether the current trial's post-processing view is open.
            info = session_interface_mex('instanceinfo', this.sessionHandle);
        end

        function setNativeSolver(this, method, partition, rotorAirMaterial)
            %SETNATIVESOLVER Select an experimental solver after enabling native mode.
            %   Methods are ordinary, linear, explicit, implicit, newton,
            %   hybrid and lagged. Optional newton-amd and newton-gram
            %   require CHOLMOD and tiles. The default partition is tiles. Supply
            %   a rotor air material name for panels or global. See
            %   docs/native-session-options.md for the supported combinations.
            if nargin < 3, partition = 'tiles'; end
            if nargin < 4, rotorAirMaterial = ''; end
            session_interface_mex('nativesolver', this.sessionHandle, ...
                                  method, partition, rotorAirMaterial);
            this.isdocopen = false;
        end

        function out = machineOutputs(this, gap, peak, windingForce)
            %MACHINEOUTPUTS Read native DC series circuits without expansion.
            %   Supply a circular gap for full-machine torque and net force.
            %   Peak nonlinear steel B and modelled winding force are optional.
            %   Unrequested quantities are zero. All results use SI units.
            if nargin < 2, gap = ''; end
            if nargin < 3, peak = false; end
            if nargin < 4, windingForce = false; end
            out = session_interface_mex('machineoutputs', this.sessionHandle, ...
                                        gap, peak, windingForce);
        end

        function setNativeStiffnessCache(this, enabled)
            %SETNATIVESTIFFNESSCACHE Cache rotation-invariant element stiffness during native assembly.
            session_interface_mex('nativestiffnesscache', this.sessionHandle, enabled);
        end

        function setNativeVolumeBatching(this, enabled)
            %SETNATIVEVOLUMEBATCHING Group native volume assembly by template and element.
            session_interface_mex('nativevolumebatching', this.sessionHandle, enabled);
        end

        function setNativeMultigrid(this, enabled)
            %SETNATIVEMULTIGRID Request reusable GAMG for native PETSc solves.
            session_interface_mex('nativemultigrid', this.sessionHandle, enabled);
        end

        function setTemplateOrdering(this, enabled)
            %SETTEMPLATEORDERING Choose template ordering before the first native solve.
            session_interface_mex('templateordering', this.sessionHandle, enabled);
        end

        function makeConformingGap(this, gap, air, layers, movingOuter, degrees, limits)
        % Replace a centred full circular coupling by conforming air.
        % Limits specify minimum area ratio, angle (deg) and collar width (m).
            if nargin < 5, movingOuter = false; end
            if nargin < 6, degrees = 0; end
            if nargin < 7, limits = [1e-6, 1e-4, 0]; end
            session_interface_mex('bridge', this.sessionHandle, gap, air, layers, ...
                                  movingOuter, degrees, limits);
            this.isdocopen = false;
        end

        function setAnnularDisplacement(this, inner, outer, dx, dy, movingOuter, seed, degrees)
        % Absolute translation in world axes (metres). Omit degrees to keep
        % the current angle. Set both translations to zero to undo a shift.
            if nargin < 6, movingOuter = false; end
            if nargin < 7, seed = false; end
            if nargin < 8, degrees = []; end
            session_interface_mex('annular', this.sessionHandle, inner, outer, dx, dy, ...
                                  movingOuter, seed, degrees);
            this.isdocopen = false;
        end

        function setCartesianDisplacements(this, rows)
        % Rows give one-based instance then four coefficients for each of
        % dx and dy in the basis [1 x y x*y] in metres. [] resets all fields.
            session_interface_mex('cartesian', this.sessionHandle, rows);
            this.isdocopen = false;
        end

        function setEccentricPosition(this, gap, mechanicalDegrees, motion)
            %SETECCENTRICPOSITION Replace the rotor pose on a full circular band.
            %   MOTION is a scalar struct with rotorRadius and fixedRadius.
            %   Optional staticX/Y are fixed in stator axes and dynamicX/Y
            %   in rotor axes. radialAmplitude, order (default 2) and
            %   phaseDegrees define a radial cosine in the rotor frame.
            %   Lengths are metres. All angles are mechanical degrees.
            %   Failed updates leave the previous trial available.
            session_interface_mex('eccentric', this.sessionHandle, gap, mechanicalDegrees, motion);
            this.isdocopen = false;
        end

        function setNativeInstanced(this, enabled)
            %SETNATIVEINSTANCED Use the compressed solver for planar instanced meshes.
            %   Call before MESH or SOLVE to avoid expanding the solver mesh.
            %   Post-processing and circuit linkage from RESULT open an
            %   expanded in-memory view on demand. This overrides the file
            %   default for the current session.
            session_interface_mex('nativeinstanced', this.sessionHandle, enabled);
        end

        function setNativeWarmStart(this, enabled)
            %SETNATIVEWARMSTART Reuse the last converged field for native nonlinear solves.
            %   Applies to eligible planar problems without an accepted initial
            %   state. This overrides the file default for the current session.
            %   SOLVE reports whether a warm start succeeded.
            session_interface_mex('nativewarmstart', this.sessionHandle, enabled);
        end

        function setInstanceOverride(this, instance, sourceLabel, circuit, ...
                                     magnetisationRotation, currentScale)
            %SETINSTANCEOVERRIDE Set per-instance physics for one block label.
            %   SETINSTANCEOVERRIDE(INSTANCE, SOURCELABEL, CIRCUIT, MAGROT, SCALE)
            %   uses 1-based indices. CIRCUIT 0 leaves circuit membership
            %   unchanged; NaN MAGROT/SCALE leave those quantities unchanged.
            if nargin < 6, currentScale = NaN; end
            if nargin < 5, magnetisationRotation = NaN; end
            if nargin < 4, circuit = 0; end
            session_interface_mex('instanceoverride', this.sessionHandle, ...
                                   instance - 1, sourceLabel - 1, circuit - 1, ...
                                   magnetisationRotation, currentScale);
        end

        function out = solve(this)
            %SOLVE Synchronize, solve, and return compact status information.
            %   The returned struct contains success, solution identity and
            %   time, mesh sizes, and solver execution counters.
            %   NATIVEINSTANCED and WARMSTARTUSED report the path used. Field and
            %   circuit data are deliberately not copied into this result;
            %   request quantities with the inherited FPPROC methods instead.
            this.isdocopen = false;
            out = session_interface_mex('solve', this.sessionHandle);
            this.isdocopen = true;
        end

        function out = result(this)
            %RESULT Explicitly return the complete latest trial data.
            %   This includes nodal A and coordinates and can be large. Prefer
            %   the inherited FPPROC analysis methods for requested quantities.
            out = session_interface_mex('result', this.sessionHandle);
        end

        function accept(this)
            %ACCEPT Make the latest trial the initial state for future solves.
            session_interface_mex('accept', this.sessionHandle);
        end

        function reject(this)
            %REJECT Discard the latest trial and retain the accepted state.
            session_interface_mex('reject', this.sessionHandle);
            this.isdocopen = false;
        end

        function saveState(this, filename)
            %SAVESTATE Persist the current accepted state in a MAT-file.
            state = session_interface_mex('state', this.sessionHandle); %#ok<NASGU>
            if isempty(state), error('MFEMM:session:noState', 'No solution has been accepted.'); end
            save(filename, 'state');
        end

        function loadState(this, filename)
            %LOADSTATE Restore an accepted state previously saved by SAVESTATE.
            saved = load(filename, 'state');
            if ~isfield(saved, 'state')
                error('MFEMM:session:badStateFile', 'File does not contain a session state.');
            end
            session_interface_mex('restore', this.sessionHandle, saved.state);
        end
    end

    methods (Access = protected)
        function varargout = callPostProcessor(this, varargin)
            [varargout{1:nargout}] = session_interface_mex(varargin{1}, ...
                                                            this.sessionHandle, ...
                                                            varargin{2:end});
        end
    end
end
