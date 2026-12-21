function [status, force, torque, linkage] = native_motion_example ()
%NATIVE_MOTION_EXAMPLE Solve an eccentric, oval machine with a separate slot drive.
%   Run mfemm_setup first. FORCE contains the signed x and y components
%   in newtons, TORQUE is in N m and LINKAGE is in Wb-turn.
    model = fullfile (fileparts (mfilename ('fullpath')), '..', 'testing', 'tiled_motion.json');
    s = xfemm.femmsession (model);
    cleanup = onCleanup (@() delete (s)); %#ok<NASGU>
    s.setNativeInstanced (true);
    s.setTemplateOrdering (true);
    s.setNativeWarmStart (true);
    s.setNativeSolver ('newton', 'panels', 'air');
    s.setCircuit ('field', 'current', 60);
    s.setCircuit ('armature', 'current', 36);
    s.setCircuit ('slot', 'current', 31);
    motion = struct ('rotorRadius', 0.04001, 'fixedRadius', 0.04299, ...
                     'dynamicX', 0.0003, 'staticY', -0.0002, ...
                     'radialAmplitude', 0.00012, 'phaseDegrees', 17);
    s.setEccentricPosition ('band', 13.125, motion);
    status = s.solve ();
    [fx, fy] = s.gapintegral ('band', 1);
    force = [fx, fy];
    torque = s.gapintegral ('band', 0);
    trial = s.result ();
    linkage = trial.fluxLinkage;
end
