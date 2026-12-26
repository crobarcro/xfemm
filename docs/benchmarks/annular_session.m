function records = annular_session (file)
%ANNULAR_SESSION Full-ring displacement sweep on the linear benchmark input.
% Run after mfemm_setup. Coordinates, radii and moment arms are metres.
% Use the fixture preparation in annular-sweep.md. No RNFoundry required.
    s = xfemm.femmsession (file);
    cleanup = onCleanup (@() delete (s)); %#ok<NASGU>
    s.setNativeInstanced (true);
    s.setTemplateOrdering (true);
    s.setNativeWarmStart (true);
    s.makeConformingGap ('ID: 2 - gap', 'Air', 3);
    s.setNativeSolver ('linear');
    s.setCircuit ('1', 'current', 1.25);
    s.setCircuit ('2', 'current', -0.625);
    s.setCircuit ('3', 'current', -0.625);

    % Two magnets and the iron label from each original rotor tile.
    labels = [0.0515321428325218 + 0.013807996056219478i; ...
              0.037724146776302314 + 0.03772414677630231i; ...
              0.0305047489190925 + 0.017611924999999997i];
    points = labels * exp (1i * (0:5) * pi/3);
    g = 0.002;
    offsets = g * [0, 0.45, 0.90, 0.95, 0];
    for k = 1:numel (offsets)
        d = offsets(k);
        dx = real (d);
        dy = imag (d);
        s.setAnnularDisplacement (0.056501, 0.058499, dx, dy, false, true);
        result = s.solve ();
        info = s.instancedInfo ();
        s.clearblock ();
        for p = points(:).' + d
            s.selectblock (real (p), imag (p));
        end
        fx = real (s.blockintegral (18));
        fy = real (s.blockintegral (19));
        moment = real (s.blockintegral (22));
        circuit = s.getcircuitprops ('1');
        records(k) = struct ('dx', dx, 'dy', dy, 'Fx', fx, 'Fy', fy, ...
            'torqueOrigin', moment, 'torqueShaft', moment - dx*fy + dy*fx, ...
            'linkage', real (circuit(3)), 'physicalGap', g-abs(d), ...
            'collar', info.minimumClearanceMetres, 'minAngle', info.minimumAngleDegrees, ...
            'areaRatio', info.minimumAreaRatio, 'seeded', result.warmStartUsed, ...
            'iterations', result.iterations, 'orderings', info.nativeOrderingBuildCount); %#ok<AGROW>
        assert (all (isfinite ([fx, fy, moment, circuit(3)])));
        assert (info.nativeOrderingBuildCount == 1);
        fprintf ('pose %.6g m  Fx %.10g N  Fy %.10g N  shaft %.10g Nm  seed %d  iterations %d\n', ...
                 dx, fx, fy, records(k).torqueShaft, result.warmStartUsed, result.iterations);
    end
    assert (records(4).Fx > 1000);
    assert (abs (records(end).Fx - records(1).Fx) < 1e-4);
    assert (abs (records(end).Fy - records(1).Fy) < 1e-4);
end
