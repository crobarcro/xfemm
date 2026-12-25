function model = tiled_ring_example ()
%TILED_RING_EXAMPLE Author one 10-degree coil and repeat it around a ring.
%   model = tiled_ring_example ();
%   filename = [tempname(), '.json'];
%   fid = fopen(filename, 'w');
%   fprintf(fid, '%s', jsonencode(model));
%   fclose(fid);
%   session = xfemm.femmsession(filename);
%   session.setCircuit('phase', 'current', 1);
%   session.solve();

    p = newproblem_mfemm ('planar', 'Depth', 0.1, 'MinAngle', 20);
    p.Materials(1).Name = 'steel';
    p.Materials(1).Mu_x = 1000;
    p.Materials(1).Mu_y = 1000;
    p = addcircuit_mfemm (p, 'phase', 'CircType', 0); % shared parallel circuit
    [p, ~, seam] = addboundaryprop_mfemm (p, 'seam', 4);
    [p, ~, outer] = addboundaryprop_mfemm (p, 'outer', 0);
    % The same coordinates as mfemm/testing/tiled_ring.json.
    p = addnodes_mfemm (p, [0.05 0.06 0.049240387650610 0.059088465180732], ...
                           [0 0 0.008682408883347 0.010418890660017]);
    p = addsegments_mfemm (p, [0 2], [1 3], 'BoundaryMarker', seam);
    p = addarcsegments_mfemm (p, 1, 3, 10, 'MaxSegDegrees', 2, 'BoundaryMarker', outer);
    p = addarcsegments_mfemm (p, 2, 0, 10, 'MaxSegDegrees', 2);
    % Match the v1 fixture's area limit of 1e-4 square metres.
    diameter = sqrt (4 * 1e-4 / pi);
    p = addblocklabel_mfemm (p, 0.055, 0.004, 'BlockType', 'steel', ...
                            'InCircuit', 'phase', 'Turns', 1, 'MaxArea', diameter);
    tile = struct ('name', 'slot', 'problem', p, 'count', 36, 'seamBoundary', seam);
    model = tiledmodel_mfemm ({tile});
end
