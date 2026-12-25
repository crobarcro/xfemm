function model = tiledmodel_mfemm (tiles, couplings, overrides)
%TILEDMODEL_MFEMM Build a tiled-magnetic v2 model from planar mfemm tiles.
%
%   model = tiledmodel_mfemm (tiles)
%   model = tiledmodel_mfemm (tiles, couplings, overrides)
%
%   TILES is a cell array of scalar structs. Each has a problem created
%   with newproblem_mfemm, a unique name, a repeat count and a seamBoundary
%   name. Optional fields are airGapBoundary, center ([0 0] metres) and
%   closure ('closed', 'periodic' or 'antiperiodic'). Geometry must use
%   metres. Use planar magnetostatics with common depth and mesh settings.
%   Point properties are unsupported. As in writefemmfile, BlockLabels.MaxArea
%   specifies a mesh diameter in model units. Nonpositive values select
%   automatic sizing. The v2 JSON field is meshDiameter.
%
%   COUPLINGS and OVERRIDES are cell arrays of tiled-magnetic v2 records.
%   Circuit labels are named coil1, coil2, ... in circuit-bearing label
%   order. Other label names are labelN with N the original one-based
%   block label index. The radial machine fixture generator is a complete
%   two-tile example with an air gap and per-slot circuit overrides.
%
%   tile = struct ('problem', p, 'name', 'slot', 'count', 36, ...
%                  'seamBoundary', p.BoundaryProps(1).Name);
%   text = jsonencode (tiledmodel_mfemm ({tile}));
%
%   See also newproblem_mfemm, xfemm.femmsession.

    narginchk (1, 3);
    if nargin < 2, couplings = {}; end
    if nargin < 3, overrides = {}; end
    if ~iscell (tiles) || isempty (tiles) || ~iscell (couplings) || ~iscell (overrides)
        error ('xfemm:TiledInputs', 'Supply a nonempty tile list and cell arrays of records.');
    end

    model.xfemm = struct ('format', 'tiled-magnetic', 'version', 2);
    model.problem = problem_settings (tiles{1}.problem);
    model.pointProps = {};
    model.boundaries = {};
    model.materials = {};
    model.circuits = {};
    model.tiles = cell (1, numel (tiles));
    names = {};
    for k = 1:numel (tiles)
        spec = tiles{k};
        p = spec.problem;
        if ~isequal (problem_settings (p), model.problem)
            error ('xfemm:TileSettings', 'All tiles must share problem settings.');
        end
        if ~ischar (spec.name) || isempty (spec.name) || any (strcmp (names, spec.name))
            error ('xfemm:TileName', 'Each tile must have a unique nonempty name.');
        end
        names{end+1} = spec.name;
        validateattributes (spec.count, {'numeric'}, {'scalar','positive','finite','integer'});
        if ~isfield (spec, 'center'), spec.center = [0 0]; end
        if ~isfield (spec, 'closure'), spec.closure = 'closed'; end
        if ~isfield (spec, 'airGapBoundary'), spec.airGapBoundary = ''; end
        validateattributes (spec.center, {'numeric'}, {'real','finite','numel',2});
        if ~any (strcmp (spec.closure, {'closed','periodic','antiperiodic'}))
            error ('xfemm:TileClosure', 'Unknown sector closure.');
        end
        if isempty (p.BoundaryProps) || ~any (strcmp ({p.BoundaryProps.Name}, spec.seamBoundary))
            error ('xfemm:TileSeam', 'Unknown seam boundary on tile %s.', spec.name);
        end
        if ~isempty (spec.airGapBoundary) && ~any (strcmp ({p.BoundaryProps.Name}, spec.airGapBoundary))
            error ('xfemm:TileAirGap', 'Unknown air gap on tile %s.', spec.name);
        end
        model.boundaries = merge_props (model.boundaries, p.BoundaryProps, @boundary_json);
        model.materials = merge_props (model.materials, p.Materials, @material_json);
        model.circuits = merge_props (model.circuits, p.Circuits, @circuit_json);
        tile = tile_from_problem (p, spec.name, spec.count, spec.seamBoundary, spec.airGapBoundary);
        tile.repeat.center = reshape (spec.center, 1, 2);
        tile.repeat.closure = spec.closure;
        model.tiles{k} = tile;
    end
    model.couplings = couplings;
    model.overrides = overrides;
end

function settings = problem_settings (p)
    info = p.ProbInfo;
    if ~strcmpi (info.ProblemType, 'planar') || ~strcmpi (info.Domain, 'magnetics') ...
            || ~any (strcmpi (info.LengthUnits, {'metres','meters'})) ...
            || ~strncmpi (info.Coords, 'cart', 4) || info.Frequency ~= 0 ...
            || ~isempty (p.PointProps) || ~isempty (info.PrevSolutionFile)
        error ('xfemm:TileProblem', 'Expected a planar static magnetic problem in metres without point properties or a previous solution.');
    end
    settings = struct ('type', 'planar', 'coords', 'cartesian', 'units', 'meters', ...
                       'depth', info.Depth, 'frequency', 0, 'precision', info.Precision, ...
                       'minAngle', info.MinAngle);
    if isfield (info, 'NativeInstanced') && info.NativeInstanced
        settings.nativeInstanced = true;
    end
    if isfield (info, 'NativeWarmStart') && info.NativeWarmStart
        settings.nativeWarmStart = true;
    end
end

function merged = merge_props (merged, props, convert)
    for k = 1:numel (props)
        entry = convert (props(k));
        found = find (cellfun (@(item) strcmp (item.name, entry.name), merged), 1);
        if isempty (found)
            merged{end+1} = entry;
        elseif ~isequaln (merged{found}, entry)
            error ('xfemm:TileConflict', 'Conflicting definitions for %s.', entry.name);
        end
    end
end

function entry = circuit_json (prop)
    entry = struct ('name', prop.Name, 'type', prop.CircType, ...
                    'amps', [prop.TotalAmps_re, prop.TotalAmps_im]);
end

function tile = tile_from_problem (problem, name, count, seamName, gapName)
    tile = struct ();
    tile.name = name;
    geometry = struct ();
    geometry.nodes = nodes_json (problem);
    geometry.segments = segments_json (problem);
    geometry.arcs = arcs_json (problem);
    geometry.labels = labels_json (problem);
    for k = 1:numel (problem.Holes)
        hole = problem.Holes(k);
        geometry.labels{end+1} = struct ('name', sprintf ('hole%d', k), 'hole', true, ...
            'x', hole.Coords(1), 'y', hole.Coords(2), 'group', hole.InGroup);
    end
    tile.geometry = geometry;
    tile.repeat = struct ('kind', 'rotation', 'center', [0, 0], ...
                          'count', count, 'closure', 'closed');
    tile.seamBoundary = seamName;
    if ~isempty (gapName), tile.airGapBoundary = gapName; end
end


function out = nodes_json (problem)
    out = {};
    for k = 1:numel (problem.Nodes)
        node = problem.Nodes(k);
        out{end + 1} = struct ('x', node.Coords(1), 'y', node.Coords(2), ...
                               'group', node.InGroup); %#ok<AGROW>
    end
end


function value = hidden_flag (hidden)
    % Preserve the old generator's zero for visible edges. The JSON
    % reader requires a boolean to recognize a hidden edge.
    value = 0;
    if hidden, value = true; end
end

function out = segments_json (problem)
    out = {};
    for k = 1:numel (problem.Segments)
        segment = problem.Segments(k);
        entry = struct ('n0', segment.n0, 'n1', segment.n1, ...
                        'maxSideLength', segment.MaxSideLength, ...
                        'hidden', hidden_flag (segment.Hidden), 'group', segment.InGroup);
        if isfield (segment, 'BoundaryMarker') && ischar (segment.BoundaryMarker) ...
                && ~isempty (segment.BoundaryMarker)
            entry.boundary = segment.BoundaryMarker;
        end
        out{end + 1} = entry; %#ok<AGROW>
    end
end


function out = arcs_json (problem)
    out = {};
    for k = 1:numel (problem.ArcSegments)
        arc = problem.ArcSegments(k);
        entry = struct ('n0', arc.n0, 'n1', arc.n1, 'arcLength', arc.ArcLength, ...
                        'maxSegDegrees', arc.MaxSegDegrees, ...
                        'hidden', hidden_flag (arc.Hidden), 'group', arc.InGroup);
        if isfield (arc, 'BoundaryMarker') && ischar (arc.BoundaryMarker) ...
                && ~isempty (arc.BoundaryMarker)
            entry.boundary = arc.BoundaryMarker;
        end
        out{end + 1} = entry; %#ok<AGROW>
    end
end


function out = labels_json (problem)
    out = {};
    coilCount = 0;
    for k = 1:numel (problem.BlockLabels)
        label = problem.BlockLabels(k);
        if isfield (label, 'InCircuit') && ischar (label.InCircuit) ...
                && ~isempty (label.InCircuit)
            coilCount = coilCount + 1;
            labelName = sprintf ('coil%d', coilCount);
        else
            labelName = sprintf ('label%d', k);
        end
        validateattributes (label.MaxArea, {'numeric'}, {'scalar','real','finite'});
        entry = struct ('name', labelName, ...
                        'x', label.Coords(1), 'y', label.Coords(2), ...
                        'turns', label.Turns, 'meshDiameter', label.MaxArea, ...
                        'group', label.InGroup);
        if isfield (label, 'BlockType') && ischar (label.BlockType) ...
                && ~isempty (label.BlockType)
            entry.material = label.BlockType;
        end
        if isfield (label, 'InCircuit') && ischar (label.InCircuit) ...
                && ~isempty (label.InCircuit)
            entry.circuit = label.InCircuit;
        end
        if isfield (label, 'MagDir') && ~isempty (label.MagDir) && ~isnan (label.MagDir)
            entry.magDir = label.MagDir;
        end
        if isfield (label, 'MagDirFctn') && ischar (label.MagDirFctn) ...
                && ~isempty (label.MagDirFctn)
            entry.magDirFctn = label.MagDirFctn;
        end
        out{end + 1} = entry; %#ok<AGROW>
    end
end


function entry = material_json (prop)
    entry = struct ('name', prop.Name, 'muX', prop.Mu_x, 'muY', prop.Mu_y, ...
                    'Hc', prop.H_c, 'sigma', prop.Sigma, 'lamD', prop.d_lam, ...
                    'phiH', prop.Phi_h, 'phiHx', prop.Phi_hx, 'phiHy', prop.Phi_hy, ...
                    'lamType', prop.LamType, 'lamFill', prop.LamFill, ...
                    'strands', prop.NStrands, 'wireD', prop.WireD);
    if prop.J_re ~= 0 || prop.J_im ~= 0
        entry.J = [prop.J_re, prop.J_im];
    end
    if ~isempty (prop.BHPoints)
        bh = cell (1, size (prop.BHPoints, 1));
        for r = 1:size (prop.BHPoints, 1)
            bh{r} = prop.BHPoints(r, :);
        end
        entry.bh = bh;
    end
end


function entry = boundary_json (prop)
    entry = struct ('name', prop.Name, 'type', bdrytype (prop.BdryType), ...
                    'format', prop.BdryType, 'A0', prop.A0, 'A1', prop.A1, ...
                    'A2', prop.A2, 'phi', prop.Phi, 'mu', prop.Mu_ssd, ...
                    'sigma', prop.Sigma_ssd, ...
                    'c0', [prop.c0, prop.c0i], 'c1', [prop.c1, prop.c1i], ...
                    'innerAngle', prop.InnerAngle, 'outerAngle', prop.OuterAngle);
end


function name = bdrytype (format)
    switch format
        case 0, name = 'dirichlet';
        case 1, name = 'smallskin';
        case 2, name = 'mixed';
        case 4, name = 'periodic';
        case 5, name = 'antiperiodic';
        case 6, name = 'age';
        case 7, name = 'age-antiperiodic';
        otherwise, error ('xfemm:TileBoundary', 'Unsupported boundary format %d.', format);
    end
end
