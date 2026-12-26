function max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, figNumPositional, options)
%% fcn_VSkel_polytopeFindMaxEdgeCut
% for each edge in a 2D polytope, finds the maximum cut that is possible
% before the edge disappears. This is done by examining when the vertex
% projection vectors on each side of an edge converge to each other.
% Returns Inf values if they do not intersect.
%
% 2D (N x 2) only. 3D code: set aside in Archive3D/ for a future 3D repo
% (VertexSkeleton W043, D060).
%
% FORMAT:
%
% max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (FigNum=figNum))
%
% The older positional form (vertices, unit_normal_vectors,
% unit_vertex_projection_vectors, fig_num) still works, for existing
% callers; it will be removed once no caller uses it. Giving the figure
% number both ways at once is an error.
%
% Old name -> new name of the optional inputs:
%     fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     vertices: a (M+1)-by-2 matrix of xy points with row1 = rowm+1, where
%         M is the number of the individual polytope vertices. The
%         verticies input can also be a cell array of vertex sequences,
%         where each cell array represents a different polytope. If a cell
%         array is given as a vertices input, the outputs are grouped as
%         cell arrays corresponding to the same polytopes. As well, the
%         unit_normal_vectors and unit_vertex_projection_vectors are
%         assumed to be cell arrays also.
%
%     unit_normal_vectors: an (M+1)-by-2 matrix of the unit vectors that
%     point inward as measured from one vertex to the next. The vector is
%     assumed to be attached to the start of the edge given by vertex M.
%
%     unit_vertex_projection_vectors: an (M+1)-by-2 matrix of the unit
%     vectors that project in the direction that each of the M verticies
%     will move. The vector is assumed to be attached to the start of the
%     edge given by vertex M.
%
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. Default is [] (no plot). (Old positional
%      name: fig_num.)
%
% OUTPUTS:
%
%     max_edge_cuts: a (M+1)-by-1 matrix of distances, for each vertex,
%     that can be cut from the boundaries before the vertex intersects
%     another boundary. If there is not any intersection, the distance is
%     infinite.
%
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeFindMaxEdgeCut
%
% This function was written on 2025_05_04 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2025_05_04 - S. Brennan
% -- first write of code
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- the two calls to fcn_VSkel_plotPolytopeDetails use its five-input
%    % form, with the ghostline flags in plot_formatting (VertexSkeleton
%    % B002, D009)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; its plots are drawn by
%   % fcn_VSkel_plotPolytopeDetails, so nothing else changed here
%   % (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the crossing of each edge's two vertex rays is found for all edges at
%   % once, in closed form, with the same test and tolerances as the
%   % PathClass call (fcn_Path_findProjectionHitOntoPath) it replaces, so
%   % this function no longer calls PathClass; the switched-off debug plot
%   % inside the old loop went with it (VertexSkeleton W033)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput, not DebugTools; the library
%   % needs no other repo (VertexSkeleton W041, D053)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only: the 3D code is cut out (whole copies of the file as it was are
%   % in Archive3D/Functions/); 3-column input is refused (VertexSkeleton
%   % W043, D060)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the cut distance is measured along whichever of the two vertex rays is
%   % less parallel to the edge; along a needle tip's ray it was mostly
%   % rounding error (VertexSkeleton B037)

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 156-158, 207-209, 344 (debug printing and debug figure); left as they are

% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section
% below, which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    unit_normal_vectors
    unit_vertex_projection_vectors
    figNumPositional = []  % old positional form, kept for existing callers
    options.FigNum = []    % new Name=Value form: figure to plot into; [] for no plot, -1 for fast mode
end

% Merge the two forms of the figure number: giving it both ways is an
% error; otherwise use the one that was given ([] if neither)
if ~isempty(figNumPositional) &&~isempty(options.FigNum)
    error('The figure number was given both as a positional input (fig_num) and as FigNum=...; give it only one way.');
end
if isempty(options.FigNum)
    figNum = figNumPositional;
else
    figNum = options.FigNum;
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0;
if isequal(figNum,-1)
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_fig_num = 999978; %#ok<NASGU>
else
    debug_fig_num = []; %#ok<NASGU>
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above


        if ~iscell(vertices)
            % Check the vertices input
            fcn_VSkel_checkInput(...
                vertices, '2column_of_numbers');

            NumUniqueVerticies = length(vertices(:,1));

            % Check the unit_normal_vectors input
            fcn_VSkel_checkInput(...
                unit_normal_vectors, '2column_of_numbers',NumUniqueVerticies);

            % Check the vertex_projection_vectors input
            fcn_VSkel_checkInput(...
                unit_vertex_projection_vectors, '2column_of_numbers',NumUniqueVerticies);
        end


    end
end

% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if ~isempty(figNum) && (0==flag_max_speed) % Only create a figure if NOT maximizing speed
    flag_do_plot = 1; % Set flag to do plotting
else
    if flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
        fig = figure;
        figNum = fig.Number;
        flag_do_plot = 1;
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


if iscell(vertices)
    Npolytopes = length(vertices);
    flag_useCells = 1;
else
    Npolytopes = 1;
    vertices = {vertices};
    unit_vertex_projection_vectors = {unit_vertex_projection_vectors};
    unit_normal_vectors = {unit_normal_vectors};
    flag_useCells = 0;
end

% Initialize outputs
max_edge_cuts_allPolys             = cell(Npolytopes, 1);

% Only 2D is coded
dimension_of_points = length(vertices{1}(1,:));
if 2~=dimension_of_points
    error('VSkel:only2D', '%s works on 2D shapes only (N x 2 vertices). The 3D code is set aside in Archive3D/ for a future 3D repo.', mfilename);
end

for ith_polytope = 1:Npolytopes

    thisPolytopeVertices = vertices{ith_polytope};
    NumUniqueVerticies = length(thisPolytopeVertices(:,1))-1;


    % Find start/end vectors for each edge
    edgeStartVectors = unit_vertex_projection_vectors{ith_polytope}(1:NumUniqueVerticies,:);
    edgeEndVectors   = unit_vertex_projection_vectors{ith_polytope}(2:NumUniqueVerticies+1,:);

    % Initialize outputs
    max_edge_cuts_allPolys{ith_polytope} = inf(NumUniqueVerticies+1,1);

    % Calculate the unit vectors for each edge

    % Find size of vertex domain
    max_XY = max(thisPolytopeVertices);
    min_XY = min(thisPolytopeVertices);
    sizePlot = 2*(max(max_XY) - min(min_XY));

    % Use cross product to find all edges that have finite intersection
    % points
    cross_result = cross([edgeStartVectors zeros(NumUniqueVerticies,1)],[edgeEndVectors zeros(NumUniqueVerticies,1)],2);
    flag_edgesHaveIntersections = cross_result(:,3)>0;
    edgesToCheck = find(flag_edgesHaveIntersections);

    % For each edge to check, where does the ray from its start vertex
    % (along that vertex's projection) cross the ray from its end
    % vertex? Both rays are cut to the length sizePlot, and solved all
    % at once (VertexSkeleton W033): with p the start vertex, r its
    % ray, q the end vertex and s its ray, p + t*r = q + u*s gives
    %     t = ((q-p) x s)/(r x s),   u = ((q-p) x r)/(r x s)
    % and the rays cross if 0 <= t <= 1 and 0 <= u <= 1. This is the
    % same test, with the same tolerances, as the PathClass call it
    % replaces (fcn_Path_findProjectionHitOntoPath, search type 0,
    % which uses fcn_Path_findSensorHitOnWall with tolerance eps*1000),
    % so the results are the same; it was called once per edge.
    p = thisPolytopeVertices(edgesToCheck,:);
    q = thisPolytopeVertices(edgesToCheck+1,:);
    r = sizePlot*edgeStartVectors(edgesToCheck,:);
    s = sizePlot*edgeEndVectors(edgesToCheck,:);
    crossTolerance = eps*1000;
    r_cross_s = r(:,1).*s(:,2) - r(:,2).*s(:,1);
    q_minus_p = q - p;
    tValues = (q_minus_p(:,1).*s(:,2) - q_minus_p(:,2).*s(:,1))./r_cross_s;
    uValues = (q_minus_p(:,1).*r(:,2) - q_minus_p(:,2).*r(:,1))./r_cross_s;
    flag_hit = abs(r_cross_s) > crossTolerance ...
        & tValues >= -crossTolerance & tValues <= 1 + crossTolerance ...
        & uValues >= -crossTolerance & uValues <= 1 + crossTolerance;

    % The cut distance of each hit: how far the crossing point is from
    % the edge, along the edge's inward normal (the dot product). Both rays
    % end at the crossing point; the one less parallel to the edge is used,
    % since the dot product with an almost parallel ray (from a needle's tip)
    % is mostly rounding error (VertexSkeleton B037)
    edgeUnitNormals = unit_normal_vectors{ith_polytope}(edgesToCheck,:);
    startRayAlongNormal = sum(edgeUnitNormals.*r,2);
    endRayAlongNormal   = sum(edgeUnitNormals.*s,2);
    cutDistances = tValues.*startRayAlongNormal;
    flag_useEnd = endRayAlongNormal > startRayAlongNormal;
    cutDistances(flag_useEnd) = uValues(flag_useEnd).*endRayAlongNormal(flag_useEnd);
    max_edge_cuts_allPolys{ith_polytope}(edgesToCheck(flag_hit)) = cutDistances(flag_hit);
end % Ends loop through polytopes

% Save results
if 0==flag_useCells
    max_edge_cuts            = max_edge_cuts_allPolys{1};
else
    max_edge_cuts            = max_edge_cuts_allPolys;
end

%% Plot results?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if flag_do_plot

    
    for ith_polytope = 1:Npolytopes
        tempPlotLength = max_edge_cuts_allPolys{ith_polytope};
        tempPlotLength(isinf(max_edge_cuts_allPolys{ith_polytope})) = 0;
        valuesToPlot = unit_normal_vectors{ith_polytope}.*tempPlotLength;

        plot_formatting = struct;
        plot_formatting.edgeGhostLines_flagOn = 1;
        plot_formatting.vertexProjectionGhostLines_flagOn = 1;
        fcn_VSkel_plotPolytopeDetails(...
            vertices{ith_polytope},...
            (valuesToPlot), ...  % faceVectorsToPlot: normals scaled by each edge's max cut
            (unit_vertex_projection_vectors{ith_polytope}), ...  % vertexVectorsToPlot
            (plot_formatting),...  % plot_formatting
            (figNum));  % fig_num


    end % Ends loop through polytopes
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends INTERNAL_fcn_findUnitDirectionVectors



%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§