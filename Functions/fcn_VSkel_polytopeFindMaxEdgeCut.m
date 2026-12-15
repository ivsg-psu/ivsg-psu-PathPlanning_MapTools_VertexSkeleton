function max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, fig_num, options)
%% fcn_VSkel_polytopeFindMaxEdgeCut
% for each edge in a 2D polytope, finds the maximum cut that is possible
% before the edge disappears. This is done by examining when the vertex
% projection vectors on each side of an edge converge to each other.
% Returns Inf values if they do not intersect.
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
%     fig_num -> FigNum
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
%     fcn_DebugTools_checkInputsToFunctions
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

% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 136-138, 187-189, 335 (debug printing and debug figure), 260-265 (debug plot, if 1==0); left as they are

% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section
% below, which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    unit_normal_vectors
    unit_vertex_projection_vectors
    fig_num = []           % old positional form, kept for existing callers
    options.FigNum = []    % new Name=Value form: figure to plot into; [] for no plot, -1 for fast mode
end

% Merge the two forms of the figure number: giving it both ways is an
% error; otherwise use the one that was given ([] if neither)
if ~isempty(fig_num) && ~isempty(options.FigNum)
    error('The figure number was given both as a positional input (fig_num) and as FigNum=...; give it only one way.');
end
if isempty(options.FigNum)
    figNum = fig_num;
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
            fcn_DebugTools_checkInputsToFunctions(...
                vertices, '2or3column_of_numbers');

            NumUniqueVerticies = length(vertices(:,1));

            % Check the unit_normal_vectors input
            fcn_DebugTools_checkInputsToFunctions(...
                unit_normal_vectors, '2or3column_of_numbers',NumUniqueVerticies);

            % Check the vertex_projection_vectors input
            fcn_DebugTools_checkInputsToFunctions(...
                unit_vertex_projection_vectors, '2or3column_of_numbers',NumUniqueVerticies);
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

% Is this 2D or 3D?
dimension_of_points = length(vertices{1}(1,:));

for ith_polytope = 1:Npolytopes

    thisPolytopeVertices = vertices{ith_polytope};
    NumUniqueVerticies = length(thisPolytopeVertices(:,1))-1;


    % Find start/end vectors for each edge
    edgeStartVectors = unit_vertex_projection_vectors{ith_polytope}(1:NumUniqueVerticies,:);
    edgeEndVectors   = unit_vertex_projection_vectors{ith_polytope}(2:NumUniqueVerticies+1,:);

    % Initialize outputs
    max_edge_cuts_allPolys{ith_polytope} = inf(NumUniqueVerticies+1,1);

    % Calculate the unit vectors for each edge
    if 2==dimension_of_points

        % Find size of vertex domain
        max_XY = max(thisPolytopeVertices);
        min_XY = min(thisPolytopeVertices);
        sizePlot = 2*(max(max_XY) - min(min_XY));

        % Use cross product to find all edges that have finite intersection
        % points
        cross_result = cross([edgeStartVectors zeros(NumUniqueVerticies,1)],[edgeEndVectors zeros(NumUniqueVerticies,1)],2);
        flag_edgesHaveIntersections = cross_result(:,3)>0;
        edgesToCheck = find(flag_edgesHaveIntersections);

        for ith_search = 1:length(edgesToCheck)
            thisEdgeID = edgesToCheck(ith_search);
            vertexStart = thisPolytopeVertices(thisEdgeID,:);
            vertexEnd   = thisPolytopeVertices(thisEdgeID+1,:);
            projectionStart = sizePlot*edgeStartVectors(thisEdgeID,:);
            projectionEnd   = sizePlot*edgeEndVectors(thisEdgeID,:);
            edgeUnitNormal = unit_normal_vectors{ith_polytope}(thisEdgeID,:);


            % For debugging
            if 1==0
                fcn_VSkel_plotPolytopeDetails(...
                    [vertexStart; vertexEnd; vertexStart],...
                    ([]), ...  % faceVectorsToPlot
                    ([projectionStart; projectionEnd; projectionStart]), ... % vertexVectorsToPlot
                    ([]),...  % plot_formatting
                    (8888));
            end

            % Call the path library to find intersections
            % FORMAT:
            % [distance, location, path_segment, t, u] = ...
            %     fcn_Path_findProjectionHitOntoPath(path,...
            %     sensor_vector_start,sensor_vector_end,...
            %     (flag_search_type),(fig_num))
            path = [vertexStart; vertexStart+projectionStart];
            [distance, location] = ...
                fcn_Path_findProjectionHitOntoPath(path,...
                vertexEnd,vertexEnd+projectionEnd,...
                (0),([]));
            if ~isnan(distance)
                projectionVector = location - vertexStart;
                % Do the dot product to find the cutDistance
                cutDistance = sum((edgeUnitNormal.*projectionVector),2);
                max_edge_cuts_allPolys{ith_polytope}(thisEdgeID) = cutDistance;
            end
        end
    else
        warning('on','backtrace');
        warning('A vector was given that has dimension: %.0d, where 2D was expected',dimension_of_points);
        error('Function not yet coded for anything other than 2D');
    end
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