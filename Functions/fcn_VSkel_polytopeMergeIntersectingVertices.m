function vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    fig_num, ...
    options)

%% fcn_VSkel_polytopeMergeIntersectingVertices
% separates vertices into different polygons based on intersections of
% points during cutting.
%
% FORMAT:
%
% vertexSkeletonStartingPolytopes = ...
%     fcn_VSkel_polytopeMergeIntersectingVertices( ...
%     vertices, ...
%     flag_vertexIsNonConvex,...
%     boundaryEngagedAtMinCut, ...
%     indices_repeated, ...
%     intersection_points, ...
%     (FigNum=figNum));
%
% The older positional form (vertices, flag_vertexIsNonConvex,
% boundaryEngagedAtMinCut, indices_repeated, intersection_points, fig_num)
% still works, for existing callers; it will be removed once no caller
% uses it.
%
% Old input name -> new option name: fig_num -> FigNum
%
% INPUTS:
%
%     vertices: a (M+1)-by-2 matrix of xy points with row1 = rowm+1, where
%         M is the number of the individual polytope vertices
%
%     flag_vertexIsNonConvex: an N x 1 array of flags (true or false) that
%     indicate whether the vertex is not convex (1 = NOT convex)
%
%     boundaryEngagedAtMinCut: a (M+1)-by-2 matrix of the ID of the boundary
%     constraining the radius of each vertex.
%
%     indices_repeated: which vertex indicies have repeated cut depths
%     that match the minimum
%
%     intersection_points: locations of all verticies after the min_cut is
%     applied
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     FigNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. Default is [] (no plot).
%
% OUTPUTS:
%
%     vertexSkeletonStartingPolytopes: a structure defining the vertex
%     starting points for the next vertex level, e.g. the following fields
%     are filled in for each polytope:
%
%     vertexSkeletonStartingPolytopes.polytope(polytope_index).vertices
%     
%     It follows the structure produced to create a vertexSkeleton, a
%     listing of the vertices for each cut distance, using the following
%     structure:
%
%        vertexSkeleton(depth_index).FIELDS
%
%     where depth_index refers to the index of the depth of cut. For
%     example, if the cut_distance is [0; 0.4; 0.7; 1], and the vertex
%     skeleton is requested for a cut distance of 0.2, then 0.2 lies
%     between the first depth (0) and the second depth (0.4). It will
%     correspond to the smallest of these (0), which is at index 1.
%     Therefore, the depth_index for these vertices is 1.
%
%     The subfields are indexed by the polytope_index, which counts the
%     number of active polytopes at this given cut depth:
%
%        vertexSkeleton(depth_index).polytope(polytope_index).SUBFIELDS
% 
%     where subfields are as follows:
%
%        vertexSkeleton(depth_index).polytope(polytope_index).vertices                       = [1 2; 3 4; 5 6; 1 2]; % for 2D, the 1st and last points are same, so this is of size N+1 if there are N unique vertices 
%        vertexSkeleton(depth_index).polytope(polytope_index).vector_direction_of_unit_cut   = [1 2; 3 4; 5 6]       % same number of rows as vertices;
%
%     the following are also generated, but are optional:
%        vertexSkeleton(depth_index).polytope(polytope_index).unit_vertex_projection_vectors = [1 2; 3 4; 5 6];      % same number of rows as vertices; 
%        vertexSkeleton(depth_index).polytope(polytope_index).flag_vertexIsNonConvex         = [0; 0; 0; 0];         % same number of rows as vertices;
%        vertexSkeleton(depth_index).polytope(polytope_index).boundaries{boundary_index}     = [1 2];                % boundaries are defined, row-wise, as sequences of vertex IDs (rows in vertices list). Here, vertex 1 is connected to 2 as boundary 1. In 3D, the number of rows can be large but must start/end on same last point .
%        vertexSkeleton(depth_index).polytope(polytope_index).unit_normal_vector{edge_index} = [1 2];                % normal vector to the boundary, so will be a [1xD] where D is the dimension;
%
% DEPENDENCIES:
%
%     fcn_DebugTools_checkInputsToFunctions
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeMergeIntersectingVertices
%
% This function was written on 2025_05_03 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.0 (2026-11-29)

% Revision History:
% 2025_05_03 - S. Brennan
% -- first write of code
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- the two calls to fcn_VSkel_plotPolytopeDetails use its five-input
%    % form; the label colour field is now vertexLabels_Color, its name in
%    % that function (VertexSkeleton B002, D009)
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- shapes that split in several places at the same cut distance (two
%    % rooms joined by a neck, L, T, plus, comb) work; before, they ended in
%    % "Too many vertices encountered". The boundary is now listed once as
%    % point IDs and cut apart wherever a point is visited twice, in place
%    % of the search through negative-valued vertex numbers (VertexSkeleton
%    % B009)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% - removed two unused lines in the plotting section (a label offset that
%   % nothing used), so the Code Analyzer is clean

% To-DO
% 2025-05-05
% - need to remove unused arguments (flag_vertexIsNonConvex: only its size is
% checked since 2026_12_12; vertices gives the size of the shape)


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    flag_vertexIsNonConvex
    boundaryEngagedAtMinCut
    indices_repeated
    intersection_points
    fig_num = []          % old positional form, kept for existing callers
    options.FigNum = []   % new Name=Value form; figure to plot in, -1 for fast mode
end

% Merge the two forms of the figure number. Giving it both ways is an
% error; otherwise use the one given (an empty one counts as not given).
if isempty(options.FigNum)
    figNum = fig_num;
elseif isempty(fig_num)
    figNum = options.FigNum;
else
    error('The figure number was given twice: give either the positional fig_num or FigNum=..., not both.');
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figure number is given a
% value of -1, which is not a valid figure number.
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

        % Check the vertices input
        fcn_DebugTools_checkInputsToFunctions(...
            vertices, '2or3column_of_numbers');

        NumVertices = length(vertices(:,1));

        % Check the flag_vertexIsNonConvex input
        fcn_DebugTools_checkInputsToFunctions(...
            flag_vertexIsNonConvex*1.00, '1column_of_numbers', NumVertices);

        % Check the boundaryEngagedAtMinCut input
        fcn_DebugTools_checkInputsToFunctions(...
            boundaryEngagedAtMinCut, '1column_of_numbers');

        NumIndicesRepeated = length(boundaryEngagedAtMinCut(:,1));

        % Check the indices_repeated input
        fcn_DebugTools_checkInputsToFunctions(...
            indices_repeated, '1column_of_numbers', NumIndicesRepeated);

        % Check the intersection_points input
        fcn_DebugTools_checkInputsToFunctions(...
            intersection_points, '2or3column_of_numbers',NumVertices);

    end
end

% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if ~isempty(figNum) && (0==flag_max_speed) % Only create a figure if NOT maximizing speed
    flag_do_plot = 1; % Set flag to do plotting
elseif flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
    fig = figure;
    figNum = fig.Number; % the plot at the end draws into figNum
    flag_do_plot = 1;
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

% Is this 2D or 3D?
dimension_of_points = length(intersection_points(1,:));

% Calculate the unit vectors for each edge
if 2==dimension_of_points

    %%%%%%
    % At the cut distance given by intersection_points, the polytope's
    % boundary touches itself: vertices land on other vertices or on edges.
    % The boundary is cut apart at every place where it touches itself. Each
    % loop that results is a polytope of the next depth.
    %
    % Steps:
    % STEP 1) Give every point a number (point ID). A vertex keeps its own
    % number, unless other vertices land on the same location; then all of
    % them get the lowest of their numbers. For example, if vertex 4 lands
    % on 5 and 6 (of 8 vertices), then
    %
    %    mergedVertexIDList = [1 2 3 4 4 4 7 8 1]'
    %
    % STEP 2) List the point IDs met when walking once around the boundary,
    % starting at vertex 1. Where a vertex lands on an edge, its
    % point ID is inserted between the two ends of that edge. If several
    % land on one edge, they are inserted in the order in which they are met
    % along the edge. For example, if vertex 7 (of 11) lands on edge 3, which
    % goes from vertex 3 to vertex 4, the walk is
    %
    %    pointSequence = [1 2 3 7 4 5 6 7 8 9 10 11]'
    %
    % STEP 3) A point ID that appears more than once in the walk is a place
    % where the boundary touches itself. Walk along the sequence; each time
    % a point ID comes back, the points since its first visit form a closed
    % loop, which is taken out as one polytope. In the example, the loops
    % are [4 5 6 7 4] and [1 2 3 7 8 9 10 11 1]. A loop can also be a line
    % segment ([3 4 3], where two parallel edges meet) or one point ([1 1]).

    % Initialize output
    vertexSkeletonStartingPolytopes = struct;

    %%%%%%
    % STEP 1) find which vertices land on the same point
    shapeSize = max(max(vertices,[],1) - min(vertices,[],1));
    mergedVertexIDList = fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations(intersection_points, indices_repeated, shapeSize);

    %%%%%%
    % STEP 2) find the point IDs along the boundary
    pointSequence = fcn_INTERNAL_findPointSequence(intersection_points, indices_repeated, boundaryEngagedAtMinCut, mergedVertexIDList);

    %%%%%
    % STEP 3) cut the boundary apart where it touches itself
    polytopeVertexIndices = fcn_INTERNAL_separatePointSequenceIntoPolytopes(pointSequence);

    % Output final results
    for ith_polytope = 1:length(polytopeVertexIndices)
        vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices = intersection_points(polytopeVertexIndices{ith_polytope},:);
    end

else
    warning('on','backtrace');
    warning('A vector was given that has dimension: %.0d, where 2D was expected. An error will be thrown here.',dimension_of_points);
    error('Function not yet coded for anything other than 2D');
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

    % check whether the figure already has data
    temp_h = figure(figNum);
    flag_rescale_axis = 0;
    if isempty(get(temp_h,'Children'))
        flag_rescale_axis = 1;
    end

    % Find size of vertex domain
    max_XY = max(vertices);
    min_XY = min(vertices);

    if flag_rescale_axis
        axis_range_x = max_XY(1,1)-min_XY(1,1);
        axis_range_y = max_XY(1,2)-min_XY(1,2);
        percent_larger = 0.3;
        axis([min_XY(1,1)-percent_larger*axis_range_x, max_XY(1,1)+percent_larger*axis_range_x,  min_XY(1,2)-percent_larger*axis_range_y, max_XY(1,2)+percent_larger*axis_range_y]);
        goodAxis = axis;
    end


    fcn_VSkel_plotPolytopeDetails(...
        vertices,...
        ([]), ...  % faceVectorsToPlot
        ([]), ...  % vertexVectorsToPlot
        ([]),... % plot_formatting
        (figNum));  % fig_num

    colors = get(gca,'ColorOrder');

    for ith_polytope = 1:length(polytopeVertexIndices)
        % Get the vertices for this polytope
        vertexPoints = vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices;

        % Set the color for this plot
        this_color_index = mod(ith_polytope,length(colors(:,1)))+1;
        plot_formatting.vertices_plot.Color = colors(this_color_index,:);
        plot_formatting.vertices_plot.vertexLabels_Color = colors(this_color_index,:);

        % Call the plotting function
        fcn_VSkel_plotPolytopeDetails(...
            vertexPoints,...
            ([]), ...  % faceVectorsToPlot
            ([]), ...  % vertexVectorsToPlot
            (plot_formatting),... % plot_formatting
            (figNum));  % fig_num

    end


    % Make axis slightly larger?
    if flag_rescale_axis
        axis(goodAxis);
    end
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

%% fcn_INTERNAL_findIndicesInThisIntersection
function indices_in_this_merge = fcn_INTERNAL_findIndicesInThisIntersection(intersection_points, indices_repeated, this_index, shapeSize)
% Given a list of vertices, a list of possible repeats, and this index,
% returns the indices of all vertices that are at the SAME point as this
% index, within a tolerance.

NumUniqueVerticies = length(intersection_points(:,1))-1;
allIndices = (1:NumUniqueVerticies)';
current_point = intersection_points(this_index,:);
distancesSquared = sum((intersection_points(allIndices,:) - current_point).^2,2);

% The vertices known to be touching something at this cut distance
tolerance = 1E-6;
flag_vertices_same = ismember(allIndices,indices_repeated) & (distancesSquared<tolerance);

% A vertex can also land here without being in indices_repeated: next to a
% vertex on a straight wall, a corner's own search finds nothing, because
% the two edges it would touch are parallel. Such a vertex is accepted only
% if it is at this location to within rounding errors.
roundingTolerance = 1E-8*shapeSize;
flag_vertices_same = flag_vertices_same | (distancesSquared<=roundingTolerance^2);

% Find which vertices are intersecting here
indices_in_this_merge = allIndices(flag_vertices_same);

end % Ends fcn_INTERNAL_findIndicesInThisIntersection

%% fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations
function mergedVertexIDList = fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations(intersection_points, indices_repeated, shapeSize)
% STEP 1) Gives every row of intersection_points a point ID: its own row
% number, or, for vertices that land on the same location, the lowest row
% number among them. The last row repeats the first vertex, so it has the
% first vertex's ID.

NumUniqueVerticies = length(intersection_points(:,1))-1;

% Initialize output
mergedVertexIDList = [(1:NumUniqueVerticies)'; 1];

% Keep track of which of the indices_repeated are done
flag_alreadyAnalyzed = false(length(indices_repeated),1);

for ith_repeatTest = 1:length(indices_repeated)
    if ~flag_alreadyAnalyzed(ith_repeatTest)
        this_index = indices_repeated(ith_repeatTest);
        indices_in_this_merge = fcn_INTERNAL_findIndicesInThisIntersection(intersection_points, indices_repeated, this_index, shapeSize);
        mergedVertexIDList(indices_in_this_merge) = min(indices_in_this_merge);
        flag_alreadyAnalyzed(ismember(indices_repeated,indices_in_this_merge)) = true;
    end
end % Ends for loop through repeated indices

% The last row is the first vertex again
mergedVertexIDList(end) = mergedVertexIDList(1);
end % Ends fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations


%% fcn_INTERNAL_findPointSequence
function pointSequence = fcn_INTERNAL_findPointSequence(intersection_points, indices_repeated, boundaryEngagedAtMinCut, mergedVertexIDList)
% STEP 2) Lists the point IDs met when walking once around the boundary. The
% first point is not repeated at the end.

NumUniqueVerticies = length(intersection_points(:,1))-1;

pointSequence = [];
for ith_edge = 1:NumUniqueVerticies
    % The walk first meets the vertex at the start of this edge
    pointSequence = [pointSequence; mergedVertexIDList(ith_edge)]; %#ok<AGROW>

    % Then the vertices that land on this edge, nearest to its start first.
    % Those that land at one of its ends have that end's point ID, so they
    % only repeat it; STEP 3 removes such repeats.
    verticesOnThisEdge = indices_repeated(boundaryEngagedAtMinCut==ith_edge);
    if ~isempty(verticesOnThisEdge)
        edgeVector = intersection_points(ith_edge+1,:) - intersection_points(ith_edge,:);
        distancesAlongEdge = (intersection_points(verticesOnThisEdge,:) - intersection_points(ith_edge,:))*edgeVector';
        [~,walkingOrder] = sort(distancesAlongEdge);
        pointSequence = [pointSequence; mergedVertexIDList(verticesOnThisEdge(walkingOrder))]; %#ok<AGROW>
    end
end

end % Ends fcn_INTERNAL_findPointSequence

%% fcn_INTERNAL_separatePointSequenceIntoPolytopes
function polytopeVertexIndices = fcn_INTERNAL_separatePointSequenceIntoPolytopes(pointSequence)
% STEP 3) Cuts the walk around the boundary apart at each point ID that is
% visited more than once. Each output cell is a closed list of point IDs
% (first one repeated at the end) that starts with its lowest ID.

% Remove points that follow themselves: the edge between them has shrunk to
% nothing. The walk is closed, so the last point is also checked against
% the first.
previousPoints = [pointSequence(end); pointSequence(1:end-1)];
if all(pointSequence==pointSequence(1))
    pointSequence = pointSequence(1); % Everything lands on one point
else
    pointSequence = pointSequence(pointSequence~=previousPoints);
end

% Walk along the points, taking out a loop each time a point comes back
loops = {};
pointsSoFar = [];
for ith_point = 1:length(pointSequence)
    thisPoint = pointSequence(ith_point);
    firstVisit = find(pointsSoFar==thisPoint,1);
    if isempty(firstVisit)
        pointsSoFar = [pointsSoFar; thisPoint]; %#ok<AGROW>
    else
        loops{end+1,1} = pointsSoFar(firstVisit:end); %#ok<AGROW>
        pointsSoFar = pointsSoFar(1:firstVisit);
    end
end
loops{end+1,1} = pointsSoFar; % What is left is the last loop

% Let each loop start at its lowest point ID, and close it
Nloops = length(loops);
polytopeVertexIndices = cell(Nloops,1);
firstTwoPoints = zeros(Nloops,2);
for ith_loop = 1:Nloops
    thisLoop = loops{ith_loop};
    [~,lowestLocation] = min(thisLoop);
    thisLoop = [thisLoop(lowestLocation:end); thisLoop(1:lowestLocation-1)];
    polytopeVertexIndices{ith_loop} = [thisLoop; thisLoop(1)];
    firstTwoPoints(ith_loop,:) = polytopeVertexIndices{ith_loop}(1:2)';
end

% Put the loops in a fixed order: lowest first point first. Between loops
% that start at the same point, the one with the higher second point comes
% first.
[~,loopOrder] = sortrows(firstTwoPoints,[1 -2]);
polytopeVertexIndices = polytopeVertexIndices(loopOrder);

end % Ends fcn_INTERNAL_separatePointSequenceIntoPolytopes
