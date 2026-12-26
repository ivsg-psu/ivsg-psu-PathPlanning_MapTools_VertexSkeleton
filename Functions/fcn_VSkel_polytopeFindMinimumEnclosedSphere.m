function [min_cut, boundaryEngagedAtMinCut, ...
    indices_repeated, intersection_points, touchingInfo] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
    sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
    vector_direction_of_unit_cut, figNumPositional, options)
%% fcn_VSkel_polytopeFindMinimumEnclosedSphere
% finds the minimum cut possible before a vertex is eliminated
%
% 2D (N x 2) only. 3D code: set aside in Archive3D/ for a future 3D repo
% (VertexSkeleton W043, D060).
%
% FORMAT:
%
% [min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points, touchingInfo] = ...
%     fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, ...
%     sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, ...
%     vector_direction_of_unit_cut, (ShapeSize=shapeSize), (FigNum=figNum))
%
% The last output, touchingInfo, may be left off: the first four are as
% they were before it was added.
%
% The older positional form (..., vector_direction_of_unit_cut, fig_num)
% still works, for existing callers; it will be removed once no caller
% uses it. Giving the figure number both ways at once is an error.
%
% Old name -> new name of the optional inputs:
%     fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     vertices: a (M+1)-by-2 matrix of xy points with row1 = rowm+1, where
%         M is the number of the individual polytope vertices
%
%     sphereRadii: a cell array of dimension N containing, in each cell, an
%     array of radii. In each cell array, the are Mx1 radii vectors, where
%     M is = N-2 and N is the number of vertices. The radii are ordered so
%     that the first radii cell array corresponds to the first vertex, etc.
%
%     definingBoundaries: a cell array of dimension N containing, in each cell,
%     an array of which edges constrain each radius of each vertex. In each
%     cell array, there are Mx1 defining edges, where M is = N-2 and N is
%     the number of vertices. The defining edges match the radii ordering,
%     e.g. vertex 2's 3rd sphereRadii edge interaction ID will be in cell
%     array 2, in the 3rd row.
%
%     unit_normal_vectors: a cell array of dimension M, where
%     each index 1:M stores a N x 2 array of the unit vectors that point
%     inward as measured from one vertex to the next.
%
%     unit_vertex_projection_vectors: a cell array of M, where each index
%     1:M stores a N x 2 array of the unit vectors that point away from the
%     vertices into the nested shape inside, with M = 1 being the starting
%     unit vectors and N being smaller and smaller for each M value.
%
%     vector_direction_of_unit_cut: a cell array of dimension M, where each
%     index 1:M stores a N x 2 array of the vectors that define the
%     magnitude and diretion of the vertices movement into the nested shape
%     inside, assuming a unit magnitude cut.
%
%     SEVERAL LOOPS: vertices may also be a cell array of closed loops, all
%     of one piece (an outer loop, counter-clockwise, then its holes,
%     clockwise). The other inputs are then cell arrays with one cell per
%     loop, as fcn_VSkel_polytopeFindUnitDirectionVectors and
%     fcn_VSkel_polytopeFindEnclosedSpheres give them for a cell array. The
%     smallest cut is then found over all loops (VertexSkeleton W010).
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     ShapeSize: the size of the whole starting shape (the largest extent of
%     its vertices), which sets the tolerances. Give it when the vertices are
%     a small piece left from a larger shape: rounding goes with the size of
%     the whole shape. Default is [] (the size of the vertices given).
%
%     FigNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. Default is [] (no plot). (Old positional
%     name: fig_num.)
%
% OUTPUTS:
%
%     min_cut: the smallest cut possible among all the edges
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
%     touchingInfo: a K-by-4 matrix, one row per vertex in
%     indices_repeated: [vertexLoop vertexNumber edgeLoop edgeNumber], the
%     loop the vertex belongs to and its number in that loop, and the loop
%     whose edge it lands on and that edge's number in its loop (edge k of
%     a loop runs from its vertex k to vertex k+1). For one loop, the loops
%     are all 1 and the numbers are indices_repeated and
%     boundaryEngagedAtMinCut.
%
%     With SEVERAL LOOPS (a cell array input):
%        min_cut is the smallest cut over all loops;
%        indices_repeated and boundaryEngagedAtMinCut number the vertices
%        and edges of all loops one after the other, loop 1 first, as
%        fcn_VSkel_polytopeFindEnclosedSpheres numbers them: with 4
%        vertices in loop 1, vertex 1 of loop 2 is vertex 5, and edge k
%        starts at vertex k. touchingInfo gives the same as loop numbers
%        and numbers within each loop;
%        intersection_points is a cell array, each loop moved by min_cut.
%     For example, for the 10 x 5 rectangle with a hole from 4 to 6 in x
%     and 1 to 4 in y, min_cut is 0.5, and the hole's corners (vertices 5
%     to 8) land on the bottom wall (edge 1) and the top wall (edge 3):
%        touchingInfo = [2 1 1 1; 2 2 1 3; 2 3 1 3; 2 4 1 1]
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeFindMinimumEnclosedSphere
%
% This function was written on 2025_05_03 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% Revision History:
% 2022_02_13 - S. Brennan
% -- first write of code
% -- pulled the function out of edge shrinking code
% 2025_04_25 by Sean Brennan
% -- added global debugging options
% -- switched input checking to fcn_DebugTools_checkInputsToFunctions
% 2025_05_02 by Sean Brennan
% -- pulled code out of polytopeFindVertexSkeleton to allow stand-alone
% testings
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- the call to fcn_VSkel_plotPolytopeDetails uses its five-input form,
%    % with the ghostline flags in plot_formatting (VertexSkeleton B002,
%    % D009)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes a cell array of loops (an outer loop and its holes) and finds the
%   % smallest cut over all of them; new fifth output touchingInfo gives,
%   % for each vertex that touches, its loop and number and the loop and
%   % edge it lands on. One loop gives what it gave before (VertexSkeleton
%   % W010 part 2)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot keeps its figure, tiled layout
%   % and axes handles and gives them to every plotting call (no more
%   % gca); fcn_geometry_plotCircle still takes the figure number
%   % (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - circles drawn by the new internal fcn_INTERNAL_plotCircle into the given
%   % axes, not GeometryClass's fcn_geometry_plotCircle (VertexSkeleton W040)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - inputs checked by fcn_VSkel_checkInput, not DebugTools; the library
%   % needs no other repo (VertexSkeleton W041, D053)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - 2D only: the 3D code is cut out (whole copies of the file as it was are
%   % in Archive3D/Functions/); 3-column input is refused (VertexSkeleton
%   % W043, D060)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - "the same cut" is 1e-10 of the shape's size, not a fixed 1E5*eps; new
%   % option ShapeSize (VertexSkeleton B037)

% To-DO
% 2025-05-05 - need to remove unused arguments
% - Not run by any test (coverage 2026-12-15, W014): lines 221-223, 290-292, 326, 450 (debug printing and debug figure); left as they are

% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section
% below, which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    sphereRadii
    definingBoundaries
    unit_normal_vectors
    unit_vertex_projection_vectors
    vector_direction_of_unit_cut
    figNumPositional = []  % old positional form, kept for existing callers
    options.ShapeSize = [] % size of the whole starting shape, for the tolerances; [] for the size of the vertices given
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
    if flag_check_inputs && iscell(vertices)
        % Several loops: every other input must have one cell per loop
        Nloops = length(vertices);
        assert(iscell(sphereRadii) && length(sphereRadii)==Nloops, 'sphereRadii must have one cell per loop when vertices is a cell array.');
        assert(iscell(definingBoundaries) && length(definingBoundaries)==Nloops, 'definingBoundaries must have one cell per loop when vertices is a cell array.');
        assert(iscell(unit_normal_vectors) && length(unit_normal_vectors)==Nloops, 'unit_normal_vectors must have one cell per loop when vertices is a cell array.');
        assert(iscell(unit_vertex_projection_vectors) && length(unit_vertex_projection_vectors)==Nloops, 'unit_vertex_projection_vectors must have one cell per loop when vertices is a cell array.');
        assert(iscell(vector_direction_of_unit_cut) && length(vector_direction_of_unit_cut)==Nloops, 'vector_direction_of_unit_cut must have one cell per loop when vertices is a cell array.');
        for ith_loop = 1:Nloops
            fcn_VSkel_checkInput(vertices{ith_loop}, '2column_of_numbers');
        end
    elseif flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the vertices input
        fcn_VSkel_checkInput(...
            vertices, '2column_of_numbers');

        NumUniqueVerticies = length(vertices(:,1));

        % Check the vertices input
        fcn_VSkel_checkInput(...
            vertices, '2column_of_numbers');

        % Check the unit_normal_vectors input
        fcn_VSkel_checkInput(...
            unit_normal_vectors, '2column_of_numbers',NumUniqueVerticies);

        % Check the unit_vertex_projection_vectors input
        fcn_VSkel_checkInput(...
            unit_vertex_projection_vectors, '2column_of_numbers',NumUniqueVerticies);

        % Check the vector_direction_of_unit_cut input
        fcn_VSkel_checkInput(...
            vector_direction_of_unit_cut, '2column_of_numbers',NumUniqueVerticies);

        assert(length(sphereRadii)==NumUniqueVerticies);
        assert(length(definingBoundaries)==NumUniqueVerticies);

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

% Only 2D is coded (the first loop's vertices tell the dimension)
if iscell(vertices)
    columnsOfVertices = size(vertices{1},2);
else
    columnsOfVertices = size(vertices,2);
end
if 2~=columnsOfVertices
    error('VSkel:only2D', '%s works on 2D shapes only (N x 2 vertices). The 3D code is set aside in Archive3D/ for a future 3D repo.', mfilename);
end

% Two vertices touch "at the same cut" if their cuts differ by at most 1e-10
% times the size of the whole starting shape (VertexSkeleton Q037 A, B037;
% this was a fixed 1E5*eps)
shapeSize = options.ShapeSize;
if isempty(shapeSize)
    if iscell(vertices)
        allGivenVertices = vertcat(vertices{:});
    else
        allGivenVertices = vertices;
    end
    shapeSize = max(max(allGivenVertices,[],1) - min(allGivenVertices,[],1));
end
sameCutTolerance = 1E-10*shapeSize;

% Several loops (a cell array): find the smallest cut over all of them
if iscell(vertices)
    [min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points, touchingInfo] = ...
        fcn_INTERNAL_findMinimumOverLoops(vertices, sphereRadii, definingBoundaries, vector_direction_of_unit_cut, sameCutTolerance);

    if flag_do_plot
        fcn_INTERNAL_plotLoops(vertices, unit_normal_vectors, unit_vertex_projection_vectors, intersection_points, figNum);
    end
    if flag_do_debug
        fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
    end
    return
end

NumUniqueVerticies = length(vertices(:,1))-1;

% Initialize variables
minCutsEachVertex   = zeros(NumUniqueVerticies,1);
boundariesEngagedAtMinCut = zeros(NumUniqueVerticies+1,1);
% For each vertex, solve for the radii to all the non-participating
% edges. Non-participating edges are those that are not to either side
% of this vertex.
for ith_vertex = 1:NumUniqueVerticies
    this_vertex_radii = sphereRadii{ith_vertex};
    this_vertex_edges = definingBoundaries{ith_vertex};
    [this_vertex_min_cut, this_vertex_min_cut_index]   = min(this_vertex_radii);
    minCutsEachVertex(ith_vertex,1) = this_vertex_min_cut;
    boundariesEngagedAtMinCut(ith_vertex,1) = this_vertex_edges(this_vertex_min_cut_index,1);
end
boundariesEngagedAtMinCut(NumUniqueVerticies+1,1) = boundariesEngagedAtMinCut(1,1);

% Find the minimum cut
[min_cut, ~] = min(minCutsEachVertex);

% Find repeats that have the same cut distance
indices_repeated = find(minCutsEachVertex<=(min_cut+sameCutTolerance));

% Find intersection points
intersection_points = vertices + vector_direction_of_unit_cut*min_cut;

% Set boundaryEngagedAtMinCut
boundaryEngagedAtMinCut = boundariesEngagedAtMinCut(indices_repeated);

% The same, as loop and vertex numbers (one loop here)
Ntouching = length(indices_repeated);
touchingInfo = [ones(Ntouching,1) indices_repeated ones(Ntouching,1) boundaryEngagedAtMinCut];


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

    % One tile in a flow layout. Every plotting call below is given the
    % layout or axes handle, so nothing can land in another figure, even
    % if MATLAB makes another figure current part way through (it can, in
    % hidden runs). nexttile also makes the tile the figure's current
    % axes, which fcn_VSkel_plotPolytopeDetails plots into.
    layoutHandle = tiledlayout(temp_h,'flow');
    axesHandle = nexttile(layoutHandle);

    % Find size of vertex domain
    max_XY = max(vertices);
    min_XY = min(vertices);
    sizePlot = max(max_XY) - min(min_XY);
    nudge = sizePlot*0.006;

    if flag_rescale_axis
        axis_range_x = max_XY(1,1)-min_XY(1,1);
        axis_range_y = max_XY(1,2)-min_XY(1,2);
        percent_larger = 0.3;
        axis(axesHandle,[min_XY(1,1)-percent_larger*axis_range_x, max_XY(1,1)+percent_larger*axis_range_x,  min_XY(1,2)-percent_larger*axis_range_y, max_XY(1,2)+percent_larger*axis_range_y]);
        goodAxis = axis(axesHandle);
    end


    plot_formatting = struct;
    plot_formatting.edgeGhostLines_flagOn = 1;
    plot_formatting.vertexProjectionGhostLines_flagOn = 1;
    fcn_VSkel_plotPolytopeDetails(...
        vertices,...
        (unit_normal_vectors), ...  % faceVectorsToPlot
        (unit_vertex_projection_vectors), ...  % vertexVectorsToPlot
        (plot_formatting),...  % plot_formatting
        (figNum));  % fig_num

    % Plot the intersection_points
    plot(axesHandle,intersection_points(:,1), intersection_points(:,2),'.','MarkerSize',30);


    % Plot the spheres, and label their centers
    for this_repeat = 1:length(indices_repeated)
        ith_vertex = indices_repeated(this_repeat);
        circleCenter = vertices(ith_vertex,:) + vector_direction_of_unit_cut(ith_vertex,:)*min_cut;
        circleRadius = min_cut;
        circleEdge = boundariesEngagedAtMinCut(ith_vertex,1);

        % Plot the circle center as a large dot, and store the color
        h_fig = plot(axesHandle,circleCenter(1,1),circleCenter(1,2),'.','MarkerSize',20);
        colorUsed = get(h_fig,'Color');

        % Plot the circle boundary in same color
        fcn_INTERNAL_plotCircle(axesHandle, circleCenter, circleRadius, colorUsed);

        text(axesHandle,circleCenter(1,1)+nudge, circleCenter(1,2)+4*nudge*(this_repeat-1),...
            sprintf('%.0dto %.0d',ith_vertex,circleEdge), 'Color',colorUsed);
    end



    % Make axis slightly larger?
    if flag_rescale_axis
        axis(axesHandle,goodAxis);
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

%% fcn_INTERNAL_findMinimumOverLoops
function [min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points, touchingInfo] = ...
    fcn_INTERNAL_findMinimumOverLoops(vertices, sphereRadii, definingBoundaries, vector_direction_of_unit_cut, sameCutTolerance)
% The cell array form: several closed loops of one piece (an outer loop and
% its holes). The vertices of all loops are numbered one after the other
% (loop 1 first), as fcn_VSkel_polytopeFindEnclosedSpheres numbers them, and
% so are the edges: edge k starts at vertex k. The smallest cut is found
% over all vertices of all loops, with the same rule for "the same cut" as
% for one loop, so that the decision is the same in every loop.

Nloops = length(vertices);

% How many vertices each loop has (its rows minus the repeated last one),
% and the number of its first vertex in the numbering of all loops
NverticesEachLoop = cellfun(@(thisLoop) length(thisLoop(:,1))-1, vertices(:));
firstVertexEachLoop = cumsum([1; NverticesEachLoop(1:end-1)]);
NverticesTotal = sum(NverticesEachLoop);

% For each vertex of each loop, the smallest sphere radius and the edge
% that stops it
minCutsEachVertex = inf(NverticesTotal,1);
boundariesEngagedAtMinCut = zeros(NverticesTotal,1);
for ith_loop = 1:Nloops
    for ith_vertex = 1:NverticesEachLoop(ith_loop)
        this_vertex_radii = sphereRadii{ith_loop}{ith_vertex};
        this_vertex_edges = definingBoundaries{ith_loop}{ith_vertex};
        if ~isempty(this_vertex_radii) && ~all(isnan(this_vertex_radii))
            [this_vertex_min_cut, this_vertex_min_cut_index] = min(this_vertex_radii);
            allNumber = firstVertexEachLoop(ith_loop) + ith_vertex - 1;
            minCutsEachVertex(allNumber,1) = this_vertex_min_cut;
            boundariesEngagedAtMinCut(allNumber,1) = this_vertex_edges(this_vertex_min_cut_index,1);
        end
    end
end

% The smallest cut over all loops, and every vertex that reaches it
min_cut = min(minCutsEachVertex);
indices_repeated = find(minCutsEachVertex<=(min_cut+sameCutTolerance));
boundaryEngagedAtMinCut = boundariesEngagedAtMinCut(indices_repeated);

% Where every vertex of every loop is at that cut
intersection_points = cell(size(vertices));
for ith_loop = 1:Nloops
    intersection_points{ith_loop} = vertices{ith_loop} + vector_direction_of_unit_cut{ith_loop}*min_cut;
end

% The same touching vertices, as loop and vertex numbers, with the loop and
% edge number each lands on
loopOfEachNumber = repelem((1:Nloops)', NverticesEachLoop);
loopOfEachNumber = loopOfEachNumber(:); % a column, also for one loop
vertexLoops = loopOfEachNumber(indices_repeated);
edgeLoops   = loopOfEachNumber(boundaryEngagedAtMinCut);
vertexLoops = vertexLoops(:);
edgeLoops   = edgeLoops(:);
touchingInfo = [vertexLoops, indices_repeated - firstVertexEachLoop(vertexLoops) + 1, ...
    edgeLoops, boundaryEngagedAtMinCut - firstVertexEachLoop(edgeLoops) + 1];

end % Ends fcn_INTERNAL_findMinimumOverLoops

%% fcn_INTERNAL_plotLoops
function fcn_INTERNAL_plotLoops(vertices, unit_normal_vectors, unit_vertex_projection_vectors, intersection_points, figNum)
% Plots each loop with its vectors, and where its vertices are at the
% smallest cut (large dots)
figHandle = figure(figNum);
% The figure's current axes (new axes if it has none), given to every
% plotting call below
axesHandle = get(figHandle,'CurrentAxes');
if isempty(axesHandle)
    axesHandle = axes('Parent',figHandle);
end
hold(axesHandle,'on');
plot_formatting = struct;
plot_formatting.edgeGhostLines_flagOn = 1;
plot_formatting.vertexProjectionGhostLines_flagOn = 1;
for ith_loop = 1:length(vertices)
    fcn_VSkel_plotPolytopeDetails(...
        vertices{ith_loop},...
        (unit_normal_vectors{ith_loop}), ...  % faceVectorsToPlot
        (unit_vertex_projection_vectors{ith_loop}), ...  % vertexVectorsToPlot
        (plot_formatting),...  % plot_formatting
        (figNum));  % fig_num
    plot(axesHandle, intersection_points{ith_loop}(:,1), intersection_points{ith_loop}(:,2),'.','MarkerSize',30);
end
end % Ends fcn_INTERNAL_plotLoops

%% fcn_INTERNAL_plotCircle
function fcn_INTERNAL_plotCircle(axesHandle, circleCenter, circleRadius, circleColor)
% Draws one circle's boundary as a line in the given axes and colour.
% Replaces the GeometryClass call fcn_geometry_plotCircle, so this library
% needs no other repo for its plots (VertexSkeleton W040).
angles = linspace(0, 2*pi, 629)';
plot(axesHandle, circleCenter(1,1) + circleRadius*cos(angles), ...
    circleCenter(1,2) + circleRadius*sin(angles), '-', 'Color', circleColor);
end % Ends fcn_INTERNAL_plotCircle
