function vertexSkeletonStartingPolytopes = ...
    fcn_VSkel_polytopeMergeIntersectingVertices( ...
    vertices, ...
    flag_vertexIsNonConvex,...
    boundaryEngagedAtMinCut, ...
    indices_repeated, ...
    intersection_points, ...
    figNumPositional, ...
    options)

%% fcn_VSkel_polytopeMergeIntersectingVertices
% separates vertices into different polygons based on intersections of
% points during cutting.
%
% 2D (N x 2) only. 3D code: set aside in Archive3D/ for a future 3D repo
% (VertexSkeleton W043, D060).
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
%     (ShapeSize=shapeSize), (CutVectors=cutVectors), (FigNum=figNum));
%
% The older positional form (vertices, flag_vertexIsNonConvex,
% boundaryEngagedAtMinCut, indices_repeated, intersection_points, fig_num)
% still works, for existing callers; it will be removed once no caller
% uses it.
%
% Old input name -> new option name: fig_num (positional; figNumPositional inside the code) -> FigNum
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
%     SEVERAL LOOPS (VertexSkeleton W010): vertices may also be a cell
%     array of the closed loops of one piece, its outer loop
%     (counter-clockwise) first, then its holes (clockwise).
%     flag_vertexIsNonConvex and intersection_points are then cell arrays
%     with one cell per loop, and indices_repeated and
%     boundaryEngagedAtMinCut number the vertices and edges of all loops
%     one after the other, loop 1 first (edge k starts at vertex k), as
%     fcn_VSkel_polytopeFindMinimumEnclosedSphere gives them for a cell
%     array.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%     ShapeSize: the size of the whole starting shape (the largest extent of
%     its vertices), which sets the tolerances. Give it when the vertices are
%     a small piece left from a larger shape: rounding goes with the size of
%     the whole shape. Default is [] (the size of the vertices given).
%
%     CutVectors: how far each vertex moves for a cut of 1, as given by
%     fcn_VSkel_polytopeFindUnitDirectionVectors (one row per row of
%     vertices; a cell array for several loops). The place of a very fast
%     vertex is known less exactly, so its tolerance is larger. Default is
%     [] (no vertex is fast).
%
%     FigNum: a figure number to plot results. If set to -1, skips any
%     input checking or debugging, no figures will be generated, and sets
%     up code to maximize speed. Default is [] (no plot).
%
% OUTPUTS:
%
%     vertexSkeletonStartingPolytopes: a structure with one entry per
%     piece (separate region) of the shape after the cut, the start of the
%     next depth of the skeleton:
%
%        vertexSkeletonStartingPolytopes.polytope(polytope_index).vertices
%
%     For ONE LOOP given as a matrix, each vertices field is one closed
%     loop: an (N+1)-by-2 matrix whose last row repeats the first. Where
%     the boundary touched itself, it is cut apart, so one loop can become
%     several. A loop can also be a line segment [a; b; a] (where two
%     parallel walls met) or a point [a; a].
%
%     For SEVERAL LOOPS given as a cell array, each vertices field is a
%     cell array of closed loops: the piece's outer loop
%     (counter-clockwise) first, then its holes (clockwise), if any. A hole
%     whose corner lands on the outer loop (or on another hole) is joined
%     to it, so that piece has one hole fewer. A line segment or a point
%     is a piece of its own, a cell array with one loop. For example, the
%     10 x 5 rectangle with a hole from 4 to 6 in x and 1 to 4 in y, cut by
%     0.5, gives four pieces: the 3 x 4 rectangles left and right of the
%     hole, and the two line segments where the hole's bottom and top walls
%     met the outer walls.
%
%     (The skeleton itself, vertexSkeleton, is made from these pieces by
%     fcn_VSkel_polytopeFindVertexSkeleton, which gives each piece as
%     Vertices, Faces and vector_direction_of_unit_cut.)
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeMergeIntersectingVertices
%
% This function was written on 2025_05_03 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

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
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes the loops of a piece with holes (a cell array): a hole whose
%   % corner lands on another loop is joined to it by splicing the two
%   % walks, the point touched getting two point IDs; then the B009 steps
%   % run as before, and the loops that result are sorted into outer loops
%   % and holes, each hole with the outer loop around it (VertexSkeleton
%   % W010 part 2). One loop (a matrix) gives what it gave before
% - the OUTPUTS in the header describe what the function returns now (the
%   % old text described the whole skeleton's fields)
% - two vertices are at the same place when closer than 1e-10 times the
%   % shape's size, for all vertices; this was a fixed 1E-3 for vertices
%   % known to touch, and 1E-8 times the size for others (VertexSkeleton
%   % Q037 A, D021, B022)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1: the plot keeps its axes handle and gives
%   % it to the axis and colour-order calls (no more gca); the loops are
%   % drawn by fcn_VSkel_plotPolytopeDetails into the same axes
%   % (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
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
% - what touches is found from where the points are, not only from the
%   % vertices the search flagged; tolerances use the size of the whole
%   % starting shape, not of the piece, and are larger for a very fast
%   % vertex; new options ShapeSize and CutVectors (VertexSkeleton B037)
% - a hole very close to a wall is matched to its outer loop (it stopped with
%   % VSkel:holeWithoutOuter) (VertexSkeleton B037)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - faster on large shapes, with the same results: only the vertices near an
%   % edge are measured against it, and the walk around the boundary no longer
%   % searches or grows a list at every point (VertexSkeleton W054, Q206 B)
% - three or more loops that meet at one event are joined correctly: rooms
%   % with pillars that met each other before the outer walls stopped with
%   % VSkel:noNextEvent or VSkel:holeWithoutOuter. The loops are now built
%   % from the walls (new fcn_INTERNAL_traceLoops), not joined two at a time
%   % (VertexSkeleton B043)
% - a hole that has just joined the outline is not cut off again by an event
%   % that follows at almost the same cut (VertexSkeleton B039)
% - corners that meet in a cluster go to one place (new
%   % fcn_INTERNAL_gatherClusters): almost symmetric shapes could lose a
%   % corner with no message. A strip narrower than its corners are known,
%   % that comes out inside out, is a line segment (new
%   % fcn_INTERNAL_stripAsSegment) (VertexSkeleton B039)
% - more almost symmetric shapes (plus shapes, rooms with needle-like holes)
%   % no longer stop, lose area or give a flat cut that is too large
%   % (VertexSkeleton B045): a needle's tip is not put on a wall it has not
%   % reached; it does not tie two slower corners together; corners that are
%   % moved to one place cannot pass through a thin spike; walls that meet at a
%   % point are paired one to one; and a piece narrower than 1e-8 of the shape
%   % is given as the line segments it has shrunk to (new
%   % fcn_INTERNAL_flattenThinPieces)

% To-DO
% 2025-05-05
% - need to remove unused arguments (flag_vertexIsNonConvex: only its size is
% checked since 2026_12_12; vertices gives the size of the shape)
% - Not run by any test (coverage 2026-12-15, W014): lines 217-219, 286-288, 491 (debug printing and debug figure), 778 (safety error that should not happen), 797 (a loop of a piece with holes merged to one point; no test shape reaches it); left as they are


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
    figNumPositional = [] % old positional form, kept for existing callers
    options.ShapeSize = []  % size of the whole starting shape, for the tolerances; [] for the size of the vertices given
    options.CutVectors = [] % how far each vertex moves for a cut of 1; [] if no vertex is very fast
    options.FigNum = []   % new Name=Value form; figure to plot in, -1 for fast mode
end

% Merge the two forms of the figure number. Giving it both ways is an
% error; otherwise use the one given (an empty one counts as not given).
if isempty(options.FigNum)
    figNum = figNumPositional;
elseif isempty(figNumPositional)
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
    if flag_check_inputs && iscell(vertices)
        % Several loops of one piece: the loops, their flags and where they
        % are at the cut are given one cell per loop; the touching vertices
        % and the edges they land on are numbered over all loops
        Nloops = length(vertices);
        assert(iscell(flag_vertexIsNonConvex) && length(flag_vertexIsNonConvex)==Nloops, 'flag_vertexIsNonConvex must have one cell per loop when vertices is a cell array.');
        assert(iscell(intersection_points) && length(intersection_points)==Nloops, 'intersection_points must have one cell per loop when vertices is a cell array.');
        for ith_loop = 1:Nloops
            fcn_VSkel_checkInput(vertices{ith_loop}, '2column_of_numbers');
            fcn_VSkel_checkInput(intersection_points{ith_loop}, '2column_of_numbers', length(vertices{ith_loop}(:,1)));
        end
        fcn_VSkel_checkInput(boundaryEngagedAtMinCut, '1column_of_numbers');
        fcn_VSkel_checkInput(indices_repeated, '1column_of_numbers', length(boundaryEngagedAtMinCut(:,1)));
    elseif flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the vertices input
        fcn_VSkel_checkInput(...
            vertices, '2column_of_numbers');

        NumVertices = length(vertices(:,1));

        % Check the flag_vertexIsNonConvex input
        fcn_VSkel_checkInput(...
            flag_vertexIsNonConvex*1.00, '1column_of_numbers', NumVertices);

        % Check the boundaryEngagedAtMinCut input
        fcn_VSkel_checkInput(...
            boundaryEngagedAtMinCut, '1column_of_numbers');

        NumIndicesRepeated = length(boundaryEngagedAtMinCut(:,1));

        % Check the indices_repeated input
        fcn_VSkel_checkInput(...
            indices_repeated, '1column_of_numbers', NumIndicesRepeated);

        % Check the intersection_points input
        fcn_VSkel_checkInput(...
            intersection_points, '2column_of_numbers',NumVertices);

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

% Only 2D is coded
if iscell(intersection_points)
    dimension_of_points = length(intersection_points{1}(1,:));
else
    dimension_of_points = length(intersection_points(1,:));
end
if 2~=dimension_of_points
    error('VSkel:only2D', '%s works on 2D shapes only (N x 2 vertices). The 3D code is set aside in Archive3D/ for a future 3D repo.', mfilename);
end

% Calculate the unit vectors for each edge
if iscell(vertices)

    %%%%%%
    % SEVERAL LOOPS of one piece (an outer loop and its holes). The same
    % steps as for one loop, below, done over all loops at once, but STEP 3 is
    % done differently:
    %
    % STEP 2b and 3) JOIN the loops that touch, and cut apart a loop that
    % touches itself, both at once: take out the walls that lie on top of
    % each other (a strip with no width left), then follow the other walls
    % from point to point. Where several walls leave a point, the next one
    % is the other side of the same patch of the shape. Any number of loops
    % may touch at any number of points (fcn_INTERNAL_traceLoops,
    % VertexSkeleton B043).
    %
    % Afterwards each loop is sorted by its direction: counter-clockwise
    % loops (positive area) are outer loops, clockwise ones (negative area)
    % are holes, and each hole goes with the outer loop it lies inside.
    % Loops with no area (line segments, points) are pieces of their own.
    shapeSize = options.ShapeSize;
    if isempty(shapeSize)
        shapeSize = max(max(vertcat(vertices{:}),[],1) - min(vertcat(vertices{:}),[],1));
    end
    cutVectors = [];
    if ~isempty(options.CutVectors)
        cutVectorsEachLoop = cellfun(@(theseCuts) theseCuts(1:end-1,:), options.CutVectors(:), 'UniformOutput', false);
        cutVectors = vertcat(cutVectorsEachLoop{:});
    end
    piecesOfLoops = fcn_INTERNAL_mergeSeveralLoops(intersection_points, indices_repeated, boundaryEngagedAtMinCut, shapeSize, cutVectors);

    % Output final results: each piece is a cell array of closed loops
    vertexSkeletonStartingPolytopes = struct;
    for ith_polytope = 1:length(piecesOfLoops)
        vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices = piecesOfLoops{ith_polytope};
    end

else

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
    shapeSize = options.ShapeSize;
    if isempty(shapeSize)
        shapeSize = max(max(vertices,[],1) - min(vertices,[],1));
    end
    NumUniqueVerticies = length(intersection_points(:,1))-1;
    cutVectors = [];
    if ~isempty(options.CutVectors)
        cutVectors = options.CutVectors(1:NumUniqueVerticies,:);
    end
    placeTolerances = fcn_INTERNAL_findPlaceTolerances(shapeSize, cutVectors, NumUniqueVerticies);
    pointsAsGiven = intersection_points;
    touchingAsGiven = {indices_repeated, boundaryEngagedAtMinCut};
    [indices_repeated, boundaryEngagedAtMinCut] = fcn_INTERNAL_findTouchingVertices(intersection_points(1:end-1,:), ...
        [2:NumUniqueVerticies 1]', indices_repeated, boundaryEngagedAtMinCut, placeTolerances);
    [gatheredPoints, flagMoved, placeTolerances] = fcn_INTERNAL_gatherClusters(intersection_points(1:end-1,:), indices_repeated, placeTolerances);
    if flagMoved
        intersection_points = gatheredPoints([1:end 1],:);
        [indices_repeated, boundaryEngagedAtMinCut] = fcn_INTERNAL_findTouchingVertices(gatheredPoints, ...
            [2:NumUniqueVerticies 1]', indices_repeated, boundaryEngagedAtMinCut, placeTolerances);
    end
    [mergedVertexIDList, intersection_points] = fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations(intersection_points, indices_repeated, placeTolerances);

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

    % A single loop is an outer loop, so every part of it is one too. If one
    % comes out clockwise, a hole that had just joined the outline was cut
    % off again: its joint, two corners at one place, was taken for a new
    % touch by an event that followed at almost the same cut. The walls then
    % tell how the parts belong together (VertexSkeleton B039)
    signedAreas = arrayfun(@(thisPart) 0.5*sum(thisPart.vertices(1:end-1,1).*thisPart.vertices(2:end,2) - thisPart.vertices(2:end,1).*thisPart.vertices(1:end-1,2)), ...
        vertexSkeletonStartingPolytopes.polytope);
    for ith_polytope = reshape(find(signedAreas < 0),1,[])
        % A strip narrower than its corners are known can come out inside
        % out: it has no width left, and is a line segment
        [thisSegment, flagIsStrip] = fcn_INTERNAL_stripAsSegment(vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices, shapeSize);
        if flagIsStrip
            vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices = thisSegment;
            signedAreas(ith_polytope) = 0;
        end
    end
    if any(signedAreas < -1E-12*shapeSize^2)
        piecesOfLoops = fcn_INTERNAL_mergeSeveralLoops({pointsAsGiven}, touchingAsGiven{:}, shapeSize, cutVectors);
        vertexSkeletonStartingPolytopes = struct;
        for ith_polytope = 1:length(piecesOfLoops)
            thisPiece = piecesOfLoops{ith_polytope};
            if isscalar(thisPiece)
                thisPiece = thisPiece{1}; % one loop: a matrix
            end
            vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices = thisPiece;
        end
    end

end

% A piece about as narrow as its corners are known has no width left: its
% walls may already cross, and its next events are lost in rounding. It is
% given as the line segments (or the point) it has shrunk to (VertexSkeleton
% B045)
vertexSkeletonStartingPolytopes = fcn_INTERNAL_flattenThinPieces(vertexSkeletonStartingPolytopes, shapeSize, iscell(vertices));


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

    % The axes to plot into: the figure's current axes, or new axes if it
    % has none (found after the check above). Every plotting call below
    % is given this axes handle, so nothing can land in another figure,
    % even if MATLAB makes another figure current part way through (it
    % can, in hidden runs)
    axesHandle = get(temp_h,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes('Parent',temp_h);
    end

    % The loops given (one, or several), for plotting
    if iscell(vertices)
        loopsGiven = vertices;
    else
        loopsGiven = {vertices};
    end

    % Find size of vertex domain
    max_XY = max(vertcat(loopsGiven{:}));
    min_XY = min(vertcat(loopsGiven{:}));

    if flag_rescale_axis
        axis_range_x = max_XY(1,1)-min_XY(1,1);
        axis_range_y = max_XY(1,2)-min_XY(1,2);
        percent_larger = 0.3;
        axis(axesHandle,[min_XY(1,1)-percent_larger*axis_range_x, max_XY(1,1)+percent_larger*axis_range_x,  min_XY(1,2)-percent_larger*axis_range_y, max_XY(1,2)+percent_larger*axis_range_y]);
        goodAxis = axis(axesHandle);
    end

    for ith_loop = 1:length(loopsGiven)
        fcn_VSkel_plotPolytopeDetails(...
            loopsGiven{ith_loop},...
            ([]), ...  % faceVectorsToPlot
            ([]), ...  % vertexVectorsToPlot
            ([]),... % plot_formatting
            (figNum));  % fig_num
    end

    colors = get(axesHandle,'ColorOrder');

    for ith_polytope = 1:length(vertexSkeletonStartingPolytopes.polytope)
        % Get the vertices for this polytope: one loop, or the loops of a
        % piece with holes
        vertexPoints = vertexSkeletonStartingPolytopes.polytope(ith_polytope).vertices;
        if ~iscell(vertexPoints)
            vertexPoints = {vertexPoints};
        end

        % Set the color for this plot
        this_color_index = mod(ith_polytope,length(colors(:,1)))+1;
        plot_formatting.vertices_plot.Color = colors(this_color_index,:);
        plot_formatting.vertices_plot.vertexLabels_Color = colors(this_color_index,:);

        % Call the plotting function, once per loop
        for ith_loop = 1:length(vertexPoints)
            fcn_VSkel_plotPolytopeDetails(...
                vertexPoints{ith_loop},...
                ([]), ...  % faceVectorsToPlot
                ([]), ...  % vertexVectorsToPlot
                (plot_formatting),... % plot_formatting
                (figNum));  % fig_num
        end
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

%% fcn_INTERNAL_findPlaceTolerances
function placeTolerances = fcn_INTERNAL_findPlaceTolerances(shapeSize, cutVectors, Nvertices)
% How closely the place of each vertex is known: 1e-10 times the size of the
% whole starting shape (Q037 A), or, for a vertex that moves very fast (a
% needle's tip, between two almost opposite walls), rounding times its
% speed. The same rule as the "on the edge" test of
% fcn_VSkel_polytopeFindEnclosedSpheres (VertexSkeleton B037).
placeTolerances = 1E-10*shapeSize*ones(Nvertices,1);
if ~isempty(cutVectors)
    speeds = sum(cutVectors.^2,2).^0.5;
    placeTolerances = max(placeTolerances, 8*eps*shapeSize*speeds);
end
end % Ends fcn_INTERNAL_findPlaceTolerances

%% fcn_INTERNAL_findTouchingVertices
function [touchingVertices, touchedEdges] = fcn_INTERNAL_findTouchingVertices(points, nextVertex, flaggedVertices, flaggedEdges, placeTolerances)
% Lists every vertex that lies on an edge it does not belong to, from where
% the points are at this cut (edge k runs from vertex k to nextVertex(k)).
% The search for the smallest cut flags most of them, but where two almost
% parallel walls meet it can miss one; the zero-width strip between the walls
% then stayed joined to its piece and spoiled the next depths (VertexSkeleton
% B037). If nothing lies on an edge, the flagged vertices are used as given.
%
% Only the pairs that can touch are measured: a vertex must lie within the box
% around the edge, made larger by the tolerance. The vertices in the box's
% x range are found in a sorted list, so most pairs are never looked at
% (VertexSkeleton W054).
Nvertices = length(points(:,1));
edgeEnds = points(nextVertex,:);
boxMargin = max(placeTolerances)*(1+1E-6);
boxLow  = min(points, edgeEnds) - boxMargin;
boxHigh = max(points, edgeEnds) + boxMargin;
[sortedX, sortOrder] = sort(points(:,1));

% For each edge, the first and last place in the sorted list within its x
% range. Counting: how many sorted values are below its low side, and how
% many are at or below its high side
[~, mixedOrder] = sort([boxLow(:,1); sortedX]);   % a tie puts the low side first
countBelow = cumsum(mixedOrder>Nvertices);
placeInMixed(mixedOrder,1) = (1:2*Nvertices)';
firstPlace = countBelow(placeInMixed(1:Nvertices)) + 1;
[~, mixedOrder] = sort([sortedX; boxHigh(:,1)]);  % a tie puts the vertex first
countBelow = cumsum(mixedOrder<=Nvertices);
placeInMixed(mixedOrder,1) = (1:2*Nvertices)';
lastPlace = countBelow(placeInMixed(Nvertices+(1:Nvertices)'));

% Every (vertex, edge) pair in those ranges, then only those in the box
NinRange = max(lastPlace - firstPlace + 1, 0);
pairEdges = repelem((1:Nvertices)', NinRange);
firstPairOfEdge = cumsum([1; NinRange(1:end-1)]);
placeInRange = (1:numel(pairEdges))' - firstPairOfEdge(pairEdges);
pairVertices = sortOrder(firstPlace(pairEdges) + placeInRange);
pairVertices = pairVertices(:);
flagInBox = points(pairVertices,2)>=boxLow(pairEdges,2) & points(pairVertices,2)<=boxHigh(pairEdges,2) & ...
    pairVertices~=pairEdges & pairVertices~=nextVertex(pairEdges); % not the edge's own two ends
pairEdges = reshape(pairEdges(flagInBox),[],1); % (a column, also when one pair is left out of one)
pairVertices = reshape(pairVertices(flagInBox),[],1);

% How far along the edge (0 to 1) the nearest point to each vertex is, and how
% far the vertex is from it
edgeStarts  = points(pairEdges,:);
edgeVectors = edgeEnds(pairEdges,:) - edgeStarts;
lengthsSquared = sum(edgeVectors.^2,2);
fractionsAlong = min(max(sum((points(pairVertices,:) - edgeStarts).*edgeVectors,2)./lengthsSquared, 0), 1);
fractionsAlong(0==lengthsSquared) = 0;
distancesToEdge = sum((points(pairVertices,:) - edgeStarts - fractionsAlong.*edgeVectors).^2,2).^0.5;
flagTouches = distancesToEdge <= placeTolerances(pairVertices);

% In order: edge by edge, and the vertices of each edge by number
touchingPairs = sortrows([reshape(pairEdges(flagTouches),[],1) reshape(pairVertices(flagTouches),[],1)]);
touchedEdges = touchingPairs(:,1);
touchingVertices = touchingPairs(:,2);
if isempty(touchingVertices)
    % The flagged ones land within 1e-10 of this cut. In that little time a
    % needle's tip can still move far, so one that is not near its edge yet is
    % left out: it lands at the next event (VertexSkeleton B045)
    touchingVertices = flaggedVertices;
    touchedEdges = flaggedEdges;
    flagHasEdge = touchedEdges>0;
    flagIsNear = true(size(touchedEdges));
    edgeStarts  = points(touchedEdges(flagHasEdge),:);
    edgeVectors = edgeEnds(touchedEdges(flagHasEdge),:) - edgeStarts;
    fromStarts  = points(touchingVertices(flagHasEdge),:) - edgeStarts;
    fractionsAlong = min(max(sum(fromStarts.*edgeVectors,2)./max(sum(edgeVectors.^2,2),realmin), 0), 1);
    flagIsNear(flagHasEdge) = sum((fromStarts - fractionsAlong.*edgeVectors).^2,2).^0.5 <= 100*placeTolerances(touchingVertices(flagHasEdge));
    if any(flagIsNear)
        touchingVertices = touchingVertices(flagIsNear);
        touchedEdges = touchedEdges(flagIsNear);
    end
end
end % Ends fcn_INTERNAL_findTouchingVertices

%% fcn_INTERNAL_findIndicesInThisIntersection
function indices_in_this_merge = fcn_INTERNAL_findIndicesInThisIntersection(intersection_points, ~, this_index, placeTolerances)
% Given a list of vertices and this index, returns the indices of all
% vertices that are at the SAME point as this index, within a tolerance.
% (The second input, the list of vertices known to touch something, is no
% longer needed: one tolerance is used for all vertices, Q037 A.)

NumUniqueVerticies = length(intersection_points(:,1))-1;
allIndices = (1:NumUniqueVerticies)';
current_point = intersection_points(this_index,:);
distancesSquared = sum((intersection_points(allIndices,:) - current_point).^2,2);

% Two vertices are at the same place if they are closer than 1e-10 times
% the size of the shape, the largest extent of its vertices (Q037 A; this
% was a fixed 1E-3 for the vertices known to touch something, and 1E-8
% times the size for the others). This holds for the vertices known to be
% touching something at this cut distance, and also for a vertex that
% lands here without being in indices_repeated: next to a vertex on a
% straight wall, a corner's own search finds nothing, because the two
% edges it would touch are parallel.
% (The size is that of the whole starting shape. A very fast vertex is known
% less exactly, but fcn_INTERNAL_gatherClusters has already put it at the
% place of the slower vertex it lands on, so the smaller tolerance of the two
% is the one to use; B037, B045.)
samePlaceTolerances = min(placeTolerances, placeTolerances(this_index));
flag_vertices_same = distancesSquared<=samePlaceTolerances.^2;

% Find which vertices are intersecting here
indices_in_this_merge = allIndices(flag_vertices_same);

end % Ends fcn_INTERNAL_findIndicesInThisIntersection

%% fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations
function [mergedVertexIDList, intersection_points] = fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations(intersection_points, indices_repeated, placeTolerances)
% STEP 1) Gives every row of intersection_points a point ID: its own row
% number, or, for vertices that land on the same location, the lowest row
% number among them. The last row repeats the first vertex, so it has the
% first vertex's ID. The point kept for an ID is that of its slowest vertex,
% whose place is known best (B037).

NumUniqueVerticies = length(intersection_points(:,1))-1;

% Initialize output
mergedVertexIDList = [(1:NumUniqueVerticies)'; 1];

% Keep track of which of the indices_repeated are done
flag_alreadyAnalyzed = false(length(indices_repeated),1);

for ith_repeatTest = 1:length(indices_repeated)
    if ~flag_alreadyAnalyzed(ith_repeatTest)
        this_index = indices_repeated(ith_repeatTest);
        indices_in_this_merge = fcn_INTERNAL_findIndicesInThisIntersection(intersection_points, indices_repeated, this_index, placeTolerances);
        mergedVertexIDList(indices_in_this_merge) = min(indices_in_this_merge);
        [~, bestKnown] = min(placeTolerances(indices_in_this_merge));
        intersection_points(min(indices_in_this_merge),:) = intersection_points(indices_in_this_merge(bestKnown),:);
        flag_alreadyAnalyzed(ismember(indices_repeated,indices_in_this_merge)) = true;
    end
end % Ends for loop through repeated indices

% The last row is the first vertex again
mergedVertexIDList(end) = mergedVertexIDList(1);
intersection_points(end,:) = intersection_points(1,:);
end % Ends fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations


%% fcn_INTERNAL_findPointSequence
function pointSequence = fcn_INTERNAL_findPointSequence(intersection_points, indices_repeated, boundaryEngagedAtMinCut, mergedVertexIDList)
% STEP 2) Lists the point IDs met when walking once around the boundary. The
% first point is not repeated at the end.

NumUniqueVerticies = length(intersection_points(:,1))-1;

% The walk meets the vertex at the start of each edge, then the vertices that
% land on this edge, nearest to its start first. Those that land at one of its
% ends have that end's point ID, so they only repeat it; STEP 3 removes such
% repeats. (Edges with no such vertices are copied as they are; VertexSkeleton
% W054.)
pointSequence = zeros(0,1);
lastEdgeCopied = 0;
for ith_edge = reshape(unique(boundaryEngagedAtMinCut(boundaryEngagedAtMinCut>0)),1,[])
    verticesOnThisEdge = indices_repeated(boundaryEngagedAtMinCut==ith_edge);
    edgeVector = intersection_points(ith_edge+1,:) - intersection_points(ith_edge,:);
    distancesAlongEdge = (intersection_points(verticesOnThisEdge,:) - intersection_points(ith_edge,:))*edgeVector';
    [~,walkingOrder] = sort(distancesAlongEdge);
    pointSequence = [pointSequence; mergedVertexIDList(lastEdgeCopied+1:ith_edge); mergedVertexIDList(verticesOnThisEdge(walkingOrder))]; %#ok<AGROW>
    lastEdgeCopied = ith_edge;
end
pointSequence = [pointSequence; mergedVertexIDList(lastEdgeCopied+1:NumUniqueVerticies)];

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

% Walk along the points, taking out a loop each time a point comes back.
% placeOfPoint says where in the walk so far each point ID is (0: not in it)
loops = {};
pointsSoFar = zeros(length(pointSequence),1);
NpointsSoFar = 0;
placeOfPoint = zeros(max(pointSequence),1);
for ith_point = 1:length(pointSequence)
    thisPoint = pointSequence(ith_point);
    firstVisit = placeOfPoint(thisPoint);
    if 0==firstVisit
        NpointsSoFar = NpointsSoFar + 1;
        pointsSoFar(NpointsSoFar) = thisPoint;
        placeOfPoint(thisPoint) = NpointsSoFar;
    else
        loops{end+1,1} = pointsSoFar(firstVisit:NpointsSoFar); %#ok<AGROW>
        placeOfPoint(pointsSoFar(firstVisit+1:NpointsSoFar)) = 0;
        NpointsSoFar = firstVisit;
    end
end
loops{end+1,1} = pointsSoFar(1:NpointsSoFar); % What is left is the last loop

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

%% fcn_INTERNAL_mergeSeveralLoops
function piecesOfLoops = fcn_INTERNAL_mergeSeveralLoops(intersection_points, indices_repeated, boundaryEngagedAtMinCut, shapeSize, cutVectors)
% The several-loop form of STEPS 1 to 3 (see the main code). The vertices
% of all loops are numbered one after the other, loop 1 first, and so are
% the edges (edge k starts at vertex k), as in indices_repeated and
% boundaryEngagedAtMinCut. Returns a cell array of pieces; each piece is a
% cell array of closed loops, its outer loop first, then its holes.

Nloops = length(intersection_points);

% Number all vertices of all loops one after the other
NverticesEachLoop = cellfun(@(thisLoop) length(thisLoop(:,1))-1, intersection_points(:));
firstVertexEachLoop = cumsum([1; NverticesEachLoop(1:end-1)]);
uniqueEachLoop = cellfun(@(thisLoop) thisLoop(1:end-1,:), intersection_points(:), 'UniformOutput', false);
allPoints = vertcat(uniqueEachLoop{:});
NpointsTotal = length(allPoints(:,1));

%%%%%%
% STEP 1) find which vertices land on the same point, over all loops. The
% function for one loop expects a closed list (first row repeated at the
% end), so the first point is added at the end and its ID dropped after.
nextVertex = (2:NpointsTotal+1)';
nextVertex(firstVertexEachLoop + NverticesEachLoop - 1) = firstVertexEachLoop; % each loop closes on its own first vertex
placeTolerances = fcn_INTERNAL_findPlaceTolerances(shapeSize, cutVectors, NpointsTotal);
[indices_repeated, boundaryEngagedAtMinCut] = fcn_INTERNAL_findTouchingVertices(allPoints, nextVertex, indices_repeated, boundaryEngagedAtMinCut, placeTolerances);
[allPoints, flagMoved, placeTolerances] = fcn_INTERNAL_gatherClusters(allPoints, indices_repeated, placeTolerances);
if flagMoved
    [indices_repeated, boundaryEngagedAtMinCut] = fcn_INTERNAL_findTouchingVertices(allPoints, nextVertex, indices_repeated, boundaryEngagedAtMinCut, placeTolerances);
end
[mergedVertexIDList, allPoints] = fcn_INTERNAL_findRepeatedIntersectionsWithSameLocations([allPoints; allPoints(1,:)], indices_repeated, placeTolerances);
mergedVertexIDList = mergedVertexIDList(1:NpointsTotal);
allPoints = allPoints(1:NpointsTotal,:);

%%%%%%
% STEP 2) find the point IDs along each loop
pointSequences = cell(Nloops,1);
for ith_loop = 1:Nloops
    % The walk meets the vertex at the start of each edge, then the vertices
    % (of any loop) that land on this edge, nearest to its start first
    lastEdgeCopied = firstVertexEachLoop(ith_loop) - 1;
    lastEdge = lastEdgeCopied + NverticesEachLoop(ith_loop);
    thisSequence = zeros(0,1);
    touchedHere = unique(boundaryEngagedAtMinCut(boundaryEngagedAtMinCut>lastEdgeCopied & boundaryEngagedAtMinCut<=lastEdge));
    for thisEdge = reshape(touchedHere,1,[])
        verticesOnThisEdge = indices_repeated(boundaryEngagedAtMinCut==thisEdge);
        edgeVector = allPoints(nextVertex(thisEdge),:) - allPoints(thisEdge,:);
        distancesAlongEdge = (allPoints(verticesOnThisEdge,:) - allPoints(thisEdge,:))*edgeVector';
        [~,walkingOrder] = sort(distancesAlongEdge);
        thisSequence = [thisSequence; mergedVertexIDList(lastEdgeCopied+1:thisEdge); mergedVertexIDList(verticesOnThisEdge(walkingOrder))]; %#ok<AGROW>
        lastEdgeCopied = thisEdge;
    end
    thisSequence = [thisSequence; mergedVertexIDList(lastEdgeCopied+1:lastEdge)]; %#ok<AGROW>
    pointSequences{ith_loop} = fcn_INTERNAL_removeRepeatsInClosedWalk(thisSequence);
end

%%%%%%
% STEP 2b and 3) join the loops that touch, and cut them apart where they
% touch themselves, both at once (fcn_INTERNAL_traceLoops)
loopsOfIDs = fcn_INTERNAL_traceLoops(pointSequences, allPoints);
allLoops = {};
for ith_cut = 1:length(loopsOfIDs)
    thisLoop = allPoints(loopsOfIDs{ith_cut},:);
    thisArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
    thisPerimeter = sum(sum(diff(thisLoop,1,1).^2,2).^0.5);
    if size(thisLoop,1)>3 && abs(thisArea)<=1E-10*shapeSize*thisPerimeter
        % A path with no width that still has three or more points: it is cut
        % into line segments where it comes back to a point (B037)
        segmentsOfIDs = fcn_INTERNAL_separatePointSequenceIntoPolytopes(loopsOfIDs{ith_cut}(1:end-1));
        for ith_segment = 1:length(segmentsOfIDs)
            allLoops{end+1,1} = allPoints(segmentsOfIDs{ith_segment},:); %#ok<AGROW>
        end
    else
        allLoops{end+1,1} = thisLoop; %#ok<AGROW>
    end
end

%%%%%
% Sort the loops into outer loops and holes, by the sign of their area;
% loops with (nearly) no area, as line segments and points, are pieces of
% their own
Nloops = length(allLoops);
signedAreas = zeros(Nloops,1);
for ith_loop = 1:Nloops
    thisLoop = allLoops{ith_loop};
    signedAreas(ith_loop) = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
end
areaTolerance = 1E-12*shapeSize^2;
flagIsHole = signedAreas < -areaTolerance;
outerLoops = find(~flagIsHole);

% Each hole goes with the smallest outer loop that contains it: the one
% that has more than half of the hole's corners and edge middles inside. (One
% point beside the hole was tested before; with a wall closer to the hole than
% that point, it fell outside the shape; VertexSkeleton B037.)
holesOfEachOuter = cell(length(outerLoops),1);
stripsAsPieces = cell(0,1);
for ith_hole = find(flagIsHole)'
    thisHole = allLoops{ith_hole};
    testPoints = [thisHole(1:end-1,:); (thisHole(1:end-1,:) + thisHole(2:end,:))/2];

    containingOuter = 0;
    smallestArea = inf;
    for ith_outer = 1:length(outerLoops)
        thisOuter = allLoops{outerLoops(ith_outer)};
        if signedAreas(outerLoops(ith_outer))>areaTolerance && ...
                mean(inpolygon(testPoints(:,1), testPoints(:,2), thisOuter(:,1), thisOuter(:,2)))>0.5 && ...
                signedAreas(outerLoops(ith_outer))<smallestArea
            containingOuter = ith_outer;
            smallestArea = signedAreas(outerLoops(ith_outer));
        end
    end
    if 0==containingOuter
        [thisSegment, flagIsStrip] = fcn_INTERNAL_stripAsSegment(thisHole, shapeSize);
        if flagIsStrip
            % Not a hole, but a strip of the shape that came out inside out
            % (VertexSkeleton B039)
            stripsAsPieces{end+1,1} = {thisSegment}; %#ok<AGROW>
            continue
        end
        error('VSkel:holeWithoutOuter','After the merge, a hole (a clockwise loop) lies inside no outer loop. This should not happen; please report the shape.');
    end
    holesOfEachOuter{containingOuter} = [holesOfEachOuter{containingOuter}; {thisHole}];
end

% The pieces: each outer loop, then its holes
piecesOfLoops = cell(length(outerLoops),1);
for ith_outer = 1:length(outerLoops)
    piecesOfLoops{ith_outer} = [allLoops(outerLoops(ith_outer)); holesOfEachOuter{ith_outer}];
end
piecesOfLoops = [piecesOfLoops; stripsAsPieces];

end % Ends fcn_INTERNAL_mergeSeveralLoops

%% fcn_INTERNAL_gatherClusters
function [points, flagMoved, placeTolerances] = fcn_INTERNAL_gatherClusters(points, touchingVertices, placeTolerances)
% Puts the vertices that meet in one cluster at one place. Where many corners
% of an almost symmetric shape meet, A is within the tolerance of B and B of
% C, but A is not of C. Left like that, walls as short as the rounding run
% between them and cross each other, and following them loses a corner
% (VertexSkeleton B039). A cluster starts at a vertex that touches something
% at this cut, and takes in every vertex within 10 tolerances (1e-9 of the
% shape's size) of one already in it. All go to the place of its slowest
% vertex, which is known best.
%
% A very fast vertex is known less exactly. It goes to the nearest slower one
% within 10 of its own tolerances, but it does not tie two slow ones together:
% that moved corners known to 1e-10 by up to 1e-7. Once put there it is known as
% well as that vertex, and gets its tolerance: with its own, it was found on
% walls it only passes close to (VertexSkeleton B045).
flagMoved = false;
smallestTolerance = min(placeTolerances);
for fastVertex = reshape(unique(touchingVertices(placeTolerances(touchingVertices)>smallestTolerance)),1,[])
    distances = sum((points - points(fastVertex,:)).^2,2).^0.5;
    distances(placeTolerances>=placeTolerances(fastVertex)) = inf;
    [nearestDistance, nearestVertex] = min(distances);
    if nearestDistance<=10*placeTolerances(fastVertex)
        points(fastVertex,:) = points(nearestVertex,:);
        placeTolerances(fastVertex) = placeTolerances(nearestVertex);
        flagMoved = true;
    end
end
flagDone = false(size(points,1),1);
for firstVertex = reshape(unique(touchingVertices),1,[])
    if flagDone(firstVertex)
        continue
    end
    flagInCluster = false(size(points,1),1);
    flagInCluster(firstVertex) = true;
    verticesToTry = firstVertex;
    while ~isempty(verticesToTry)
        thisVertex = verticesToTry(end);
        verticesToTry(end) = [];
        distances = sum((points - points(thisVertex,:)).^2,2).^0.5;
        newVertices = find(distances<=10*min(placeTolerances, placeTolerances(thisVertex)) & ~flagInCluster);
        flagInCluster(newVertices) = true;
        verticesToTry = [verticesToTry; newVertices]; %#ok<AGROW>
    end
    flagDone(flagInCluster) = true;
    cluster = find(flagInCluster);
    [~, bestKnown] = min(placeTolerances(cluster));
    if any(points(cluster,:)~=points(cluster(bestKnown),:),'all')
        % What lies within the distance they may have moved touches them: a
        % vertex could otherwise pass through a spike thinner than that, and
        % leave its walls crossed (VertexSkeleton B045)
        points(cluster,:) = repmat(points(cluster(bestKnown),:), numel(cluster), 1);
        placeTolerances(cluster) = 10*placeTolerances(cluster(bestKnown));
        flagMoved = true;
    end
end
end % Ends fcn_INTERNAL_gatherClusters

%% fcn_INTERNAL_stripAsSegment
function [thisSegment, flagIsStrip] = fcn_INTERNAL_stripAsSegment(thisLoop, shapeSize)
% Is this closed loop narrower, on average, than 1e-9 of the shape's size (10
% times what the places are known to)? Then it is given back as the line
% segment between its two corners farthest apart (VertexSkeleton B039)
thisArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
thisPerimeter = sum(sum(diff(thisLoop,1,1).^2,2).^0.5);
flagIsStrip = 2*abs(thisArea) <= 1E-9*shapeSize*thisPerimeter;
thisSegment = thisLoop;
if flagIsStrip
    distancesSquared = (thisLoop(:,1) - thisLoop(:,1)').^2 + (thisLoop(:,2) - thisLoop(:,2)').^2;
    [~, farthestPair] = max(distancesSquared(:));
    [firstEnd, secondEnd] = ind2sub(size(distancesSquared), farthestPair);
    thisSegment = thisLoop([firstEnd; secondEnd; firstEnd],:);
end
end % Ends fcn_INTERNAL_stripAsSegment

%% fcn_INTERNAL_flattenThinPieces
function newPieces = fcn_INTERNAL_flattenThinPieces(newPieces, shapeSize, flagSeveralLoops)
% Finds the pieces that are narrower, on average, than 1e-8 of the shape's
% size. The corners of such a piece are merged once more, with tolerances 100
% times larger, so that its opposite walls fall on each other. If only line
% segments and points are left then, they take the piece's place; if not, the
% piece stays as it is (VertexSkeleton B045)
coarseFactor = 100;
piecesAsLoops = cell(0,1);
flagAnyFlat = false;
for ith_piece = 1:numel(newPieces.polytope)
    theseLoops = newPieces.polytope(ith_piece).vertices;
    if ~iscell(theseLoops)
        theseLoops = {theseLoops};
    end
    flattenedPieces = {theseLoops};
    if size(theseLoops{1},1)>3
        thisArea = 0;
        thisPerimeter = 0;
        for ith_loop = 1:numel(theseLoops)
            thisLoop = theseLoops{ith_loop};
            thisArea = thisArea + 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
            thisPerimeter = thisPerimeter + sum(sum(diff(thisLoop,1,1).^2,2).^0.5);
        end
        if 2*abs(thisArea) <= 1E-8*shapeSize*thisPerimeter
            triedPieces = fcn_INTERNAL_mergeSeveralLoops(theseLoops, zeros(0,1), zeros(0,1), coarseFactor*shapeSize, []);
            if all(cellfun(@(thisPiece) isscalar(thisPiece) && size(thisPiece{1},1)<=3, triedPieces))
                flattenedPieces = triedPieces;
                flagAnyFlat = true;
            end
        end
    end
    piecesAsLoops = [piecesAsLoops; flattenedPieces(:)]; %#ok<AGROW>
end
if flagAnyFlat
    newPieces = struct;
    for ith_piece = 1:numel(piecesAsLoops)
        thisPiece = piecesAsLoops{ith_piece};
        if isscalar(thisPiece) && ~flagSeveralLoops
            thisPiece = thisPiece{1}; % one loop was given: matrices are given back
        end
        newPieces.polytope(ith_piece).vertices = thisPiece;
    end
end
end % Ends fcn_INTERNAL_flattenThinPieces

%% fcn_INTERNAL_removeRepeatsInClosedWalk
function pointSequence = fcn_INTERNAL_removeRepeatsInClosedWalk(pointSequence)
% Removes points that follow themselves in a closed walk (the last point
% is checked against the first), as STEP 3 does
previousPoints = [pointSequence(end); pointSequence(1:end-1)];
if all(pointSequence==pointSequence(1))
    pointSequence = pointSequence(1);
else
    pointSequence = pointSequence(pointSequence~=previousPoints);
end
end % Ends fcn_INTERNAL_removeRepeatsInClosedWalk

%% fcn_INTERNAL_traceLoops
function loopsOfIDs = fcn_INTERNAL_traceLoops(pointSequences, allPoints)
% Builds the loops left after an event from the walls themselves. Each input
% cell is a closed walk of point IDs (first one not repeated); the shape is on
% the left of every wall. Any number of loops may touch at any number of
% points (VertexSkeleton B043).
%   - Two walls on top of each other, facing opposite ways, are a strip of the
%     shape that has no width left: they are taken out as a line segment.
%   - The other walls are followed from point to point. Where several walls
%     leave a point, the next one is the other side of the same patch of the
%     shape: the first one met turning clockwise from the wall just walked,
%     looking back along it. This joins two loops that touch, and cuts apart
%     a loop that touches itself.
% Each output cell is a closed list of IDs that starts with its lowest one.
wallStarts = zeros(0,1);
wallEnds = zeros(0,1);
loopsOfIDs = cell(0,1);
allSequences = vertcat(pointSequences{:});
for ith_loop = 1:numel(pointSequences)
    thisSequence = pointSequences{ith_loop};
    if isscalar(thisSequence)
        % A loop that has shrunk to a point: a piece of its own, unless the
        % point is part of another loop
        if 1==sum(allSequences==thisSequence)
            loopsOfIDs{end+1,1} = [thisSequence; thisSequence]; %#ok<AGROW>
        end
    else
        wallStarts = [wallStarts; thisSequence]; %#ok<AGROW>
        wallEnds   = [wallEnds; thisSequence([2:end 1])]; %#ok<AGROW>
    end
end

% Take out the pairs of walls on top of each other
Nwalls = numel(wallStarts);
flagLeft = true(Nwalls,1);
[~, ~, pairNumber] = unique([min(wallStarts,wallEnds) max(wallStarts,wallEnds)], 'rows');
for thisPair = reshape(find(accumarray(pairNumber,1)>1),1,[])
    theseWalls = find(pairNumber==thisPair);
    forwardWalls  = theseWalls(wallStarts(theseWalls)<wallEnds(theseWalls));
    backwardWalls = theseWalls(wallStarts(theseWalls)>wallEnds(theseWalls));
    for ith_strip = 1:min(numel(forwardWalls), numel(backwardWalls))
        flagLeft([forwardWalls(ith_strip) backwardWalls(ith_strip)]) = false;
        loopsOfIDs{end+1,1} = [wallStarts(forwardWalls(ith_strip)); wallEnds(forwardWalls(ith_strip)); wallStarts(forwardWalls(ith_strip))]; %#ok<AGROW>
    end
end

% The wall that follows each wall: the one that leaves the point it ends at.
% Only the points that several walls leave need a choice
wallNumbers = find(flagLeft);
Npoints = size(allPoints,1);
nextWall = zeros(Nwalls,1);
wallLeavingPoint = zeros(Npoints,1);
wallLeavingPoint(wallStarts(wallNumbers)) = wallNumbers;
nextWall(wallNumbers) = wallLeavingPoint(wallEnds(wallNumbers));
NwallsLeavingPoint = accumarray(wallStarts(wallNumbers), 1, [Npoints 1]);
for thisPoint = reshape(find(NwallsLeavingPoint>1),1,[])
    leaving  = wallNumbers(wallStarts(wallNumbers)==thisPoint);
    arriving = wallNumbers(wallEnds(wallNumbers)==thisPoint);
    directionsOut  = allPoints(wallEnds(leaving),:) - allPoints(thisPoint,:);
    directionsBack = allPoints(wallStarts(arriving),:) - allPoints(thisPoint,:);
    anglesOut  = atan2(directionsOut(:,2), directionsOut(:,1));
    anglesBack = atan2(directionsBack(:,2), directionsBack(:,1));
    % Going round the point clockwise, each arriving wall is paired with the
    % next leaving one that is still free, as brackets are. Every wall is used
    % once, also where rounding has put the walls in an impossible order; two
    % walls that took the same next one lost a part of the shape (B045)
    anglesAll = [anglesBack; anglesOut];
    anglesAll(anglesAll<=-pi) = pi;
    wallsAll = [arriving; leaving];
    flagLeaves = [false(size(arriving)); true(size(leaving))];
    [~, clockwiseOrder] = sortrows([-anglesAll flagLeaves]); % at the same angle, the arriving one first
    waitingWalls = zeros(0,1);
    flagTaken = false(size(wallsAll));
    for ith_round = 1:2
        for thisOne = clockwiseOrder'
            if ~flagLeaves(thisOne) && 1==ith_round
                waitingWalls = [waitingWalls(:); wallsAll(thisOne)]; % (a column, also after the last one was taken out)
            elseif flagLeaves(thisOne) && ~flagTaken(thisOne) && ~isempty(waitingWalls)
                nextWall(waitingWalls(end)) = wallsAll(thisOne);
                waitingWalls(end) = [];
                flagTaken(thisOne) = true;
            end
        end
    end
end

% Follow them
flagToWalk = flagLeft;
for firstWall = reshape(wallNumbers,1,[])
    if ~flagToWalk(firstWall)
        continue
    end
    thisWalk = zeros(Nwalls,1);
    Nwalked = 0;
    thisWall = firstWall;
    while flagToWalk(thisWall)
        flagToWalk(thisWall) = false;
        Nwalked = Nwalked + 1;
        thisWalk(Nwalked) = wallStarts(thisWall);
        thisWall = nextWall(thisWall);
    end
    thisWalk = thisWalk(1:Nwalked);
    % Start at the lowest ID (if it is met twice, where the lower one follows)
    [~, walkOrder] = sortrows([thisWalk thisWalk([2:end 1])]);
    thisWalk = thisWalk([walkOrder(1):end 1:walkOrder(1)-1]);
    loopsOfIDs{end+1,1} = [thisWalk; thisWalk(1)]; %#ok<AGROW>
end

% In a fixed order: lowest first point first, then the higher second point
firstTwoPoints = cell2mat(cellfun(@(thisLoop) thisLoop(1:2)', loopsOfIDs, 'UniformOutput', false));
[~, loopOrder] = sortrows(firstTwoPoints,[1 -2]);
loopsOfIDs = loopsOfIDs(loopOrder);
end % Ends fcn_INTERNAL_traceLoops
