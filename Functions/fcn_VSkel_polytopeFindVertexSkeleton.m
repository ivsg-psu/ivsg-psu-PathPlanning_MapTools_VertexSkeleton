function [cut_distance, vertexSkeleton, flatCut] = ...
    fcn_VSkel_polytopeFindVertexSkeleton(vertices, figNumPositional, options)
% Calculates the VertexSkeleton for a polytope, i.e. where the vertices
% would land if the polytope were shrunk.
%
% FORMAT:
%
% [cut_distance, vertexSkeleton, flatCut] = ...
% fcn_VSkel_polytopeFindVertexSkeleton(vertices, (FigNum=figNum))
%
% The older positional form (vertices, fig_num) still works, for existing
% callers; it will be removed once no caller uses it.
%
% Old input name -> new option name: fig_num (positional; figNumPositional inside the code) -> FigNum
%
% INPUTS:
%
%     vertices: a m+1-by-2 matrix of xy points with row1 = rowm+1, where m is
%         the number of the individual polytope vertices. Before the
%         skeleton is found, repeated vertices (an edge of length 0) are
%         dropped and vertices on a straight wall are removed, so a
%         straight wall is one edge; a loop given clockwise is turned
%         counter-clockwise, with a warning (identifier
%         'VSkel:loopClockwise') (Q036 A). A loop with none of these is
%         used as given.
%
%         SHAPES WITH HOLES (VertexSkeleton W010, D015): vertices may also
%         be a cell array of such closed loops. Outer loops run
%         counter-clockwise and holes clockwise; each hole belongs to the
%         outer loop it lies inside, and the loops may be given in any
%         order. Each outer loop with its holes is one piece, shrunk
%         together, so a hole's corner can land on the wall around it.
%         Separate outer loops never meet (walls only move inward), so
%         they are shrunk side by side, as before. For example, the 10 x 5
%         rectangle with a hole from 4 to 6 in x and 1 to 4 in y:
%            vertices = {[0 0; 10 0; 10 5; 0 5; 0 0], [4 1; 4 4; 6 4; 6 1; 4 1]};
%         Before the skeleton is found, the loops are checked by
%         fcn_VSkel_polytopeCleanLoops:
%           - a counter-clockwise loop inside an outer loop is an ERROR
%             (identifier 'VSkel:holeWrongDirection'): a hole must run
%             clockwise (Q023 A);
%           - a hole that is not wholly inside the shape (it crosses or
%             touches the outline, cuts right through, lies outside, or
%             overlaps another hole), or outer loops that overlap, are
%             CLEANED UP with polyshape (the outer loops joined, minus the
%             holes) and the code goes on, with a WARNING naming each loop
%             that caused it (identifier 'VSkel:holeNotInside'; turn it off
%             with warning('off','VSkel:holeNotInside')) (Q026 A). Ordinary
%             inputs pass untouched.
%
%    (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      FigNum: a figure number to plot results. If set to -1, skips any
%      input checking or debugging, no figures will be generated, and sets
%      up code to maximize speed. Default is [] (no plot).
%
%    ERRORS: if rounding leaves a piece with no next event, the function stops
%    with the identifier 'VSkel:noNextEvent', and if there are far more events
%    than the shape can have, with 'VSkel:tooManyEvents'; it does not loop
%    forever (VertexSkeleton B037).
%
% OUTPUTS:
%
%     cut_distance: an array of M x 1, starting from 0 for M(1) to the
%     maximum cut distance that can be used, at M(end)
%
%     vertexSkeleton: a listing of the vertices for each cut distance,
%     using the following structure:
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
%     pieces (separate regions) of the shape at this cut depth:
%
%        vertexSkeleton(depth_index).polytope(polytope_index).SUBFIELDS
%
%     Each piece is given as a list of vertices and a list of faces (in
%     2D a face is an edge), the form MATLAB's patch uses, which carries
%     over to 3D (Q025 A, D016). Its main fields are:
%
%        Vertices: a V-by-2 matrix, one row per vertex (the first vertex
%        is NOT repeated at the end). Two vertices may sit at the same
%        place; they stay separate rows.
%
%        Faces: an E-by-2 matrix of vertex numbers (rows of Vertices),
%        one row per edge, [start end], with the inside of the piece on
%        the left of the edge. A hole is just more edges (running
%        clockwise, so the inside is still on their left). A piece
%        that has shrunk to a point has one vertex and Faces =
%        zeros(0,2); a line segment from a to b has Vertices [a; b] and
%        Faces [1 2; 2 1].
%
%        vector_direction_of_unit_cut: a V-by-2 matrix, one row per row
%        of Vertices: how far, and in which direction, each vertex moves
%        for a cut of 1. So, at a cut c between cut_distance(depth_index)
%        and the next cut distance, the vertices are at
%           Vertices + vector_direction_of_unit_cut*(c - cut_distance(depth_index))
%        joined by the same Faces.
%
%     For example, the 10 x 5 rectangle with a hole from 4 to 6 in x and
%     1 to 4 in y would be stored as
%        P = vertexSkeleton(1).polytope(1);
%        P.Vertices                      % [0 0; 10 0; 10 5; 0 5; 4 1; 4 4; 6 4; 6 1]
%        P.Faces                         % [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5]
%        P.vector_direction_of_unit_cut  % [1 1; -1 1; -1 -1; 1 -1; -1 -1; -1 1; 1 1; 1 -1]
%     At a cut of 0.5 the hole's corners land on the bottom and top walls:
%     the hole joins the outline and the shape splits, so depth 2 has
%     four pieces: the 3 x 4 rectangles left and right of the hole, and
%     the two line segments where the hole's bottom and top walls met the
%     outer walls (as where two parallel walls of one loop meet). A hole
%     only grows; it ends by joining the outline or another hole, which
%     leaves its piece with one hole fewer. Where it joins, two vertices
%     sit at one place, and move apart as the walls move on.
%     To get the closed loops of a piece, in order (outer loop first), use
%        loops = fcn_VSkel_polytopeLoopsFromFaces(P.Vertices, P.Faces);
%
%     The following fields are also kept, for debugging only. They refer
%     to the closed-loop form used inside this function (each loop closed,
%     its first vertex repeated at the end), so they have one row more
%     than Vertices for each loop of the piece:
%        unit_vertex_projection_vectors: the unit direction each vertex moves
%        flag_vertexIsNonConvex: 1 where the vertex is not convex
%        boundaries{k}: for a piece without holes, boundaries{1} is the
%           vertex numbers of its loop, in order; for a piece with holes,
%           boundaries{k} is the rows of loop k in the fields above, the
%           loops stacked one after the other (outer loop first)
%        boundaryEngagedAtMinCut, indices_repeated, intersection_points:
%           where vertices land at the end of this stage (for a piece with
%           holes, vertices and edges of all loops are numbered one after
%           the other, as in fcn_VSkel_polytopeFindMinimumEnclosedSphere)
%        min_cut: how much further this piece can be cut before it changes
%
%     flatCut: the cut at which the shape has no area left: every piece is
%     then a line segment or a point. It is one of the cut distances. It is
%     smaller than the last one when the shape ends as a line segment, which
%     goes on shrinking to its middle: a 2 x 1 rectangle is flat at 0.5, and
%     its last cut is 1 (VertexSkeleton Q178 A).
%
% DEPENDENCIES:
%
%     fcn_VSkel_checkInput
%     fcn_VSkel_polytopeFindUnitDirectionVectors
%     fcn_VSkel_polytopeFindMaxEdgeCut
%     fcn_VSkel_polytopeFindEnclosedSpheres
%     fcn_VSkel_polytopeFindMinimumEnclosedSphere
%     fcn_VSkel_polytopeMergeIntersectingVertices
%     fcn_VSkel_polytopeFacesFromLoops
%     fcn_VSkel_polytopeCleanLoops
%     fcn_VSkel_plotVertexSkeleton
%
%
% % EXAMPLES:
% For additional examples, see: script_test_fcn_VSkel_polytopeFindVertexSkeleton
%
% This function was written on 2022_02_15 by S. Brennan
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
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- the line forcing debug mode on (flag_do_debug = 1) is commented out,
%    % as in the other functions; in debug mode the figure opened for the
%    % plot is now stored in fig_num, which the plot uses (VertexSkeleton
%    % B007)
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% -- when a line segment shrinks to a point, pieces left over from an
%    % earlier split are no longer added a second time (VertexSkeleton B013)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - takes Name=Value options (FigNum last), as in the IVSG template; the
%   % older positional form still works (VertexSkeleton W006, D020)
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - each piece of vertexSkeleton is now given as Vertices, Faces and
%   % vector_direction_of_unit_cut (one row per vertex); the old
%   % lower-case vertices field (a closed loop) is gone, so code that
%   % still reads it fails at once (VertexSkeleton W010, Q025 A, D016).
%   % The calculation inside still works on closed loops
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - shapes with holes (VertexSkeleton W010 part 2, D015, D016): a cell
%   % array of loops is checked and grouped into pieces by
%   % fcn_VSkel_polytopeCleanLoops (a counter-clockwise loop inside an
%   % outer loop is an error, Q023 A; a hole not wholly inside the shape is
%   % cleaned up with a warning, Q026 A); each piece with holes goes
%   % through the step functions with all its loops at once, and its joins
%   % and splits are done by fcn_VSkel_polytopeMergeIntersectingVertices.
%   % Pieces without holes are worked out exactly as before
% - every input goes through fcn_VSkel_polytopeCleanLoops, which also
%   % drops repeated vertices and vertices on a straight wall, and turns a
%   % single clockwise loop counter-clockwise with a warning
%   % (VertexSkeleton Q036 A, D021, B021)
% - pieces change "at the same cut" when their cuts differ by at most
%   % 1e-10 times the shape's size, in place of a fixed 1E-8; a depth
%   % whose event comes that close after the event that started it lasts
%   % no time, and is replaced by what its event leaves; finished points
%   % are never flagged as collapsing again (VertexSkeleton Q037 A, D021,
%   % B022, B023)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - IVSG function template v1.1 line; its plot is drawn by
%   % fcn_VSkel_plotVertexSkeleton, so nothing else changed here
%   % (VertexSkeleton W030, Q090 A)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TO-DO lists the lines no test runs (coverage, VertexSkeleton W014); no code changed
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the old positional figure-number input is now called figNumPositional
%   % (it was fig_num), without the underscore the template asks to avoid;
%   % callers are unchanged (VertexSkeleton W036, Q108)
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - the (commented-out) input check names fcn_VSkel_checkInput, not
%   % DebugTools; the library needs no other repo (VertexSkeleton W041, D053)
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - almost symmetric shapes (such as a turned L with rounded corners) no
%   % longer loop forever or give points outside the shape: the step
%   % functions get the size of the whole shape for their tolerances. A piece
%   % with no next event, or far too many events, is now an error
%   % (VSkel:noNextEvent, VSkel:tooManyEvents) (VertexSkeleton B037)
% - new third output flatCut, the cut at which no area is left
%   % (VertexSkeleton Q178 A)


% TO DO
% - Not run by any test (coverage 2026-12-15, W014): lines 264-266, 302-304, 628 (debug printing and debug figure), 432-434 and 557-559 (cannot be reached: the clean-up refuses loops under 2 rows, and a 2-row piece is finished, never collapsing); left as they are


% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS environment variable.
arguments
    vertices
    figNumPositional = [] % old positional form, kept for existing callers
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
    debug_fig_num = 999978; 
else
    debug_fig_num = -1; 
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
if (0==flag_max_speed)
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the vertices input
        % fcn_VSkel_checkInput(...
        %     vertices, '2column_of_numbers');

    end
end


% Does user want to show the plots?
flag_do_plot = 0; % Default is no plotting
if ~isempty(figNum) && (0==flag_max_speed) % Only create a figure if NOT maximizing speed
    flag_do_plot = 1; % Set flag to do plotting
elseif flag_do_debug % If in debug mode, do plotting but to an arbitrary figure number
    fig = figure;
    figNum = fig.Number; % the plot at the end draws into figNum (B007)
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

% Did the user pass one polytope, or many? Each entry of working_polytopes
% is one piece (one connected region): a matrix (one closed loop), or a
% cell array of closed loops (an outer loop, then its holes)
if iscell(vertices) && isempty(vertices)
    error('The vertices input is an empty cell array: give at least one closed loop.');
else
    % Check the loops and tidy them (Q036 A: repeated vertices and
    % vertices on a straight wall are removed, and one loop given
    % clockwise is turned counter-clockwise, with a warning). With several
    % loops, a counter-clockwise loop inside an outer loop is an error
    % (Q023 A), a hole not wholly inside the shape is cleaned up (with a
    % warning, Q026 A), and the loops are grouped into pieces: each outer
    % loop with the holes inside it (D015). Loops with none of these
    % problems come through unchanged.
    [cleanLoops, loopInfo] = fcn_VSkel_polytopeCleanLoops(vertices, FigNum=-1);
    Npieces = max([loopInfo.PieceOfLoop; 0]);
    working_polytopes = cell(1,Npieces);
    for ith_piece = 1:Npieces
        loopsOfThisPiece = cleanLoops(loopInfo.PieceOfLoop==ith_piece);
        if isscalar(loopsOfThisPiece)
            working_polytopes{ith_piece} = loopsOfThisPiece{1}; % one loop: a matrix, as before
        else
            working_polytopes{ith_piece} = loopsOfThisPiece;
        end
    end
end

% Two pieces change "at the same cut" if their cuts differ by less than
% this: 1e-10 times the size of the shape, the largest extent of its
% vertices (Q037 A), so that the rule is the same for large and small
% shapes
allInputVertices = vertcat(cleanLoops{:});
shapeSize = max(max(allInputVertices,[],1) - min(allInputVertices,[],1));
sameCutTolerance = 1E-10*shapeSize;

% Initialize results
depth_index = 1; % Initialize iterations to 1
flag_stop_loop = 0;  % Set stop flag to 0 (e.g. "keep going!")
total_cut = 0;  % The total cut distance is set to zero
vertexSkeleton = struct;
vertexSkeleton(1).polytope(1) = struct;
vertexSkeleton(1).polytope(1).Vertices = zeros(0,2);
vertexSkeleton(1).polytope(1).Faces = zeros(0,2);


% Every event takes away at least one wall or splits a piece, so a shape has
% a few events per vertex. Many more means the loop is not getting anywhere
% (VertexSkeleton B037)
maxStages = 100 + 10*size(allInputVertices,1);
stageCount = 0;

% Loop until the stop flag is set, e.g. loop "inward" to calculate the
% skeleton
while 0 == flag_stop_loop
    stageCount = stageCount + 1;
    if stageCount>maxStages
        error('VSkel:tooManyEvents','The skeleton was stopped after %.0f events, far more than a shape with %.0f vertices has. Please report the shape.',maxStages,size(allInputVertices,1));
    end
    Npolytopes = length(working_polytopes);

    % Set flags to zero that are used to indicate if the polytope has been
    % processed
    flagsPolytopeIsDone = zeros(Npolytopes,1);
    maxCutDistancesEachPolytope = inf(Npolytopes,1);

    % The cut vectors of each closed loop (one row per row of the loop),
    % kept here for moving the loops at the end of this stage; the output
    % keeps only one row per vertex
    loopCutVectors = cell(Npolytopes,1);

    % For pieces with holes, the flags and the places at the cut of each
    % loop (cell arrays, one cell per loop), kept for the merge
    loopFlagsNonConvex   = cell(Npolytopes,1);
    loopIntersections    = cell(Npolytopes,1);

    % Save the current iteration's cut_distance
    cut_distance(depth_index,1) = total_cut; %#ok<AGROW>


    % Loop through the polytopes, getting projection vectors and finding
    % maximum cut depth

    for polytope_index = 1:Npolytopes
        thisPolytope = working_polytopes{polytope_index};

        % A piece with holes: all its loops go through the same steps
        % together, so that a hole's corner can land on the wall around
        % it (VertexSkeleton W010)
        if iscell(thisPolytope)
            pieceResults = fcn_INTERNAL_findPieceWithHoles(thisPolytope, shapeSize, debug_fig_num);
            loopCutVectors{polytope_index}     = pieceResults.loopCutVectors;
            loopFlagsNonConvex{polytope_index} = pieceResults.loopFlagsNonConvex;
            loopIntersections{polytope_index}  = pieceResults.loopIntersections;
            maxCutDistancesEachPolytope(polytope_index,1) = pieceResults.min_cut;
            for thisField = {'Vertices','Faces','vector_direction_of_unit_cut', ...
                    'unit_vertex_projection_vectors','flag_vertexIsNonConvex','boundaries', ...
                    'boundaryEngagedAtMinCut','indices_repeated','intersection_points','min_cut'}
                vertexSkeleton(depth_index).polytope(polytope_index).(thisField{1}) = pieceResults.(thisField{1});
            end
            continue
        end

        %%%%%%
        % Find the unit vectors that point inward from each vertex point.
        vertices = thisPolytope;
        % error('replace the function below');
        [unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex]  = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices,debug_fig_num);

        % Save this piece as vertices and faces (Q025 A): each vertex
        % once, without the repeated last row of the closed loop, and its
        % cut vector, one row per vertex
        [pieceVertices, pieceFaces] = fcn_VSkel_polytopeFacesFromLoops(vertices, FigNum=-1);
        loopCutVectors{polytope_index} = vector_direction_of_unit_cut;
        vertexSkeleton(depth_index).polytope(polytope_index).Vertices = pieceVertices;
        vertexSkeleton(depth_index).polytope(polytope_index).Faces    = pieceFaces;
        vertexSkeleton(depth_index).polytope(polytope_index).vector_direction_of_unit_cut = ...
            vector_direction_of_unit_cut(1:size(pieceVertices,1),:);


        % Check how many vertices we have. If only 2, then this polytope is
        % done shrinking
        Nvertices = length(thisPolytope(:,1));

        if 1>=Nvertices
            warning('on','backtrace');
            warning('A polynomial was given that does not have enough verticies. The row count was: %.0f, and 2 or more rows is required. An error will be thrown here.',Nvertices);
            error('Cannot shrink polytopes with ill-defined verticies.');
        elseif 2==Nvertices  % If 2, then no way to project, since this is the same point - remove this polytope from future calculations by NOT including into polytopesRemaining
            flagsPolytopeIsDone(polytope_index,1) = 1;
            maxCutDistancesEachPolytope(polytope_index,1) = 0;
            flag_vertexIsNonConvex = zeros(2,1);
            boundaryEngagedAtMinCut = zeros(2,1);
            indices_repeated = zeros(2,1);
            intersection_points = zeros(2,2);
            min_cut = 0;
        elseif 3==Nvertices % This is a simple line segment with just 2 points
            % Calculate the final cut distance using the first row to represent
            % the last point.
            last_cut_dist = sum((mean(vertices(1:2,:)) - vertices(1,:)).^2,2).^0.5; % Calculate this last cut distance
            maxCutDistancesEachPolytope(polytope_index,1) = last_cut_dist;
            flag_vertexIsNonConvex = zeros(3,1);
            boundaryEngagedAtMinCut = zeros(3,1);
            indices_repeated = zeros(3,1);
            intersection_points = zeros(3,2);
            min_cut = last_cut_dist;
        
        else % More then 3 vertices
            % Calculate intersection points
            max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, unit_normal_vectors, unit_vertex_projection_vectors, (debug_fig_num));
            [sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(vertices, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (debug_fig_num), ShapeSize=shapeSize);
            [min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
                fcn_VSkel_polytopeFindMinimumEnclosedSphere(vertices, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (debug_fig_num), ShapeSize=shapeSize);
            maxCutDistancesEachPolytope(polytope_index,1) = min_cut;
        end

        % Save results for later use
        vertexSkeleton(depth_index).polytope(polytope_index).unit_vertex_projection_vectors = unit_vertex_projection_vectors;
        vertexSkeleton(depth_index).polytope(polytope_index).flag_vertexIsNonConvex         = flag_vertexIsNonConvex;
        vertexSkeleton(depth_index).polytope(polytope_index).boundaries{1}                  = [(1:length(vertices(:,1)))'; 1];  % which vertices form each boundary
        vertexSkeleton(depth_index).polytope(polytope_index).boundaryEngagedAtMinCut        = boundaryEngagedAtMinCut;   % For each boundary, the unit normal vectors
        vertexSkeleton(depth_index).polytope(polytope_index).indices_repeated               = indices_repeated;   % For each boundary, the unit normal vectors
        vertexSkeleton(depth_index).polytope(polytope_index).intersection_points            = intersection_points;   % For each boundary, the unit normal vectors
        vertexSkeleton(depth_index).polytope(polytope_index).min_cut                        = min_cut;   % For each boundary, the unit normal vectors
    end
    
    % Every piece still shrinking must have a next event. If one has none, its
    % numbers are lost in rounding: stop with an error, since going on would
    % loop forever (VertexSkeleton B037)
    pieceWithoutEvent = find(flagsPolytopeIsDone==0 & ~isfinite(maxCutDistancesEachPolytope),1);
    if ~isempty(pieceWithoutEvent)
        error('VSkel:noNextEvent','No next event was found for piece %.0f at cut %.10g, so the skeleton cannot be finished. Please report the shape.',pieceWithoutEvent,total_cut);
    end

    % Did all the polytopes disappear?
    if all(flagsPolytopeIsDone==1)
        flag_stop_loop = 1;
    else
        % No, they did not disappear, need to prep to shrink ones that
        % remain

        % Find which polytope is the limiting case. These are the "collapsed"
        % polytopes, e.g. the ones where vertices are re-arranging
        overall_minCut = min(maxCutDistancesEachPolytope(flagsPolytopeIsDone==0));

        % (Only pieces still shrinking: a finished point has a cut of 0,
        % which a very small overall_minCut could otherwise match)
        indicesOfPolytopesCollapsing = (flagsPolytopeIsDone==0) & ...
            abs(maxCutDistancesEachPolytope - overall_minCut)<=sameCutTolerance;
        flagsPolytopeIsDone(indicesOfPolytopesCollapsing) = -1; % Flag the indicies of collapsing ones

        % Does this event come at the same cut as the one that started this
        % depth (Q037 A)? Then this depth lasted no time, and is replaced
        % below by what this event leaves (VertexSkeleton B023)
        flagReplaceThisDepth = depth_index>1 && overall_minCut<=sameCutTolerance;

        % Initialize polytopes remaining
        polytopesRemaining = cell(1,1);
        NpolytpoesRemaining = 0;

        % Loop through all the polytopes, moving vertices
        for polytope_index = 1:Npolytopes

            % A finished piece (a point) is listed only at the depth after
            % it finished. If this depth is to be replaced, it is carried
            % into the replacement, so that it is still listed once
            if flagsPolytopeIsDone(polytope_index)==1 && flagReplaceThisDepth
                NpolytpoesRemaining = NpolytpoesRemaining + 1;
                polytopesRemaining{NpolytpoesRemaining} = working_polytopes{polytope_index};
            end

            % Only need to move vertices if the polytope is NOT done. Polytopes
            % that are done are flagged as "1" values. "0" values mean
            % polytopes that have their vertices move, but none of the vertices
            % collapse. "-1" means the vertices collapse.
            if flagsPolytopeIsDone(polytope_index)<1 && iscell(working_polytopes{polytope_index})
                % A piece with holes: merge where vertices land on walls
                % (joins and splits), or else move every loop inward
                loopsOfThisPiece = working_polytopes{polytope_index};
                if flagsPolytopeIsDone(polytope_index)<0
                    vertexSkeletonStartingPolytopes = ...
                        fcn_VSkel_polytopeMergeIntersectingVertices( ...
                        loopsOfThisPiece, ...
                        loopFlagsNonConvex{polytope_index},...
                        vertexSkeleton(depth_index).polytope(polytope_index).boundaryEngagedAtMinCut, ...
                        vertexSkeleton(depth_index).polytope(polytope_index).indices_repeated, ...
                        loopIntersections{polytope_index}, ...
                        (debug_fig_num), ShapeSize=shapeSize, CutVectors=loopCutVectors{polytope_index});
                    for ith_addedPolytope = 1:length(vertexSkeletonStartingPolytopes.polytope)
                        loopsOfNewPiece = vertexSkeletonStartingPolytopes.polytope(ith_addedPolytope).vertices;
                        NpolytpoesRemaining = NpolytpoesRemaining + 1;
                        if isscalar(loopsOfNewPiece)
                            polytopesRemaining{NpolytpoesRemaining} = loopsOfNewPiece{1}; % one loop: a matrix
                        else
                            polytopesRemaining{NpolytpoesRemaining} = loopsOfNewPiece(:);
                        end
                    end
                else
                    NpolytpoesRemaining = NpolytpoesRemaining + 1;
                    polytopesRemaining{NpolytpoesRemaining} = cellfun(@(thisLoop, theseCuts) thisLoop + theseCuts*overall_minCut, ...
                        loopsOfThisPiece(:), loopCutVectors{polytope_index}(:), 'UniformOutput', false);
                end

            elseif flagsPolytopeIsDone(polytope_index)<1
                % The closed loop of this piece, and its cut vectors
                vertices                     = working_polytopes{polytope_index};
                vector_direction_of_unit_cut = loopCutVectors{polytope_index};
                flag_vertexIsNonConvex       = vertexSkeleton(depth_index).polytope(polytope_index).flag_vertexIsNonConvex;
                boundaryEngagedAtMinCut      = vertexSkeleton(depth_index).polytope(polytope_index).boundaryEngagedAtMinCut;
                indices_repeated             = vertexSkeleton(depth_index).polytope(polytope_index).indices_repeated ;
                intersection_points          = vertexSkeleton(depth_index).polytope(polytope_index).intersection_points;

                if flagsPolytopeIsDone(polytope_index)<0
                    % Find where the polytope vertices are moving for the "collapsed"
                    % polytopes
                    Nvertices = length(vertices(:,1));

                    if 3>Nvertices
                        warning('on','backtrace');
                        warning('A polynomial was given that does not have enough verticies. The row count was: %.0f, and 2 or more rows is required. An error will be thrown here.',Nvertices);
                        error('Cannot shrink polytopes with ill-defined verticies.');
                    elseif 3==Nvertices
                        % Start from an empty structure: otherwise pieces
                        % from an earlier split are still in it, and would
                        % be added a second time (B013)
                        vertexSkeletonStartingPolytopes = struct;
                        vertexSkeletonStartingPolytopes.polytope(1).vertices = [mean(vertices(1:2,:),1); mean(vertices(1:2,:),1)];
                    else
                        % Note: the merger operation can take one polytope
                        % and break it into many polytopes. Hence, we need
                        % a for loop after this to bring the results back
                        % into the outer polytope list.
                        vertexSkeletonStartingPolytopes = ...
                            fcn_VSkel_polytopeMergeIntersectingVertices( ...
                            vertices, ...
                            flag_vertexIsNonConvex,...
                            boundaryEngagedAtMinCut, ...
                            indices_repeated, ...
                            intersection_points, ...
                            (debug_fig_num), ShapeSize=shapeSize, CutVectors=vector_direction_of_unit_cut);
                    end

                    for ith_addedPolytope = 1:length(vertexSkeletonStartingPolytopes.polytope)
                        NpolytpoesRemaining = NpolytpoesRemaining + 1;
                        polytopesRemaining{NpolytpoesRemaining} = vertexSkeletonStartingPolytopes.polytope(ith_addedPolytope).vertices;
                    end
                else
                    % Need to move the vertices inward by the cut distance
                    NpolytpoesRemaining = NpolytpoesRemaining + 1;
                    polytopesRemaining{NpolytpoesRemaining} = vertices +  vector_direction_of_unit_cut* overall_minCut;

                end
            end

        end

        % Increment the depth_index count. But if this event comes at the
        % same cut as the one that started this depth (closer than
        % sameCutTolerance, Q037 A), this depth lasted no time: it is
        % replaced by what this event leaves, so that two events at the
        % same cut are one depth (VertexSkeleton B023)
        if flagReplaceThisDepth
            vertexSkeleton(depth_index).polytope = vertexSkeleton(depth_index).polytope([]);
        else
            depth_index = depth_index+1;
        end
        working_polytopes = polytopesRemaining;
        total_cut = total_cut + overall_minCut;
    end % Ends check to see if all flags are zero

end % Ends while loop

% The cut at which no area is left: the event that ends the last depth with
% a piece of three or more vertices
flagHasArea = arrayfun(@(thisDepth) any(arrayfun(@(thisPiece) size(thisPiece.Vertices,1)>2, thisDepth.polytope)), vertexSkeleton);
flatCut = cut_distance(min(max([0 find(flagHasArea)])+1, length(cut_distance)));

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
    fcn_VSkel_plotVertexSkeleton(cut_distance, vertexSkeleton, figNum);
end % Ends flag_do_plot if statement

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % ends fucntion fcn_VSkel_polytopeFindVertexSkeleton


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

%% fcn_INTERNAL_findPieceWithHoles
function pieceResults = fcn_INTERNAL_findPieceWithHoles(loopsOfPiece, shapeSize, debug_fig_num)
% One stage of the skeleton for a piece with holes: its loops (outer loop
% first, then holes; a cell array of closed loops) go through the step
% functions together, in their cell array form, so that a vertex of one
% loop can land on an edge of another. Returns the piece's fields for the
% skeleton, and the cell arrays the merge needs. shapeSize, the size of the
% whole starting shape, sets the tolerances.

% The directions each edge and vertex move, loop by loop
[unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex] = ...
    fcn_VSkel_polytopeFindUnitDirectionVectors(loopsOfPiece, debug_fig_num);

% The largest cut each edge allows, the spheres that fit at each vertex
% (against the edges of all loops), and the smallest cut over all loops
max_edge_cuts = fcn_VSkel_polytopeFindMaxEdgeCut(loopsOfPiece, unit_normal_vectors, unit_vertex_projection_vectors, (debug_fig_num));
[sphereRadii, definingBoundaries] = fcn_VSkel_polytopeFindEnclosedSpheres(loopsOfPiece, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, flag_vertexIsNonConvex, max_edge_cuts, (debug_fig_num), ShapeSize=shapeSize);
[min_cut, boundaryEngagedAtMinCut, indices_repeated, intersection_points] = ...
    fcn_VSkel_polytopeFindMinimumEnclosedSphere(loopsOfPiece, sphereRadii, definingBoundaries, unit_normal_vectors, unit_vertex_projection_vectors, vector_direction_of_unit_cut, (debug_fig_num), ShapeSize=shapeSize);

% The piece as vertices and faces (Q025 A): the loops one after the other,
% each vertex once (no repeated last row), and one cut vector per vertex
[pieceResults.Vertices, pieceResults.Faces] = fcn_VSkel_polytopeFacesFromLoops(loopsOfPiece, FigNum=-1);
cutsEachLoop = cellfun(@(theseCuts) theseCuts(1:end-1,:), vector_direction_of_unit_cut(:), 'UniformOutput', false);
pieceResults.vector_direction_of_unit_cut = vertcat(cutsEachLoop{:});

% The debugging fields: the closed loops stacked one after the other, so
% they have one row more than Vertices per loop; boundaries{k} gives the
% rows of loop k in this stacking
pieceResults.unit_vertex_projection_vectors = vertcat(unit_vertex_projection_vectors{:});
pieceResults.flag_vertexIsNonConvex         = vertcat(flag_vertexIsNonConvex{:});
NrowsEachLoop = cellfun(@(thisLoop) length(thisLoop(:,1)), loopsOfPiece(:));
firstRowEachLoop = cumsum([1; NrowsEachLoop(1:end-1)]);
pieceResults.boundaries = arrayfun(@(firstRow, Nrows) (firstRow:(firstRow+Nrows-1))', ...
    firstRowEachLoop', NrowsEachLoop', 'UniformOutput', false);
pieceResults.boundaryEngagedAtMinCut = boundaryEngagedAtMinCut;
pieceResults.indices_repeated        = indices_repeated;
pieceResults.intersection_points     = vertcat(intersection_points{:});
pieceResults.min_cut                 = min_cut;

% Kept for moving the loops and for the merge
pieceResults.loopCutVectors     = vector_direction_of_unit_cut;
pieceResults.loopFlagsNonConvex = flag_vertexIsNonConvex;
pieceResults.loopIntersections  = intersection_points;
end % Ends fcn_INTERNAL_findPieceWithHoles

