function decomposition = fcn_VSkel_decomposeToConvex(loops, options)
% fcn_VSkel_decomposeToConvex
% Cuts a non-convex shape, with or without holes, into convex pieces that
% touch each other and together fill the shape. The cuts start at the inward
% (reflex) corners, and only the first step of the vertex skeleton is needed
% to find them (fcn_VSkel_findFirstStep); the skeleton itself is never found.
%
% One shape has many such decompositions, all valid. The CutStyle option
% chooses how the cuts run:
%
%    'paths'     (default) along each inward corner's own path, all corners
%                moving at once; a cut stops at a wall, or where another
%                corner's path got there first.
%    'bisectors' the same directions, but cut one corner after another: each
%                cut runs to the first wall or earlier cut it meets.
%    'walls'     straight on along one of the corner's two walls, whichever
%                gives the shorter cut. Rooms with square corners give
%                rectangles.
%    'pairs'     from inward corner to inward corner where one cut can serve
%                both, shortest first; then as 'bisectors'. Usually the
%                fewest pieces.
%
% FORMAT:
%
%       decomposition = fcn_VSkel_decomposeToConvex(loops, (CutStyle=cutStyle), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order.
%
% INPUTS:
%
%      loops: the shape, as for fcn_VSkel_polytopeFindVertexSkeleton: a
%      closed loop (an (N+1)-by-2 matrix of xy points whose last row repeats
%      the first), or a cell array of closed loops, outer loops
%      counter-clockwise and holes clockwise. The loops are tidied first by
%      fcn_VSkel_polytopeCleanLoops, which warns when it has to clean up.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      CutStyle: 'paths', 'bisectors', 'walls' or 'pairs', as above.
%
%      FigNum: a figure number to plot the pieces in. If empty (the
%      default), no plot is made. If set to -1, skips the input checks and
%      debugging, makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      decomposition: a structure with the fields
%
%         Pieces    - a structure array, one element per convex piece:
%            Vertices  - (N+1)-by-2, the piece as a closed loop,
%                        counter-clockwise, ready for
%                        fcn_VSkel_polytopeFindVertexSkeleton
%            EdgeWall  - N-by-1: for each edge of the piece, the wall of the
%                        shape it lies on (a row of FirstStep), or 0 where
%                        the edge is a cut
%            Neighbors - the numbers of the pieces across its cuts
%         Cuts      - C-by-4, rows of [x1 y1 x2 y2]: where the shape is cut
%         CutStyle  - the style used
%         FirstStep - the output of fcn_VSkel_findFirstStep, whose walls
%                     EdgeWall counts
%
%      To find the skeleton of the whole shape from the pieces:
%      fcn_VSkel_skeletonOfPieces.
%
% DEPENDENCIES:
%
%      fcn_VSkel_findFirstStep
%      fcn_VSkel_findInwardPaths
%
% EXAMPLES:
%
%       % A floor plan as convex pieces, cut along its walls
%       loops = fcn_VSkel_loadTestShape('showcase floor plan');
%       decomposition = fcn_VSkel_decomposeToConvex(loops, CutStyle='walls', FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_decomposeToConvex for a full test suite.
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W062, Q207), from the convex-pieces studies
%   % (W047, W055)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - 'pairs' takes the shortest cuts first; it does not search for the
%   % smallest possible number of pieces


% Declare the inputs; the checks are in the gated section below
arguments
    loops
    options.CutStyle = 'paths'  % How the cuts run
    options.FigNum = []         % Figure to plot in; [] for none, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS");
    MATLABFLAG_VSKEL_FLAG_DO_DEBUG = getenv("MATLABFLAG_VSKEL_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VSKEL_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VSKEL_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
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
        % Check the loops input: one loop, or a cell array of loops, each
        % with two columns
        loopsToCheck = loops;
        if ~iscell(loopsToCheck)
            loopsToCheck = {loopsToCheck};
        end
        if isempty(loopsToCheck) || ~all(cellfun(@(oneLoop) isnumeric(oneLoop) && size(oneLoop,2)==2 && size(oneLoop,1)>=2, loopsToCheck))
            error('VSkel:badInput','The loops input must be a closed loop of xy points (two columns), or a cell array of such loops.');
        end
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    temp = options.FigNum;
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
        flag_do_plots = 1;
    end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

cutStyle = lower(char(options.CutStyle));
firstStep = fcn_VSkel_findFirstStep(loops, FigNum=-1);

% The cuts, as rows of [x1 y1 x2 y2]
switch cutStyle
    case 'paths'
        [paths, ~, dividers] = fcn_VSkel_findInwardPaths(firstStep, FigNum=-1);
        cuts = [paths.Start paths.End];
        for ith_divider = 1:size(dividers,1)
            cuts = fcn_INTERNAL_addCut(cuts, firstStep, dividers(ith_divider,1:2), dividers(ith_divider,3:4));
        end
    case {'bisectors','walls'}
        cuts = fcn_INTERNAL_cutInOrder(zeros(0,4), firstStep, cutStyle);
    case 'pairs'
        cuts = fcn_INTERNAL_cutPairs(firstStep);
        cuts = fcn_INTERNAL_cutInOrder(cuts, firstStep, 'bisectors');
    otherwise
        error('VSkel:badInput','There is no CutStyle "%s". Use ''paths'', ''bisectors'', ''walls'' or ''pairs''.', cutStyle);
end

decomposition.Pieces    = fcn_INTERNAL_findPieces(firstStep, cuts);
decomposition.Cuts      = cuts;
decomposition.CutStyle  = cutStyle;
decomposition.FirstStep = firstStep;

%% Plot the results (for debugging)?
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
if flag_do_plots
    figHandle = figure(figNum);
    clf(figHandle);
    axesHandle = axes(figHandle);
    hold(axesHandle,'on');
    grid(axesHandle,'on');
    axis(axesHandle,'equal');

    % Each piece in a pale colour, the cuts red, the walls dark
    pieceColors = 0.55 + 0.45*lines(max(1,numel(decomposition.Pieces)));
    for ith_piece = 1:numel(decomposition.Pieces)
        vertices = decomposition.Pieces(ith_piece).Vertices;
        fill(axesHandle, vertices(:,1), vertices(:,2), pieceColors(ith_piece,:), 'EdgeColor', 'none');
    end
    gaps = nan(size(cuts,1),1);
    xValues = [cuts(:,[1 3]) gaps]';
    yValues = [cuts(:,[2 4]) gaps]';
    plot(axesHandle, xValues(:), yValues(:), '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 2);
    for ith_loop = 1:numel(firstStep.Loops)
        plot(axesHandle, firstStep.Loops{ith_loop}(:,1), firstStep.Loops{ith_loop}(:,2), '-', 'Color', 0.2*[1 1 1], 'LineWidth', 2);
    end
    title(axesHandle, sprintf('%d convex pieces (CutStyle ''%s'')', numel(decomposition.Pieces), cutStyle), 'FontWeight','normal');
    xlabel(axesHandle, 'x');
    ylabel(axesHandle, 'y');
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_addCut
function cuts = fcn_INTERNAL_addCut(cuts, firstStep, startPoint, direction)
% Adds the cut from startPoint along direction to the first wall or earlier
% cut in its way
distance = fcn_INTERNAL_distanceTo([firstStep.Start firstStep.End; cuts], startPoint, direction, 1E-9*firstStep.Size);
if isinf(distance)
    error('VSkel:cutLeavesShape','A cut runs out of the shape. Please check that no loop crosses itself.');
end
cuts(end+1,:) = [startPoint, startPoint + distance*direction/norm(direction)];
end % Ends fcn_INTERNAL_addCut

%% fcn_INTERNAL_distanceTo
function distance = fcn_INTERNAL_distanceTo(segments, startPoint, direction, tolerance)
% How far it is from startPoint along direction to the first of the segments
% [x1 y1 x2 y2]; segments that touch startPoint do not count
direction = direction/norm(direction);
along = segments(:,3:4) - segments(:,1:2);
lengths = vecnorm(along,2,2);
along = along./lengths;
gap = segments(:,1:2) - startPoint;
crossed = direction(1)*along(:,2) - direction(2)*along(:,1);
toSegment = (gap(:,1).*along(:,2) - gap(:,2).*along(:,1))./crossed;
onSegment = (gap(:,1)*direction(2) - gap(:,2)*direction(1))./crossed;
isHit = abs(crossed)>1E-12 & toSegment>tolerance & onSegment>=-tolerance & onSegment<=lengths+tolerance;
distance = min([toSegment(isHit); inf]);
end % Ends fcn_INTERNAL_distanceTo

%% fcn_INTERNAL_servesCorner
function isServed = fcn_INTERNAL_servesCorner(firstStep, wall, directions)
% Does a cut that leaves the inward corner at the end of this wall along
% each of these directions leave no inward corner on either side?
directionIn  = firstStep.Direction(wall,:);
directionOut = firstStep.Direction(firstStep.Next(wall),:);
isServed = directionIn(1)*directions(:,2) - directionIn(2)*directions(:,1) >= -1E-9 ...
    & directionOut(2)*directions(:,1) - directionOut(1)*directions(:,2) <= 1E-9;
end % Ends fcn_INTERNAL_servesCorner

%% fcn_INTERNAL_cutInOrder
function cuts = fcn_INTERNAL_cutInOrder(cuts, firstStep, cutStyle)
% One cut for each inward corner in turn, unless a cut that already starts or
% ends there serves it
tolerance = 1E-9*firstStep.Size;
for wall = find(firstStep.IsInward)'
    corner = firstStep.End(wall,:);
    touchesAtStart = vecnorm(cuts(:,1:2) - corner,2,2) < 10*tolerance;
    touchesAtEnd   = vecnorm(cuts(:,3:4) - corner,2,2) < 10*tolerance;
    leaving = [cuts(touchesAtStart,3:4) - corner; cuts(touchesAtEnd,1:2) - corner];
    leaving = leaving./vecnorm(leaving,2,2);
    if any(fcn_INTERNAL_servesCorner(firstStep, wall, leaving))
        continue
    end
    direction = firstStep.CornerVelocity(wall,:);
    if strcmp(cutStyle,'walls')
        % Straight on along the wall that runs in, or back along the one
        % that runs out: the shorter of the two
        candidates = [firstStep.Direction(wall,:); -firstStep.Direction(firstStep.Next(wall),:)];
        segments = [firstStep.Start firstStep.End; cuts];
        distances = [fcn_INTERNAL_distanceTo(segments, corner, candidates(1,:), tolerance); ...
            fcn_INTERNAL_distanceTo(segments, corner, candidates(2,:), tolerance)];
        [~, shorter] = min(distances);
        direction = candidates(shorter,:);
    end
    cuts = fcn_INTERNAL_addCut(cuts, firstStep, corner, direction);
end
end % Ends fcn_INTERNAL_cutInOrder

%% fcn_INTERNAL_cutPairs
function cuts = fcn_INTERNAL_cutPairs(firstStep)
% Cuts from one inward corner to another that serve both, shortest first,
% with nothing in between and no cut crossing another
tolerance = 1E-9*firstStep.Size;
cuts = zeros(0,4);
inward = find(firstStep.IsInward);
if numel(inward) < 2
    return
end
[ith_corner, jth_corner] = find(triu(true(numel(inward),numel(inward)),1));
startWalls = inward(ith_corner(:));
endWalls   = inward(jth_corner(:));
steps = firstStep.End(endWalls,:) - firstStep.End(startWalls,:);
distances = vecnorm(steps,2,2);
[~, order] = sort(distances);
isServed = false(numel(firstStep.Length),1);
walls = [firstStep.Start firstStep.End];
for ith_pair = order'
    startWall = startWalls(ith_pair);
    endWall   = endWalls(ith_pair);
    direction = steps(ith_pair,:)/distances(ith_pair);
    if isServed(startWall) || isServed(endWall) || firstStep.Next(startWall)==endWall || firstStep.Next(endWall)==startWall ...
            || ~fcn_INTERNAL_servesCorner(firstStep, startWall, direction) || ~fcn_INTERNAL_servesCorner(firstStep, endWall, -direction)
        continue
    end
    corner = firstStep.End(startWall,:);
    if fcn_INTERNAL_distanceTo([walls; cuts], corner, direction, tolerance) < distances(ith_pair) - 10*tolerance
        continue % something is in the way
    end
    cuts(end+1,:) = [corner firstStep.End(endWall,:)]; %#ok<AGROW>
    isServed([startWall endWall]) = true;
end
end % Ends fcn_INTERNAL_cutPairs

%% fcn_INTERNAL_findPieces
function pieces = fcn_INTERNAL_findPieces(firstStep, cuts)
% The pieces the cuts leave: walls and cuts are split where they touch, then
% each region is walked round with its inside on the left
pieces = struct('Vertices',{},'EdgeWall',{},'Neighbors',{});
Nwalls = numel(firstStep.Length);
if Nwalls==0
    return
end
tolerance = 1E-9*firstStep.Size;
segmentStarts = [firstStep.Start; cuts(:,1:2)];
segmentEnds   = [firstStep.End; cuts(:,3:4)];

% The places where they begin and end, each once
nodes = unique(firstStep.Start,'rows','stable'); % an outline can touch itself at a corner
for thisPoint = [cuts(:,1:2); cuts(:,3:4)]'
    if min(vecnorm(nodes - thisPoint',2,2)) > 10*tolerance
        nodes(end+1,:) = thisPoint'; %#ok<AGROW>
    end
end

% Every segment as short edges from node to node: [from, to, wall number].
% A wall has the shape on one side only; a cut has it on both
Nsegments = size(segmentStarts,1);
edgeRows = cell(Nsegments,1);
for ith_segment = 1:Nsegments
    along = segmentEnds(ith_segment,:) - segmentStarts(ith_segment,:);
    segmentLength = norm(along);
    along = along/segmentLength;
    fromStart = nodes - segmentStarts(ith_segment,:);
    distanceAlong = fromStart*along';
    distanceAside = abs(fromStart*[-along(2); along(1)]);
    onSegment = find(distanceAside<20*tolerance & distanceAlong>-20*tolerance & distanceAlong<segmentLength+20*tolerance);
    [~, order] = sort(distanceAlong(onSegment));
    onSegment = onSegment(order);
    theseEdges = [onSegment(1:end-1) onSegment(2:end) ith_segment*ones(numel(onSegment)-1,1)];
    if ith_segment > Nwalls
        theseEdges(:,3) = 0;
        theseEdges = [theseEdges; theseEdges(:,[2 1 3])]; %#ok<AGROW>
    end
    edgeRows{ith_segment} = theseEdges;
end
edges = vertcat(edgeRows{:});
[~, firstRows] = unique(edges(:,1:2),'rows','stable');
edges = edges(firstRows,:);

% At the end of each edge, the next one is the first to its left: the
% smallest clockwise turn from the way back
Nedges = size(edges,1);
edgeVectors = nodes(edges(:,2),:) - nodes(edges(:,1),:);
edgeAngles = atan2(edgeVectors(:,2), edgeVectors(:,1));
leavingNode = accumarray(edges(:,1), (1:Nedges)', [size(nodes,1) 1], @(rows) {rows});
nextEdge = zeros(Nedges,1);
for ith_edge = 1:Nedges
    leaving = leavingNode{edges(ith_edge,2)};
    clockwiseTurn = mod(edgeAngles(ith_edge) + pi - edgeAngles(leaving), 2*pi);
    clockwiseTurn(edges(leaving,2)==edges(ith_edge,1)) = 2*pi; % turn back only if nothing else leaves
    [~, best] = min(clockwiseTurn);
    nextEdge(ith_edge) = leaving(best);
end

% Walk round each piece
pieceOfEdge = zeros(Nedges,1);
edgesOfPiece = cell(0,1);
for ith_edge = 1:Nedges
    if pieceOfEdge(ith_edge)>0
        continue
    end
    thisEdge = ith_edge;
    members = zeros(0,1);
    while pieceOfEdge(thisEdge)==0
        pieceOfEdge(thisEdge) = numel(edgesOfPiece) + 1;
        members(end+1,1) = thisEdge; %#ok<AGROW>
        thisEdge = nextEdge(thisEdge);
    end
    edgesOfPiece{end+1,1} = members; %#ok<AGROW>
end
[~, edgeBack] = ismember(edges(:,[2 1]), edges(:,1:2), 'rows');

for ith_piece = 1:numel(edgesOfPiece)
    members = edgesOfPiece{ith_piece};
    acrossEdges = edgeBack(members(edges(members,3)==0));
    neighbors = setdiff(unique(pieceOfEdge(acrossEdges(acrossEdges>0))), ith_piece);

    % Leave out points in the middle of one straight wall or one straight cut
    edgeWalls = edges(members,3);
    directions = edgeVectors(members,:)./vecnorm(edgeVectors(members,:),2,2);
    before = [numel(members) 1:numel(members)-1];
    isStraight = edgeWalls==edgeWalls(before) & abs(directions(before,1).*directions(:,2) - directions(before,2).*directions(:,1)) < 1E-9;
    vertices = nodes(edges(members(~isStraight),1),:);
    pieces(ith_piece).Vertices  = vertices([1:end 1],:);
    pieces(ith_piece).EdgeWall  = edgeWalls(~isStraight);
    pieces(ith_piece).Neighbors = neighbors(:);
end
end % Ends fcn_INTERNAL_findPieces
