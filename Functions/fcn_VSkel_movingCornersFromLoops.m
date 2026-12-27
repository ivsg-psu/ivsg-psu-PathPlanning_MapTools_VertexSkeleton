function movingCorners = fcn_VSkel_movingCornersFromLoops(loops, options)
% fcn_VSkel_movingCornersFromLoops
% Finds the vertex skeleton of a long shape, such as a map of rooms and
% hallways, as a compact list of moving corners: where each corner of the
% shrinking outline starts, which way it moves, and the cuts at which it
% appears and is gone.
%
% The list grows with the number of corners. The depth-by-depth structure of
% fcn_VSkel_polytopeFindVertexSkeleton lists every piece again at every event,
% so it grows about with the square of that number, and does not fit in
% memory for very large shapes. From the list,
%    fcn_VSkel_movingCornersAtCut       gives the outline at any one cut,
%    fcn_VSkel_movingCornersToSkeleton  gives the depth-by-depth structure,
%                                       for the library's other functions.
%
% WHEN TO USE IT: on long shapes, where only a few walls are near any place
% (buildings, warehouses, roads). There it is several times faster than
% fcn_VSkel_polytopeFindVertexSkeleton from about 200 corners up, and the gain
% grows with the size (about 10 times at 1100 corners). On compact shapes with many corners (a star, a bush, a
% leafy outline) it is SLOWER, up to 20 times at 500 corners: use the other
% function there. For the evidence: section 10 of
% Documents/Documentation_VertexSkeleton_research_convexPieces.md.
%
% METHOD:
%
%      The shape is cut into convex pieces (fcn_VSkel_decomposeToConvex) and
%      each is solved by itself (fcn_VSkel_skeletonOfPieces). A corner's path
%      that runs through several pieces comes in parts; they are joined here.
%
% FORMAT:
%
%       movingCorners = fcn_VSkel_movingCornersFromLoops(loops, (FigNum=figNum))
%
%      The optional input is given as a Name=Value pair after the required
%      input.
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
%      FigNum: a figure number to plot the corners' paths in. If empty (the
%      default), no plot is made. If set to -1, skips the input check and
%      debugging, makes no plot, and runs as fast as it can.
%
% OUTPUTS:
%
%      movingCorners: a structure with one row per moving corner in
%         Start      - where the corner is when it appears, xy
%         StartCut   - the cut at which it appears (0: a corner of the shape)
%         EndCut     - the cut at which it is gone
%         Direction  - how far, and which way, it moves for a cut of 1. At a
%                      cut c between the two, it is at
%                         Start + Direction*(c - StartCut)
%         Lines      - the two lines it lies between, as rows of Line
%         OnStraightWall - true for a place that is no corner of the outline:
%                      where a hallway or a niche has closed, and the walls
%                      beside it have become one straight wall. It moves on
%                      with that wall (both its Lines are the same), and its
%                      path joins the hallway's middle line to the middle of
%                      the room
%      and, for the shape as a whole,
%         Line       - a structure: Normal and Direction, one row per straight
%                      line that has a wall on it (walls on one line that face
%                      the same way share a row); Normal points into the shape
%         Segment    - a structure, one row per line segment left where two
%                      parallel walls meet: Start and End (xy), StartCut (when
%                      they meet) and EndCut (when it has shrunk to its middle)
%         Loops      - the loops used, after tidying
%         Size       - the size of the shape, used for tolerances
%
%      Walls must all move at the same speed: there are no weights here.
%
% DEPENDENCIES:
%
%      fcn_VSkel_decomposeToConvex
%      fcn_VSkel_skeletonOfPieces
%
% EXAMPLES:
%
%       % A map of rooms and hallways, and its outline at a cut of 0.3
%       loops = fcn_VSkel_loadTestShape('rooms and hallways', Seed=1, NumRooms=20);
%       movingCorners = fcn_VSkel_movingCornersFromLoops(loops);
%       outlinePoints = fcn_VSkel_movingCornersAtCut(movingCorners, 0.3, FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_movingCornersFromLoops for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.1 (2026-12-14)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W068, Q224), from the study of section 10 of
%   % the convex-pieces document

% TO-DO:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu
% - a local method for very large, compact outlines (100,000 corners, such as
%   % a bush with every leaf) could give the same list (VertexSkeleton W072)


% Declare the inputs; the checks are in the gated section below
arguments
    loops
    options.FigNum = []   % Figure to plot in; [] for none, -1 for fast mode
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

decomposition = fcn_VSkel_decomposeToConvex(loops, FigNum=-1);
paths = fcn_VSkel_skeletonOfPieces(decomposition, FigNum=-1);
walls = decomposition.FirstStep;
shapeSize = walls.Size;
tolerance = 1E-9*shapeSize;

% Walls on one line, facing the same way, count as one line
[~, firstWall, lineOfWall] = uniquetol([walls.Normal sum(walls.Start.*walls.Normal,2)/shapeSize], 1E-9, 'ByRows', true, 'DataScale', 1);
lineNormals    = walls.Normal(firstWall,:);
lineDirections = walls.Direction(firstWall,:);

% The two lines of each path, the lower number first. Between two lines that
% face each other the path is not a corner's: it is all swept at one cut
pathLines = sort(reshape(lineOfWall(paths.Walls),[],2), 2);
isLevel = sum(lineNormals(pathLines(:,1),:).*lineNormals(pathLines(:,2),:),2) < -1 + 1E-9;

% The corners: every path in the direction of a growing cut, its parts from
% several pieces joined, and parts given twice dropped
cornerPaths = find(~isLevel & pathLines(:,1)~=pathLines(:,2));
startCuts = paths.StartCut(cornerPaths);
endCuts   = paths.EndCut(cornerPaths);
starts    = paths.Start(cornerPaths,:);
isBackward = endCuts < startCuts;
starts(isBackward,:)  = paths.End(cornerPaths(isBackward),:);
startCuts(isBackward) = paths.EndCut(cornerPaths(isBackward));
endCuts(isBackward)   = paths.StartCut(cornerPaths(isBackward));
[rows, startCuts, endCuts] = fcn_INTERNAL_joinParts(pathLines(cornerPaths,:), startCuts, endCuts, tolerance);
startCuts(abs(startCuts)<=tolerance) = 0; % the shape's own corners: exactly 0
starts = starts(rows,:);
cornerLines = pathLines(cornerPaths(rows),:);

% For a cut of 1 a corner moves by 1 along both its lines' normals
normalsA = lineNormals(cornerLines(:,1),:);
normalsB = lineNormals(cornerLines(:,2),:);
directions = (normalsA + normalsB)./(1 + sum(normalsA.*normalsB,2));

% The segments that parallel walls leave, joined in the same way, along
% their line
levelPaths = find(isLevel);
levelDirections = lineDirections(pathLines(levelPaths,1),:);
alongStart = sum(paths.Start(levelPaths,:).*levelDirections,2);
alongEnd   = sum(paths.End(levelPaths,:).*levelDirections,2);
[rows, fromPlace, toPlace] = fcn_INTERNAL_joinParts(pathLines(levelPaths,:), min(alongStart,alongEnd), max(alongStart,alongEnd), tolerance);
segmentDirections = levelDirections(rows,:);
segmentCuts   = paths.StartCut(levelPaths(rows));
segmentStarts = paths.Start(levelPaths(rows),:) + (fromPlace - alongStart(rows)).*segmentDirections;
segmentEnds   = segmentStarts + (toPlace - fromPlace).*segmentDirections;

% Where a hallway or a niche closes, the two walls beside it become one
% straight wall. The place where it closed goes on with that wall, as in
% fcn_VSkel_polytopeFindVertexSkeleton: this path joins the hallway's middle
% line to the middle of the room
levelLines = pathLines(levelPaths(rows),:);
straight = fcn_INTERNAL_findStraightCorners(starts, startCuts, endCuts, directions, cornerLines, lineNormals, lineDirections, ...
    segmentStarts, segmentEnds, segmentCuts, levelLines, tolerance);
isOnStraightWall = [false(size(startCuts)); true(size(straight.StartCut))];
starts      = [starts; straight.Start];
startCuts   = [startCuts; straight.StartCut];
endCuts     = [endCuts; straight.EndCut];
directions  = [directions; straight.Direction];
cornerLines = [cornerLines; straight.Lines];

movingCorners.Start          = starts;
movingCorners.StartCut       = startCuts;
movingCorners.EndCut         = endCuts;
movingCorners.Direction      = directions;
movingCorners.Lines          = cornerLines;
movingCorners.OnStraightWall = isOnStraightWall;
movingCorners.Line           = struct('Normal',lineNormals,'Direction',lineDirections);

% A segment is split where another corner lands on it, as
% fcn_VSkel_polytopeFindVertexSkeleton does
landings    = [starts + directions.*(endCuts - startCuts); segmentStarts; segmentEnds];
landingCuts = [endCuts; segmentCuts; segmentCuts];
movingCorners.Segment = fcn_INTERNAL_splitSegments(segmentStarts, segmentEnds, segmentDirections, segmentCuts, landings, landingCuts, tolerance);

movingCorners.Loops = walls.Loops;
movingCorners.Size  = shapeSize;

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

    % The walls dark, the corners' paths blue, the segments red
    gaps = nan(size(starts,1),1);
    ends = starts + directions.*(endCuts - startCuts);
    xValues = [starts(:,1) ends(:,1) gaps]';
    yValues = [starts(:,2) ends(:,2) gaps]';
    plot(axesHandle, xValues(:), yValues(:), '-', 'Color', [0.1 0.4 0.85], 'LineWidth', 2);
    gaps = nan(size(movingCorners.Segment.Start,1),1);
    xValues = [movingCorners.Segment.Start(:,1) movingCorners.Segment.End(:,1) gaps]';
    yValues = [movingCorners.Segment.Start(:,2) movingCorners.Segment.End(:,2) gaps]';
    plot(axesHandle, xValues(:), yValues(:), '-', 'Color', [0.85 0.1 0.1], 'LineWidth', 2);
    for ith_loop = 1:numel(walls.Loops)
        plot(axesHandle, walls.Loops{ith_loop}(:,1), walls.Loops{ith_loop}(:,2), '-', 'Color', 0.2*[1 1 1], 'LineWidth', 2);
    end
    title(axesHandle, sprintf('%d moving corners (blue) and %d segments (red)', size(starts,1), numel(movingCorners.Segment.StartCut)), 'FontWeight','normal');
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

%% fcn_INTERNAL_joinParts
function [rows, fromValues, toValues] = fcn_INTERNAL_joinParts(linePairs, fromValues, toValues, tolerance)
% Parts between the same two lines that touch or overlap (fromValues to
% toValues) become one. rows: for each, the row of its first part
if isempty(fromValues)
    rows = zeros(0,1);
    return
end
[~, order] = sortrows([linePairs fromValues]);
linePairs  = linePairs(order,:);
fromValues = fromValues(order);
toValues   = toValues(order);
isNewPair  = [true; any(diff(linePairs,1,1)~=0,2)];

% The farthest reached so far, pair by pair: each pair is shifted past all
% values of the one before
shifts = (2*(max(toValues) - min(fromValues)) + 1)*cumsum(isNewPair);
reached = cummax(toValues + shifts) - shifts;
startsNew = isNewPair | [true; fromValues(2:end) > reached(1:end-1) + 10*tolerance];
endsHere  = [startsNew(2:end); true];
rows       = order(startsNew);
fromValues = fromValues(startsNew);
toValues   = reached(endsHere);
end % Ends fcn_INTERNAL_joinParts

%% fcn_INTERNAL_findStraightCorners
function straight = fcn_INTERNAL_findStraightCorners(starts, startCuts, endCuts, directions, cornerLines, lineNormals, lineDirections, segmentStarts, segmentEnds, segmentCuts, segmentLines, tolerance)
% The places where a gap between two walls on one line closes: two corners on
% the line end there together, no other begins there, and the wall goes on.
% Each then moves with the wall until another corner on the line passes it, or
% the whole wall is gone there (a segment). Worked out line by line
found = zeros(0,8); % rows of [x y startCut endCut directionX directionY line line]
Ncorners = numel(startCuts);
rowsOfLine = cell(size(lineNormals,1),1);
[sortedLines, order] = sort(cornerLines(:));
cornerNumbers = [1:Ncorners 1:Ncorners]';
cornerNumbers = cornerNumbers(order);
lastOnes = find([diff(sortedLines)~=0; true(~isempty(sortedLines),1)]);
firstOnes = [1; lastOnes(1:end-1)+1];
for ith_group = 1:numel(lastOnes)
    rowsOfLine{sortedLines(lastOnes(ith_group))} = cornerNumbers(firstOnes(ith_group):lastOnes(ith_group));
end

for ith_line = find(cellfun(@numel, rowsOfLine)>=4)' % two walls have four corners
    corners = rowsOfLine{ith_line};
    along = lineDirections(ith_line,:)';
    from  = startCuts(corners);
    to    = endCuts(corners);
    place = starts(corners,:)*along;
    rate  = directions(corners,:)*along;
    lastPlace = place + rate.*(to - from);
    isHere = any(segmentLines==ith_line,2);
    segmentRange = sort([segmentStarts(isHere,:)*along segmentEnds(isHere,:)*along],2);
    segmentCutsHere = segmentCuts(isHere);

    isSame = abs(to - to')<=10*tolerance & abs(lastPlace - lastPlace')<=10*tolerance;
    for ith_corner = find(sum(isSame,2)>=2 & ~any(tril(isSame,-1),2))'
        thisCut   = to(ith_corner);
        thisPlace = lastPlace(ith_corner);
        isAlive   = from<=thisCut+10*tolerance & to>thisCut+10*tolerance;
        placesNow = place + rate.*(thisCut - from);
        if any(isAlive & abs(placesNow - thisPlace)<=100*tolerance) || mod(sum(isAlive & placesNow<thisPlace),2)==0
            continue % another corner goes on from here, or the wall itself is gone
        end

        % When it is passed: a corner is here at this cut, or a segment is left
        passedAt = from + (thisPlace - place)./rate;
        isPassing = abs(rate)>1E-12 & passedAt>=from-10*tolerance & passedAt<=to+10*tolerance & passedAt>thisCut+10*tolerance;
        isCovering = segmentCutsHere>thisCut+10*tolerance & segmentRange(:,1)<=thisPlace+10*tolerance & segmentRange(:,2)>=thisPlace-10*tolerance;
        lastCut = min([passedAt(isPassing); segmentCutsHere(isCovering)]);
        if ~isempty(lastCut)
            corner = corners(ith_corner);
            found(end+1,:) = [starts(corner,:) + directions(corner,:)*(thisCut - startCuts(corner)), thisCut, lastCut, lineNormals(ith_line,:), ith_line, ith_line]; %#ok<AGROW>
        end
    end
end
straight.Start     = found(:,1:2);
straight.StartCut  = found(:,3);
straight.EndCut    = found(:,4);
straight.Direction = found(:,5:6);
straight.Lines     = found(:,7:8);
end % Ends fcn_INTERNAL_findStraightCorners

%% fcn_INTERNAL_splitSegments
function segments = fcn_INTERNAL_splitSegments(starts, ends, directions, cuts, landings, landingCuts, tolerance)
% Splits each segment at the landings that lie on it at its cut. The landings
% are sorted by cut, so that each segment looks only at those of its own cut
[landingCuts, order] = sort(landingCuts);
landings = landings(order,:);
firstOnes = fcn_INTERNAL_countBelow(landingCuts, cuts - 10*tolerance) + 1;
lastOnes  = fcn_INTERNAL_countBelow(landingCuts, cuts + 10*tolerance);
Nsegments = numel(cuts);
parts = cell(Nsegments,1);
for ith_segment = 1:Nsegments
    thisLength = (ends(ith_segment,:) - starts(ith_segment,:))*directions(ith_segment,:)';
    gaps = landings(firstOnes(ith_segment):lastOnes(ith_segment),:) - starts(ith_segment,:);
    alongIt = gaps*directions(ith_segment,:)';
    besideIt = abs(gaps*[-directions(ith_segment,2); directions(ith_segment,1)]);
    places = alongIt(besideIt<=10*tolerance & alongIt>100*tolerance & alongIt<thisLength-100*tolerance);
    places = sort([0; places; thisLength]);
    places = places([true; diff(places)>100*tolerance]);
    parts{ith_segment} = [ith_segment*ones(numel(places)-1,1) places(1:end-1) places(2:end)];
end
parts = vertcat(zeros(0,3), parts{:});
rows = parts(:,1);
segments.Start    = starts(rows,:) + parts(:,2).*directions(rows,:);
segments.End      = starts(rows,:) + parts(:,3).*directions(rows,:);
segments.StartCut = cuts(rows);
segments.EndCut   = cuts(rows) + 0.5*(parts(:,3) - parts(:,2));
end % Ends fcn_INTERNAL_splitSegments

%% fcn_INTERNAL_countBelow
function counts = fcn_INTERNAL_countBelow(sortedValues, limits)
% How many of the sorted values are below each limit
Nlimits = numel(limits);
[~, order] = sort([limits(:); sortedValues(:)]); % equal ones: limits first
places = zeros(numel(order),1);
places(order) = 1:numel(order);
[~, order] = sort(limits(:));
ranks = zeros(Nlimits,1);
ranks(order) = 1:Nlimits;
counts = places(1:Nlimits) - ranks;
end % Ends fcn_INTERNAL_countBelow
