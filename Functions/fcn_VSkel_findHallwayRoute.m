function [route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, startPoint, goalPoint, options)
% fcn_VSkel_findHallwayRoute
% Finds a route for a round robot from a start to a goal inside a shape,
% along the hallways of the shape's vertex skeleton: the lines half way
% between the walls. The route goes straight from the start to the nearest
% hallway, along the hallways by the shortest way, and straight to the
% goal. Hallways too narrow for the robot are not used. As soon as the goal
% can be reached in a straight line, the route leaves the hallway and goes
% there.
%
% FORMAT:
%
%       [route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, startPoint, goalPoint, ...
%           (RobotRadius=robotRadius), (LeaveWhenGoalSeen=leaveWhenGoalSeen), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      cut_distance: an M x 1 array of the cut distances where the
%      skeleton changes, starting at 0, as given by
%      fcn_VSkel_polytopeFindVertexSkeleton
%
%      vertexSkeleton: the skeleton structure, with one entry per cut
%      distance, as given by fcn_VSkel_polytopeFindVertexSkeleton. Find it
%      once, then ask for as many routes as needed.
%
%      startPoint, goalPoint: the two ends of the route, each a 1 x 2 point
%      [x y], in the units of the shape
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      RobotRadius: the radius of the robot. Every point of the route is at
%      least this far from every wall. For a safety margin, give the radius
%      plus the margin: where the route goes straight to the goal it may
%      pass a corner at exactly this distance. Default is 0 (a point).
%
%      LeaveWhenGoalSeen: true (default) leaves the hallways as soon as the
%      robot fits along the straight line to the goal, which gives shorter
%      routes. false stays on the hallways as long as possible, which keeps
%      the route further from the walls.
%
%      FigNum: a figure number to plot the results in: the walls (black),
%      the hallways the robot fits through (gray), and the route (blue) with
%      its start (circle) and goal (star). Default is [] (no plot). If set
%      to -1, skips the option checks and debugging, and plots nothing. The
%      checks of cut_distance and the two points always run (in the
%      arguments block).
%
% OUTPUTS:
%
%      route: an N x 2 array of the corners of the route, from startPoint to
%      goalPoint. zeros(0,2) if no route was found.
%
%      routeInfo: a structure that describes the route, with the fields
%
%        Found             - true if a route was found
%        Reason            - '' if it was, otherwise why not, in words
%        Length            - the length of the route (NaN if not found)
%        SmallestClearance - the smallest distance from the route to any
%                            wall (NaN if not found)
%        HallwayNodes      - an N x 2 array of the points of the hallways
%        HallwayEdges      - an E x 2 array, one row per hallway the robot
%                            fits through: the rows of HallwayNodes it joins
%        HallwayClearances - an E x 1 array, the smallest distance from each
%                            of these hallways to any wall, along all of it
%
%      NOTE: the route is the shortest along the hallways, not the shortest
%      of all. And "not found" means not found this way: a point in a corner
%      from which no hallway can be reached in a straight line has no route
%      here, although one with a bend might exist.
%
% DEPENDENCIES:
%
%      fcn_VSkel_checkInput
%      fcn_VSkel_pruneVertexSkeleton
%
% EXAMPLES:
%
%       % Around the pillars of the showcase warehouse, plotted in figure 1
%       loops = fcn_VSkel_loadTestShape('showcase warehouse');
%       [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
%       route = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3, FigNum=1);
%
%       See the script:
%       script_test_fcn_VSkel_findHallwayRoute for a full test suite, and
%       menu demo 11 (script_demo_VSkel_potentialFields).
%
% This function was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code, from the method "hallway only" of the potential-field
%   % study (VertexSkeleton card #5, W057, Q203 A):
%   % Studies/script_study_VSkel_potentialFieldsW057.m

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - a point that reaches no hallway in a straight line has no route; one
%   % with a bend could be looked for
% - weighted skeletons are read in the same way (the clearances here are
%   % true distances), but no test does so yet
% - 2D only


% Declare the inputs. The checks of the first and the two points run every
% call (a few microseconds). The rest are in the gated section below, which
% can be skipped with FigNum=-1 or the MATLABFLAG_VSKEL_FLAG_CHECK_INPUTS
% variable.
arguments
    cut_distance {fcn_VSkel_checkInput(cut_distance,'1column_of_numbers')}
    vertexSkeleton
    startPoint {fcn_VSkel_checkInput(startPoint,'2column_of_numbers',1)}
    goalPoint {fcn_VSkel_checkInput(goalPoint,'2column_of_numbers',1)}
    options.RobotRadius = 0            % Radius of the round robot
    options.LeaveWhenGoalSeen = true   % Go straight to the goal once it is in sight
    options.FigNum = []                % Figure to plot in; [] for none, -1 for fast mode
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
        % (cut_distance and the two points are checked by the arguments
        % block above; the skeleton by fcn_VSkel_pruneVertexSkeleton below)

        % Check the RobotRadius option: one number, 0 or more
        if ~isnumeric(options.RobotRadius) || ~isscalar(options.RobotRadius) || ~isfinite(options.RobotRadius) || options.RobotRadius<0
            error('VSkel:findHallwayRoute:badRobotRadius','The RobotRadius option must be one number, 0 or more.');
        end

        % Check the LeaveWhenGoalSeen option: true or false
        if ~(islogical(options.LeaveWhenGoalSeen) || isnumeric(options.LeaveWhenGoalSeen)) || ~isscalar(options.LeaveWhenGoalSeen) || ...
                ~any(options.LeaveWhenGoalSeen==[0 1])
            error('VSkel:findHallwayRoute:badLeaveWhenGoalSeen','The LeaveWhenGoalSeen option must be true or false.');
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

% Step 1: the hallways. Pruning the corner branches once (Levels=1) leaves
% the middle lines and the dead-end rooms. A shape such as a square or a
% star has only corner branches; then those are kept, and shortened below.
if flag_max_speed, pruneFigNum = -1; else, pruneFigNum = []; end
[hallwayNodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1, FigNum=pruneFigNum);
flag_onlyBranches = ~any(keptEdges);
if flag_onlyBranches
    keptEdges(:) = true;
end
hallwayEdges = edges(keptEdges,1:2);

% Step 2: the walls of the original shape, and what counts as "too close".
% The tolerance is 1e-10 times the size of the shape, as in the skeleton
% itself (D021), so that a hallway exactly as wide as the robot is used.
walls = fcn_INTERNAL_walls(vertexSkeleton(1).polytope);
if isempty(walls.Starts)
    shapeSize = 1;
else
    shapeSize = max(max(max(walls.Starts,[],1) - min(walls.Starts,[],1)), realmin);
end
neededClearance = options.RobotRadius - 1E-10*shapeSize;
if flag_onlyBranches
    [hallwayNodes, hallwayEdges] = fcn_INTERNAL_shortenBranches(walls, hallwayNodes, hallwayEdges, max(neededClearance, 1E-6*shapeSize));
end

% Step 3: only the hallways the robot fits through. The distance to the
% walls is found along the whole hallway, not only at its two ends.
Nedges = size(hallwayEdges,1);
edgeClearances = zeros(Nedges,1);
for ith_edge = 1:Nedges
    edgeClearances(ith_edge) = fcn_INTERNAL_lineClearance(walls, hallwayNodes(hallwayEdges(ith_edge,1),:), hallwayNodes(hallwayEdges(ith_edge,2),:));
end
flag_fits = edgeClearances > 0 & edgeClearances >= neededClearance;
hallwayEdges = hallwayEdges(flag_fits,:);
edgeClearances = edgeClearances(flag_fits);

% Step 4: the route
[route, reason] = fcn_INTERNAL_findRoute(walls, hallwayNodes, hallwayEdges, startPoint, goalPoint, neededClearance, ...
    logical(options.LeaveWhenGoalSeen), shapeSize);

% Step 5: what it is like
routeInfo.Found = ~isempty(route);
routeInfo.Reason = reason;
routeInfo.Length = NaN;
routeInfo.SmallestClearance = NaN;
if routeInfo.Found
    routeInfo.Length = sum(vecnorm(diff(route,1,1),2,2));
    legClearances = zeros(size(route,1)-1,1);
    for ith_leg = 1:size(route,1)-1
        legClearances(ith_leg) = fcn_INTERNAL_lineClearance(walls, route(ith_leg,:), route(ith_leg+1,:));
    end
    routeInfo.SmallestClearance = min([legClearances; fcn_INTERNAL_pointClearance(walls, route(1,:))]);
end
routeInfo.HallwayNodes = hallwayNodes;
routeInfo.HallwayEdges = hallwayEdges;
routeInfo.HallwayClearances = edgeClearances;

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
    axesHandle = get(figHandle,'CurrentAxes');
    if isempty(axesHandle)
        axesHandle = axes(figHandle);
    end
    hold(axesHandle,'on');

    % The walls, the hallways the robot fits through, then the route
    [wallX, wallY] = fcn_INTERNAL_manyLines(walls.Starts, walls.Ends);
    wallHandle = plot(axesHandle, wallX, wallY, '-', 'Color', [0 0 0], 'LineWidth', 1.5);
    [hallwayX, hallwayY] = fcn_INTERNAL_manyLines(hallwayNodes(hallwayEdges(:,1),:), hallwayNodes(hallwayEdges(:,2),:));
    hallwayHandle = plot(axesHandle, hallwayX, hallwayY, '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 1);
    routeHandle = plot(axesHandle, [NaN; route(:,1)], [NaN; route(:,2)], '-', 'Color', [0 0.35 0.8], 'LineWidth', 3);
    startHandle = plot(axesHandle, startPoint(1), startPoint(2), 'o', 'Color', [0 0 0], 'MarkerFaceColor', [1 1 1], 'MarkerSize', 9, 'LineWidth', 2);
    goalHandle = plot(axesHandle, goalPoint(1), goalPoint(2), 'pentagram', 'Color', [0 0 0], 'MarkerFaceColor', [1 0.8 0], 'MarkerSize', 14);

    axis(axesHandle,'equal');
    if routeInfo.Found
        titleText = sprintf('Route of length %.4g, at least %.4g from every wall', routeInfo.Length, routeInfo.SmallestClearance);
    else
        titleText = sprintf('No route: %s', reason);
    end
    title(axesHandle, titleText, 'FontWeight','normal');
    legend(axesHandle, [wallHandle hallwayHandle routeHandle startHandle goalHandle], {'Walls','Hallways wide enough','Route','Start','Goal'}, ...
        'Location','southoutside','Orientation','horizontal');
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

%% fcn_INTERNAL_walls
function walls = fcn_INTERNAL_walls(startPolytopes)
% Every wall of the shape before any cut, holes included, as its start,
% its end, and the vector between them
wallStarts = zeros(0,2);
wallEnds = zeros(0,2);
for ith_polytope = 1:length(startPolytopes)
    theseVertices = startPolytopes(ith_polytope).Vertices;
    theseFaces = startPolytopes(ith_polytope).Faces;
    if ~isempty(theseFaces)
        wallStarts = [wallStarts; theseVertices(theseFaces(:,1),:)]; %#ok<AGROW>
        wallEnds   = [wallEnds;   theseVertices(theseFaces(:,2),:)]; %#ok<AGROW>
    end
end
walls.Starts = wallStarts;
walls.Ends = wallEnds;
walls.Vectors = wallEnds - wallStarts;
walls.LengthsSquared = max(sum(walls.Vectors.^2,2), realmin);
end % Ends fcn_INTERNAL_walls

%% fcn_INTERNAL_pointClearance
function clearance = fcn_INTERNAL_pointClearance(walls, point)
% How far one point is from the nearest wall; negative if it is outside
% the shape (or in a hole). Outside is found by counting the walls crossed
% on the way to the right: an even number means outside.
if isempty(walls.Starts)
    clearance = -Inf;
    return
end
fromStarts = point - walls.Starts;
shareAlong = max(0, min(1, sum(fromStarts.*walls.Vectors,2)./walls.LengthsSquared));
clearance = sqrt(min(sum((fromStarts - shareAlong.*walls.Vectors).^2,2)));
flag_spans = (walls.Starts(:,2) > point(2)) ~= (walls.Ends(:,2) > point(2));
crossingX = walls.Starts(flag_spans,1) + fromStarts(flag_spans,2).*walls.Vectors(flag_spans,1)./walls.Vectors(flag_spans,2);
if 0==mod(sum(crossingX > point(1)), 2)
    clearance = -clearance;
end
end % Ends fcn_INTERNAL_pointClearance

%% fcn_INTERNAL_lineClearance
function clearance = fcn_INTERNAL_lineClearance(walls, lineStart, lineEnd)
% The smallest distance from a straight line to any wall, along all of it.
% Two straight lines that do not cross are closest at an end of one of
% them, so it is enough to look at the line's two ends and at the walls'
% ends. It is negative if the line starts or ends outside, or crosses a
% wall.
clearance = min(fcn_INTERNAL_pointClearance(walls, lineStart), fcn_INTERNAL_pointClearance(walls, lineEnd));
if clearance <= 0
    return
end
lineVector = lineEnd - lineStart;

% Does it cross a wall? The two ends of each must be on opposite sides of
% the other
sideOf = @(vectors, fromPoints) vectors(:,1).*fromPoints(:,2) - vectors(:,2).*fromPoints(:,1);
wallStartSide = sideOf(lineVector, walls.Starts - lineStart);
wallEndSide   = sideOf(lineVector, walls.Ends - lineStart);
lineStartSide = sideOf(walls.Vectors, lineStart - walls.Starts);
lineEndSide   = sideOf(walls.Vectors, lineEnd - walls.Starts);
if any(wallStartSide.*wallEndSide < 0 & lineStartSide.*lineEndSide < 0)
    clearance = -1;
    return
end

% The walls' ends against the line
wallPoints = [walls.Starts; walls.Ends];
shareAlong = max(0, min(1, ((wallPoints - lineStart)*lineVector')/max(sum(lineVector.^2), realmin)));
clearance = min(clearance, sqrt(min(sum((wallPoints - lineStart - shareAlong*lineVector).^2,2))));
end % Ends fcn_INTERNAL_lineClearance

%% fcn_INTERNAL_shortenBranches
function [nodes, hallwayEdges] = fcn_INTERNAL_shortenBranches(walls, nodes, hallwayEdges, neededClearance)
% A corner branch starts at a wall, where no robot fits. Moves that end
% along the branch to the first place with enough clearance, found by
% halving the interval between an end that is too close and one that is not.
for ith_edge = 1:size(hallwayEdges,1)
    endPoints = nodes(hallwayEdges(ith_edge,:),:);
    endClearances = [fcn_INTERNAL_pointClearance(walls, endPoints(1,:)) fcn_INTERNAL_pointClearance(walls, endPoints(2,:))];
    flag_tooClose = endClearances < neededClearance;
    if 1~=sum(flag_tooClose)
        continue % both ends are far enough, or neither is
    end
    closePoint = endPoints(flag_tooClose,:);
    farPoint = endPoints(~flag_tooClose,:);
    for ith_halving = 1:50
        middlePoint = (closePoint + farPoint)/2;
        if fcn_INTERNAL_pointClearance(walls, middlePoint) >= neededClearance
            farPoint = middlePoint;
        else
            closePoint = middlePoint;
        end
    end
    nodes = [nodes; farPoint]; %#ok<AGROW>
    hallwayEdges(ith_edge, flag_tooClose) = size(nodes,1);
end
end % Ends fcn_INTERNAL_shortenBranches

%% fcn_INTERNAL_findRoute
function [route, reason] = fcn_INTERNAL_findRoute(walls, nodes, hallwayEdges, startPoint, goalPoint, neededClearance, flagLeaveWhenGoalSeen, shapeSize)
% The route, or zeros(0,2) and the reason in words
route = zeros(0,2);
reason = '';
fits = @(clearance) clearance > 0 && clearance >= neededClearance;

% The two ends themselves
if ~fits(fcn_INTERNAL_pointClearance(walls, startPoint))
    reason = 'the robot does not fit at the start (too close to a wall, or outside)';
    return
end
if ~fits(fcn_INTERNAL_pointClearance(walls, goalPoint))
    reason = 'the robot does not fit at the goal (too close to a wall, or outside)';
    return
end

% The goal in sight from the start: go straight there
if flagLeaveWhenGoalSeen && fits(fcn_INTERNAL_lineClearance(walls, startPoint, goalPoint))
    route = fcn_INTERNAL_dropRepeats([startPoint; goalPoint], shapeSize);
    return
end
if isempty(hallwayEdges)
    reason = 'no hallway is wide enough for the robot';
    return
end

% The hallways as a graph. Where the robot does not fit everywhere, the
% hallways may fall into separate parts, so each part is tried: its nearest
% point to the start, and to the goal, that can be reached in a straight
% line; then the shortest way between the two.
edgeLengths = vecnorm(nodes(hallwayEdges(:,1),:) - nodes(hallwayEdges(:,2),:), 2, 2);
hallwayGraph = graph(hallwayEdges(:,1), hallwayEdges(:,2), edgeLengths, size(nodes,1));
partOfNode = conncomp(hallwayGraph);
partOfEdge = partOfNode(hallwayEdges(:,1))';
bestLength = Inf;
flag_startReached = false;
flag_goalReached = false;
for thisPart = unique(partOfEdge)'
    partEdges = hallwayEdges(partOfEdge==thisPart,:);
    [entryEdge, entryPoint] = fcn_INTERNAL_nearestHallway(walls, nodes, partEdges, startPoint, fits);
    [exitEdge, exitPoint] = fcn_INTERNAL_nearestHallway(walls, nodes, partEdges, goalPoint, fits);
    flag_startReached = flag_startReached || ~isempty(entryPoint);
    flag_goalReached = flag_goalReached || ~isempty(exitPoint);
    if isempty(entryPoint) || isempty(exitPoint)
        continue
    end
    if isequal(entryEdge, exitEdge)
        thisRoute = [startPoint; entryPoint; exitPoint; goalPoint];
    else
        % From either end of the first hallway to either end of the last
        wayLengths = distances(hallwayGraph, entryEdge, exitEdge) + ...
            vecnorm(nodes(entryEdge,:) - entryPoint, 2, 2) + vecnorm(nodes(exitEdge,:) - exitPoint, 2, 2)';
        [~, shortestWay] = min(wayLengths(:));
        [whichEntryEnd, whichExitEnd] = ind2sub([2 2], shortestWay);
        middleNodes = shortestpath(hallwayGraph, entryEdge(whichEntryEnd), exitEdge(whichExitEnd));
        thisRoute = [startPoint; entryPoint; nodes(middleNodes,:); exitPoint; goalPoint];
    end
    if flagLeaveWhenGoalSeen
        thisRoute = fcn_INTERNAL_leaveWhenGoalSeen(walls, thisRoute, fits, shapeSize);
    end
    thisLength = sum(vecnorm(diff(thisRoute,1,1), 2, 2));
    if thisLength < bestLength
        bestLength = thisLength;
        route = fcn_INTERNAL_dropRepeats(thisRoute, shapeSize);
    end
end
if isempty(route)
    if ~flag_startReached
        reason = 'no hallway can be reached in a straight line from the start';
    elseif ~flag_goalReached
        reason = 'no hallway can be reached in a straight line from the goal';
    else
        reason = 'the hallways near the start and near the goal are not joined by any the robot fits through';
    end
end
end % Ends fcn_INTERNAL_findRoute

%% fcn_INTERNAL_nearestHallway
function [edgeNodes, hallwayPoint] = fcn_INTERNAL_nearestHallway(walls, nodes, hallwayEdges, fromPoint, fits)
% The nearest point of the hallways that the robot can reach from a point
% in a straight line, and the hallway (its two nodes) it lies on; both []
% if there is none. The nearest point of every hallway is tried first, then
% points along every hallway.
edgeNodes = [];
hallwayPoint = [];
edgeStarts = nodes(hallwayEdges(:,1),:);
edgeVectors = nodes(hallwayEdges(:,2),:) - edgeStarts;
Nedges = size(hallwayEdges,1);
nearestShares = max(0, min(1, sum((fromPoint - edgeStarts).*edgeVectors,2)./max(sum(edgeVectors.^2,2),realmin)));
shareSets = {nearestShares, repelem((0:0.1:1)', Nedges, 1)};
for ith_set = 1:2
    theseShares = shareSets{ith_set};
    edgeOfPoint = repmat((1:Nedges)', numel(theseShares)/Nedges, 1);
    points = edgeStarts(edgeOfPoint,:) + theseShares.*edgeVectors(edgeOfPoint,:);
    [~, order] = sort(sum((points - fromPoint).^2,2));
    for ith_point = order'
        if fits(fcn_INTERNAL_lineClearance(walls, fromPoint, points(ith_point,:)))
            hallwayPoint = points(ith_point,:);
            edgeNodes = hallwayEdges(edgeOfPoint(ith_point),:);
            return
        end
    end
end
end % Ends fcn_INTERNAL_nearestHallway

%% fcn_INTERNAL_leaveWhenGoalSeen
function route = fcn_INTERNAL_leaveWhenGoalSeen(walls, route, fits, shapeSize)
% Cuts the route short at the first place from which the robot fits along
% the straight line to the goal. The places tried are 1/500 of the shape's
% size apart.
goalPoint = route(end,:);
for ith_leg = 1:size(route,1)-1
    legStart = route(ith_leg,:);
    legVector = route(ith_leg+1,:) - legStart;
    Nparts = max(1, ceil(500*norm(legVector)/shapeSize));
    for ith_part = 0:Nparts-1
        thisPlace = legStart + (ith_part/Nparts)*legVector;
        if fits(fcn_INTERNAL_lineClearance(walls, thisPlace, goalPoint))
            route = [route(1:ith_leg,:); thisPlace; goalPoint];
            return
        end
    end
end
end % Ends fcn_INTERNAL_leaveWhenGoalSeen

%% fcn_INTERNAL_dropRepeats
function route = fcn_INTERNAL_dropRepeats(route, shapeSize)
% Removes a point that repeats the one before it. The start and the goal
% stay, also when they are the same point.
keepPoint = [true; vecnorm(diff(route,1,1),2,2) > 1E-10*shapeSize];
keepPoint(end) = true;
if size(route,1) > 2 && norm(route(end,:) - route(find(keepPoint(1:end-1),1,'last'),:)) <= 1E-10*shapeSize && sum(keepPoint) > 2
    keepPoint(find(keepPoint(1:end-1),1,'last')) = false;
end
route = route(keepPoint,:);
end % Ends fcn_INTERNAL_dropRepeats

%% fcn_INTERNAL_manyLines
function [lineX, lineY] = fcn_INTERNAL_manyLines(lineStarts, lineEnds)
% The x and y data to draw many separate lines with one plot call: each is
% its two ends followed by NaN. One NaN point when there are none, so the
% plot call still gives a line for the legend.
gaps = nan(size(lineStarts,1),1);
lineX = [NaN; reshape([lineStarts(:,1) lineEnds(:,1) gaps]', [], 1)];
lineY = [NaN; reshape([lineStarts(:,2) lineEnds(:,2) gaps]', [], 1)];
end % Ends fcn_INTERNAL_manyLines
