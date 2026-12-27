% script_test_fcn_VSkel_findHallwayRoute.m
% tests fcn_VSkel_findHallwayRoute.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton card #5, W057, Q203 A)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: A robot goes round the dock of a warehouse
figNum = 10001;
titleString = sprintf('DEMO case: A robot goes round the dock of a warehouse');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a 20 x 10 m warehouse with a loading-dock notch in its top wall
% and two pillars (holes) near its bottom wall
loops = fcn_VSkel_loadTestShape('showcase warehouse');

% Find its vertex skeleton once; every route below could reuse it
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);

% The call, exactly as you would type it:
%   cut_distance, vertexSkeleton - the skeleton, found above
%   [2 9]       - the start, in the top-left corner of the warehouse
%   [18 9]      - the goal, in the top-right corner, behind the dock
%   RobotRadius - the robot is a disk of radius 0.3 m
%   FigNum      - the figure to plot in
[route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(route) && 2==size(route,2) && size(route,1)>=3);
assert(isstruct(routeInfo) && isscalar(routeInfo));

% Check variable values: the route starts and ends where it should, keeps
% its distance, and is longer than the straight line (16 m), which the dock
% blocks
assert(routeInfo.Found && isempty(routeInfo.Reason));
assert(isequal(route(1,:),[2 9]) && isequal(route(end,:),[18 9]));
assert(routeInfo.SmallestClearance >= 0.3-1E-6);
assert(routeInfo.Length > 16);

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: Staying on the hallways, further from the walls
figNum = 10002;
titleString = sprintf('DEMO case: Staying on the hallways, further from the walls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The warehouse and its skeleton, as in the case above
loops = fcn_VSkel_loadTestShape('showcase warehouse');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);

% The call, exactly as you would type it: as above, and
%   LeaveWhenGoalSeen - false keeps the robot on the hallways as long as
%                       possible, instead of going straight to the goal as
%                       soon as it is in sight
[route, routeInfoStay] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3, LeaveWhenGoalSeen=false, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results. This route is longer than
% the one of the case above, and further from the walls
[~, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3);
assert(routeInfoStay.Found);
assert(isequal(route(1,:),[2 9]) && isequal(route(end,:),[18 9]));
assert(routeInfoStay.Length > routeInfo.Length);
assert(routeInfoStay.SmallestClearance > routeInfo.SmallestClearance);

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: An L-shaped corridor, worked out by hand
figNum = 20001;
titleString = sprintf('TEST case: An L-shaped corridor, worked out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% An L, both arms 1 wide and 4 long. Its hallways are the middle lines
% y = 0.5 and x = 0.5, meeting at (0.5, 0.5). Staying on them from (3, 0.3)
% to (0.3, 3): 0.2 up, 2.5 left, 2.5 up, 0.2 left: 5.4 in all. The start
% and the goal are 0.3 from the walls, everything else further.
loops = fcn_VSkel_loadTestShape('L, equal widths');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 0.3], [0.3 3], RobotRadius=0.25, LeaveWhenGoalSeen=false);
assert(routeInfo.Found);
assert(abs(routeInfo.Length - 5.4) < 1E-10);
assert(abs(routeInfo.SmallestClearance - 0.3) < 1E-10);
for corner = [3 0.5; 0.5 0.5; 0.5 3]'
    assert(any(vecnorm(route - corner',2,2) < 1E-10)); % the route turns at these three points
end

% Leaving when the goal is in sight: shorter, and still far enough from
% the inside corner (1,1), which the last leg passes closest
[~, routeInfoShort] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 0.3], [0.3 3], RobotRadius=0.25);
assert(routeInfoShort.Found && routeInfoShort.Length < 5.4);
assert(routeInfoShort.SmallestClearance >= 0.25-1E-6);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A corridor exactly as wide as the robot
figNum = 20002;
titleString = sprintf('TEST case: A corridor exactly as wide as the robot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The same L, 1 wide: a robot of radius 0.5 fits exactly along the middle
% (2.5 + 2.5 = 5 from (3,0.5) to (0.5,3)); one of radius 0.51 does not
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('L, equal widths'), FigNum=-1);
[~, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 0.5], [0.5 3], RobotRadius=0.5);
assert(routeInfo.Found && abs(routeInfo.Length - 5) < 1E-9);
assert(abs(routeInfo.SmallestClearance - 0.5) < 1E-9);
[route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 0.5], [0.5 3], RobotRadius=0.51);
assert(~routeInfo.Found && isequal(size(route),[0 2]));
assert(contains(routeInfo.Reason,'start'));
assert(isnan(routeInfo.Length) && isnan(routeInfo.SmallestClearance));
assert(isempty(routeInfo.HallwayEdges) && isempty(routeInfo.HallwayClearances));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The goal in sight: one straight line
figNum = 20003;
titleString = sprintf('TEST case: The goal in sight: one straight line');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 10 x 5 rectangle has nothing in the way: 3-4-5 triangle, so 5 long, and
% both ends are 0.5 from a wall, the nearest the line comes to any
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], FigNum=-1);
[route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 0.5], [6 4.5], RobotRadius=0.4);
assert(isequal(route,[3 0.5; 6 4.5]));
assert(abs(routeInfo.Length - 5) < 1E-10 && abs(routeInfo.SmallestClearance - 0.5) < 1E-10);

% The start and the goal the same: a route of length 0
[route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 2], [3 2]);
assert(routeInfo.Found && 0==routeInfo.Length && isequal(route,[3 2; 3 2]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A square has only corner branches, and still gives a route
figNum = 20004;
titleString = sprintf('TEST case: A square has only corner branches, and still gives a route');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The skeleton of a square is its two diagonals: pruning would leave
% nothing, so they are used as the hallways. From (2,5) to (8,5), staying on
% them, the route goes to a diagonal at (3.5,3.5) or (3.5,6.5), over the
% middle (5,5), and off at (6.5,3.5) or (6.5,6.5): four legs of
% 1.5*sqrt(2), so 6*sqrt(2) in all
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 10; 0 10; 0 0], FigNum=-1);
[~, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 5], [8 5], LeaveWhenGoalSeen=false);
assert(routeInfo.Found && 4==size(routeInfo.HallwayEdges,1));
assert(abs(routeInfo.Length - 6*sqrt(2)) < 1E-9);
assert(all(routeInfo.HallwayClearances > 0));

% A square star whose inward corners come close to the middle, so that the
% right tip cannot be seen from the top one. The only way is over the
% middle (5,5), 3 from each: 6 in all. The hallways are shortened to where
% a robot of radius 0.2 fits.
starLoop = [5 0; 5.5 4.5; 10 5; 5.5 5.5; 5 10; 4.5 5.5; 0 5; 4.5 4.5; 5 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(starLoop, FigNum=-1);
[~, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [5 8], [8 5], RobotRadius=0.2, LeaveWhenGoalSeen=false);
assert(routeInfo.Found && abs(routeInfo.Length - 6) < 1E-9);
assert(routeInfo.SmallestClearance >= 0.2-1E-6);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Each reason why there is no route
figNum = 20005;
titleString = sprintf('TEST case: Each reason why there is no route');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Two rooms with nothing between them
room = [0 0; 6 0; 6 4; 0 4; 0 0];
[cutRooms, skeletonRooms] = fcn_VSkel_polytopeFindVertexSkeleton({room, room + [7 0]}, FigNum=-1);
% Two 4 x 4 rooms joined by a neck 1 wide, too narrow for a radius of 0.6
[cutNeck, skeletonNeck] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('two rooms'), FigNum=-1);
% A ring: a point in its hole is outside
[cutRing, skeletonRing] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('ring'), FigNum=-1);
% Each case: the skeleton, the start, the goal, the radius, and words the
% reason must contain
noRouteCases = {
    cutRooms, skeletonRooms, [1 2],     [12 2],  0.2, 'not joined';
    cutNeck,  skeletonNeck,  [2 2],     [10 2],  0.6, 'hallway';
    cutRing,  skeletonRing,  [1 2.5],   [5 2.5], 0,   'at the goal';
    cutRing,  skeletonRing,  [-1 2.5],  [9 2.5], 0,   'at the start';
    cutRing,  skeletonRing,  [0.1 2.5], [9 2.5], 0.2, 'at the start'};
for ith_case = 1:size(noRouteCases,1)
    [route, routeInfo] = fcn_VSkel_findHallwayRoute(noRouteCases{ith_case,1}, noRouteCases{ith_case,2}, ...
        noRouteCases{ith_case,3}, noRouteCases{ith_case,4}, RobotRadius=noRouteCases{ith_case,5});
    assert(~routeInfo.Found && isequal(size(route),[0 2]));
    assert(contains(routeInfo.Reason, noRouteCases{ith_case,6}));
end

% The same neck lets a smaller robot through
[~, routeInfo] = fcn_VSkel_findHallwayRoute(cutNeck, skeletonNeck, [2 1], [10 3], RobotRadius=0.4);
assert(routeInfo.Found && routeInfo.SmallestClearance >= 0.4-1E-6);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Random shapes with holes, checked without the function's own distances
figNum = 20006;
titleString = sprintf('TEST case: Random shapes with holes, checked without the function''s own distances');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Random rectangles with 1 to 3 holes, whose gaps are all at least 1 wide,
% so a robot of radius 0.3 always has a way. Every route is looked at
% through points 0.02 apart: all inside the shape (MATLAB's polyshape), and
% all at least 0.3 from closely spaced points on the walls.
robotRadius = 0.3;
Nfound = 0;
Nasked = 0;
randomStream = RandStream('mt19937ar','Seed',3);
for ith_seed = 1:8
    loops = fcn_VSkel_loadTestShape('random with holes', Seed=ith_seed);
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
    freeSpace = polyshape(loops{1}(1:end-1,:));
    for ith_loop = 2:numel(loops)
        freeSpace = subtract(freeSpace, polyshape(loops{ith_loop}(1:end-1,:)));
    end
    wallPoints = zeros(0,2);
    for ith_loop = 1:numel(loops)
        wallPoints = [wallPoints; fcn_INTERNAL_closePoints(loops{ith_loop}, 0.01)]; %#ok<AGROW>
    end

    % Six random starts and goals, each 0.4 or more from the walls
    ends = zeros(0,2);
    while size(ends,1) < 12
        candidate = rand(randomStream,1,2).*max(loops{1});
        if isinterior(freeSpace, candidate) && min(vecnorm(wallPoints - candidate,2,2)) > 0.4
            ends = [ends; candidate]; %#ok<AGROW>
        end
    end
    for ith_pair = 1:6
        for flagLeave = [true false]
            Nasked = Nasked + 1;
            [route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, ends(2*ith_pair-1,:), ends(2*ith_pair,:), ...
                RobotRadius=robotRadius, LeaveWhenGoalSeen=flagLeave);
            Nfound = Nfound + routeInfo.Found;
            if ~routeInfo.Found
                continue
            end
            assert(isequal(route([1 end],:), ends(2*ith_pair-1:2*ith_pair,:)));
            routePoints = fcn_INTERNAL_closePoints(route, 0.02);
            assert(all(isinterior(freeSpace, routePoints)));
            sampledClearance = Inf;
            for ith_point = 1:size(routePoints,1)
                sampledClearance = min(sampledClearance, min(sum((wallPoints - routePoints(ith_point,:)).^2,2)));
            end
            sampledClearance = sqrt(sampledClearance);
            assert(sampledClearance >= robotRadius - 1E-6);
            assert(abs(sampledClearance - routeInfo.SmallestClearance) < 0.01);
            assert(routeInfo.Length >= norm(route(end,:) - route(1,:)) - 1E-9);
        end
    end
end
fprintf(1,'\tRoutes found: %.0f of %.0f\n', Nfound, Nasked);
assert(Nfound==Nasked);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The hallways given back: wide enough along all of their length
figNum = 20007;
titleString = sprintf('TEST case: The hallways given back: wide enough along all of their length');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('showcase floor plan with loop');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[~, routeInfoPoint] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 3], [18.7 12]);
[~, routeInfoWide] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [3 3], [18.7 10], RobotRadius=0.6);
assert(size(routeInfoPoint.HallwayEdges,1) > size(routeInfoWide.HallwayEdges,1)); % the 1 m corridors are too narrow
assert(all(routeInfoWide.HallwayClearances >= 0.6-1E-6));
assert(isequal(size(routeInfoWide.HallwayClearances), [size(routeInfoWide.HallwayEdges,1) 1]));

% Each clearance against closely spaced points on the walls
wallPoints = zeros(0,2);
for ith_loop = 1:numel(loops)
    wallPoints = [wallPoints; fcn_INTERNAL_closePoints(loops{ith_loop}, 0.01)]; %#ok<AGROW>
end
for ith_edge = 1:size(routeInfoPoint.HallwayEdges,1)
    edgePoints = fcn_INTERNAL_closePoints(routeInfoPoint.HallwayNodes(routeInfoPoint.HallwayEdges(ith_edge,:),:), 0.02);
    sampledClearance = Inf;
    for ith_point = 1:size(edgePoints,1)
        sampledClearance = min(sampledClearance, min(vecnorm(wallPoints - edgePoints(ith_point,:),2,2)));
    end
    assert(abs(sampledClearance - routeInfoPoint.HallwayClearances(ith_edge)) < 0.005);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The plot: walls, hallways, route, start and goal
figNum = 20008;
titleString = sprintf('TEST case: The plot: walls, hallways, route, start and goal');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('ring'), FigNum=-1);
fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 2.5], [9 2.5], RobotRadius=0.3, FigNum=figNum);
sgtitle(figHandle, titleString, 'Interpreter','none');
assert(5==length(findobj(figHandle,'Type','line')));

% With no route the plot still works, and its title says why
clf(figHandle);
fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 2.5], [5 2.5], FigNum=figNum);
assert(5==length(findobj(figHandle,'Type','line')));
axesHandle = findobj(figHandle,'Type','axes');
assert(contains(axesHandle(1).Title.String,'No route'));

%% TEST case: Wrong inputs are errors
figNum = 20009;
titleString = sprintf('TEST case: Wrong inputs are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('ring'), FigNum=-1);

% Each case: the start, the goal, the options, and the error's identifier
wrongCases = {
    [1 2.5 0], [9 2.5],         {},                           'VSkel:badInput';
    [1 2.5],   [9 2.5; 8 2.5],  {},                           'VSkel:badInput';
    [1 NaN],   [9 2.5],         {},                           'VSkel:badInput';
    [1 2.5],   [9 2.5],         {'RobotRadius',-1},           'VSkel:findHallwayRoute:badRobotRadius';
    [1 2.5],   [9 2.5],         {'RobotRadius',[1 2]},        'VSkel:findHallwayRoute:badRobotRadius';
    [1 2.5],   [9 2.5],         {'LeaveWhenGoalSeen','yes'},  'VSkel:findHallwayRoute:badLeaveWhenGoalSeen'};
for ith_case = 1:size(wrongCases,1)
    flag_errored = false;
    try
        fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, wrongCases{ith_case,1}, wrongCases{ith_case,2}, wrongCases{ith_case,3}{:});
    catch ME
        flag_errored = true;
        % An error in an arguments block may carry MATLAB's own identifier,
        % so the message is looked at too
        assert(strcmp(ME.identifier, wrongCases{ith_case,4}) || contains(ME.message, 'The input must'));
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('ring'), FigNum=-1);
[~, routeInfo] =fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 2.5], [9 2.5], RobotRadius=0.3, FigNum=[]);
assert(routeInfo.Found);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('ring'), FigNum=-1);
routeFast = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 2.5], [9 2.5], RobotRadius=0.3, FigNum=-1);
routeNormal = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 2.5], [9 2.5], RobotRadius=0.3);
assert(isequal(routeFast, routeNormal));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 20;
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('showcase warehouse'), FigNum=-1);

tic;
for ith_test = 1:Niterations
    route = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    route = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3, FigNum=-1);
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figHandle = figure(373737);
clf(figHandle);
axesHandle = axes(figHandle);
hold(axesHandle,'on');
barLabels = {'Normal mode','Fast mode (FigNum=-1)'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/Niterations;
bar(axesHandle,X,Y)
ylabel(axesHandle,'Execution time (Milliseconds)')
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',Y(1),Y(2));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because the start is not one point
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], FigNum=-1);
    fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 1; 2 2], [9 4]);

    %% Fails because the radius is negative
    fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 1], [9 4], RobotRadius=-1);

    %% Fails because the option name is misspelled
    fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [1 1], [9 4], Radius=0.3);

end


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

%% fcn_INTERNAL_closePoints
function points = fcn_INTERNAL_closePoints(corners, spacing)
% Points along a chain of corners, at most spacing apart, corners included
points = corners(1,:);
for ith_leg = 1:size(corners,1)-1
    Nparts = max(1, ceil(norm(corners(ith_leg+1,:)-corners(ith_leg,:))/spacing));
    points = [points; corners(ith_leg,:) + ((1:Nparts)'/Nparts).*(corners(ith_leg+1,:)-corners(ith_leg,:))]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_closePoints
