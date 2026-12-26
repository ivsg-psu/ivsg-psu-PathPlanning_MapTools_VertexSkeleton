% script_test_fcn_VSkel_pruneVertexSkeleton.m
% tests fcn_VSkel_pruneVertexSkeleton.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (VertexSkeleton W016, D023)
%
% 2026_12_15 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST cases for lines no test ran (coverage, VertexSkeleton W014):
%   % 20008 (a wrong skeleton is an error) and 20009 (a skeleton with
%   % nothing in it gives an empty graph)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - new TEST case 20010: the clearances output, worked by hand on a 4 x 1
%   % rectangle and a ring (B034, Q145 A)
% - BUG case 90001: the clearances near inward corners (VertexSkeleton B041)

% TO-DO:
%
% 2026_12_13 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: The walkway around the pillars of a warehouse
figNum = 10001;
titleString = sprintf('DEMO case: The walkway around the pillars of a warehouse');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a 20 x 10 warehouse with a loading-dock notch in its top wall
% and two pillars (holes) near its bottom wall
loops = fcn_VSkel_loadTestShape('showcase warehouse');

% Find its vertex skeleton (FigNum=-1: fast mode, no plot)
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);

% The call, exactly as you would type it:
%   cut_distance   - where the skeleton changes, found above
%   vertexSkeleton - the skeleton, found above
%   FigNum         - the figure to plot in (Levels is left at its default,
%                    Inf: prune until only the loops around the pillars
%                    are left)
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(nodes) && 2==size(nodes,2));
assert(isnumeric(edges) && 4==size(edges,2));
assert(islogical(keptEdges) && isequal(size(keptEdges),[size(edges,1) 1]));

% Check variable values: what is kept has no dead end, and has two loops,
% one around each pillar
assert(any(keptEdges));
assert(min(fcn_INTERNAL_keptDegrees(nodes, edges, keptEdges))>=2);
assert(2==fcn_INTERNAL_countLoops(nodes, edges, keptEdges));

% Make sure plot opened up: this case's figure has axes in it. (Do not
% check gcf: in hidden runs MATLAB can make an earlier figure current.)
assert(~isempty(findobj(figHandle,'Type','axes')));

%% DEMO case: The middle line of a rectangle, pruned once
figNum = 10002;
titleString = sprintf('DEMO case: The middle line of a rectangle, pruned once');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The shape: a 10 x 5 rectangle, counter-clockwise, first corner repeated
vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);

% The call, exactly as you would type it:
%   cut_distance, vertexSkeleton - the skeleton, found above
%   Levels - 1 prunes the dead-end branches once: the four corner branches
%            go, and the middle line stays. (A rectangle has no hole, so
%            its skeleton has no loop: the default, Levels=Inf, would
%            leave nothing.)
%   FigNum - the figure to plot in
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results. The middle line runs
% from (2.5, 2.5) to (7.5, 2.5): two edges, meeting at (5, 2.5)
assert(2==sum(keptEdges));
keptNodes = unique(edges(keptEdges,1:2));
assert(max(abs(sortrows(nodes(keptNodes,:)) - [2.5 2.5; 5 2.5; 7.5 2.5]),[],'all')<1E-10);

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

%% TEST case: A rectangle, a tree: Levels 0, 1 and Inf
figNum = 20001;
titleString = sprintf('TEST case: A rectangle, a tree: Levels 0, 1 and Inf');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Worked out by hand: the four corners move at 45 degrees to (2.5, 2.5)
% and (7.5, 2.5), reached at cut 2.5; the shape is then a line, whose two
% ends meet at (5, 2.5) at cut 5. So 7 nodes (4 corners, 2 junctions, the
% middle) and 6 edges, 4 of them dead-end corner branches.
vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1, FigNum=[]);
assert(isequal(size(nodes),[7 2]));
assert(isequal(size(edges),[6 4]));

% The clearances: the corner branches run from cut 0 to 2.5, the middle
% line from 2.5 (at the junctions) to 5 (at the middle)
assert(max(abs(sortrows(edges(~keptEdges,3:4)) - repmat([0 2.5],4,1)),[],'all')<1E-10);
assert(max(abs(edges(keptEdges,3:4) - repmat([2.5 5],2,1)),[],'all')<1E-10);

% Each edge runs from its smaller cut to its larger one
assert(all(edges(:,4)>edges(:,3)));

% Levels=0 keeps every edge; Levels=Inf keeps none (a tree has no loop)
[~, ~, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=0);
assert(all(keptEdges));
[~, ~, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton);
assert(~any(keptEdges));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The ring: one loop around the hole
figNum = 20002;
titleString = sprintf('TEST case: The ring: one loop around the hole');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The 10 x 5 rectangle with a hole from 4 to 6 in x and 1 to 4 in y (design
% section 2). Worked out by hand: at cut 0.5 the hole's bottom and top
% walls meet the outer walls, leaving two 3 x 4 rooms and two lines of
% length 3; at cut 2 the rooms become lines from (2,2) to (2,3) and from
% (8,2) to (8,3), and the lines of length 3 become points at (5,0.5) and
% (5,4.5); at cut 2.5 the rooms' lines become points at (2,2.5), (8,2.5).
% 8 corners start dead-end branches (4 outer, 4 of the hole). The loop
% left: (2,2) to (3.5,0.5) to (5,0.5) to (6.5,0.5) to (8,2) to (8,2.5) to
% (8,3) to (6.5,4.5) to (5,4.5) to (3.5,4.5) to (2,3) to (2,2.5) and back:
% 12 nodes, 12 edges, of length 4 x 1.5*sqrt(2) + 4 x 1.5 + 4 x 0.5.
loops = fcn_VSkel_loadTestShape('ring');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);

assert(isequal(size(nodes),[24 2]));
assert(isequal(size(edges),[24 4]));
assert(12==sum(keptEdges));
assert(isequal(fcn_INTERNAL_keptDegrees(nodes, edges, keptEdges), 2*ones(12,1))); % one plain loop
assert(1==fcn_INTERNAL_countLoops(nodes, edges, keptEdges));

expectedLoopNodes = [2 2; 2 2.5; 2 3; 3.5 0.5; 3.5 4.5; 5 0.5; 5 4.5; 6.5 0.5; 6.5 4.5; 8 2; 8 2.5; 8 3];
keptNodes = unique(edges(keptEdges,1:2));
assert(max(abs(sortrows(nodes(keptNodes,:)) - expectedLoopNodes),[],'all')<1E-10);

keptLengths = vecnorm(nodes(edges(keptEdges,2),:) - nodes(edges(keptEdges,1),:), 2, 2);
assert(abs(sum(keptLengths) - (6*sqrt(2) + 6 + 2))<1E-10);

% The walkway never touches a wall: every kept edge has clearance above 0,
% and the most is 2.5 (at (2,2.5) and (8,2.5))
assert(min(edges(keptEdges,3:4),[],'all')>=0.5-1E-10);
assert(abs(max(edges(keptEdges,3:4),[],'all')-2.5)<1E-10);

% A dead-end branch is followed to the first junction: the outer corner
% branch (0,0) to (0.5,0.5) to (2,2) is two edges, both removed by
% Levels=1. So Levels=1 already gives the loop here.
[~, ~, keptLevel1] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1);
assert(isequal(keptLevel1, keptEdges));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The warehouse: two loops, levels nested
figNum = 20003;
titleString = sprintf('TEST case: The warehouse: two loops, levels nested');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The showcase warehouse has two pillars, so its skeleton has two loops
% (edges - nodes + pieces = 2) before and after pruning. Pruning more
% levels keeps fewer edges, each a part of the one before.
loops = fcn_VSkel_loadTestShape('showcase warehouse');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[nodes, edges, keptAll] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
[~, ~, keptLevel0] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=0);
[~, ~, keptLevel1] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1);
[~, ~, keptLevel2] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=2);

assert(2==fcn_INTERNAL_countLoops(nodes, edges, keptLevel0));
assert(2==fcn_INTERNAL_countLoops(nodes, edges, keptAll));
assert(all(keptLevel1 <= keptLevel0) && all(keptLevel2 <= keptLevel1) && all(keptAll <= keptLevel2));
assert(sum(keptLevel1) < sum(keptLevel0) && sum(keptAll) <= sum(keptLevel2));

% After full pruning, every kept node has 2 or more kept edges, and the
% walkway never touches a wall (clearance above 0 everywhere)
assert(min(fcn_INTERNAL_keptDegrees(nodes, edges, keptAll))>=2);
assert(min(edges(keptAll,3:4),[],'all')>0);

% Every node appears in some edge, and nodes are distinct
assert(isequal(unique(edges(:,1:2)), (1:size(nodes,1))'));
assert(size(uniquetol(nodes, 1E-8, 'ByRows', true, 'DataScale', 1),1)==size(nodes,1));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A cleanup case: only the hole wholly inside gets a loop
figNum = 20004;
titleString = sprintf('TEST case: A cleanup case: only the hole wholly inside gets a loop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% In 'showcase cleanup', hole A crosses the top wall, so it is cut away
% from the outline (a notch, with a warning that is turned off here); only
% hole B stays a hole. So the walkway is one plain loop, around hole B.
loops = fcn_VSkel_loadTestShape('showcase cleanup');
warningState = warning('off','VSkel:holeNotInside');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
warning(warningState);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);

assert(1==fcn_INTERNAL_countLoops(nodes, edges, keptEdges));
keptDegrees = fcn_INTERNAL_keptDegrees(nodes, edges, keptEdges);
assert(all(2==keptDegrees));

% The loop goes around hole B (11 to 13 in x, 1.5 to 4 in y): all its nodes
% are outside the hole, and the hole's middle is inside the loop
keptNodes = unique(edges(keptEdges,1:2));
keptPoints = nodes(keptNodes,:);
assert(~any(keptPoints(:,1)>11 & keptPoints(:,1)<13 & keptPoints(:,2)>1.5 & keptPoints(:,2)<4));
loopOrder = fcn_INTERNAL_orderLoop(edges(keptEdges,1:2));
assert(inpolygon(12, 2.75, nodes(loopOrder,1), nodes(loopOrder,2)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A triangle: three branches, all dead ends
figNum = 20005;
titleString = sprintf('TEST case: A triangle: three branches, all dead ends');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 3-4-5 right triangle. Worked out by hand: its corners move to the
% center of its inner circle, (1, 1), of radius (3 + 4 - 5)/2 = 1, and
% meet there at cut 1. So 4 nodes and 3 edges, each from cut 0 to cut 1,
% and Levels=1 already removes them all.
vertices = [0 0; 4 0; 0 3; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1);

assert(isequal(size(nodes),[4 2]));
assert(isequal(size(edges),[3 4]));
assert(any(vecnorm(nodes - [1 1], 2, 2)<1E-10));
assert(max(abs(edges(:,3:4) - repmat([0 1],3,1)),[],'all')<1E-10);
assert(~any(keptEdges));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The plot: outline, full skeleton and kept edges
figNum = 20006;
titleString = sprintf('TEST case: The plot: outline, full skeleton and kept edges');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% The ring, plotted: three lines (outline, full skeleton, kept edges), the
% kept edges the thickest
loops = fcn_VSkel_loadTestShape('ring');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=figNum);
sgtitle(figHandle, titleString, 'Interpreter','none');

plotLines = findobj(figHandle,'Type','line');
assert(3==length(plotLines));
assert(3==max([plotLines.LineWidth]));

% With nothing kept (a rectangle, all levels) the plot still works, with
% a kept-edges line that has no points
vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
clf(figHandle);
fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=figNum);
assert(3==length(findobj(figHandle,'Type','line')));

% Make sure plot opened up
assert(~isempty(findobj(figHandle,'Type','axes')));

%% TEST case: A wrong Levels value is an error
figNum = 20007;
titleString = sprintf('TEST case: A wrong Levels value is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
for badLevels = {-1, 1.5, [1 2], 'one'}
    flag_errored = false;
    try
        fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=badLevels{1});
    catch ME
        flag_errored = true;
        assert(contains(ME.message,'Levels'));
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A wrong skeleton is an error
% (VertexSkeleton W014: the checks no case reached)
figNum = 20008;
titleString = sprintf('TEST case: A wrong skeleton is an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

vertices = [0 0; 10 0; 10 5; 0 5; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
% Each case: the cut distances and skeleton given, and the text the error
% message must contain
badCases = {
    cut_distance, vertexSkeleton(1),                               'one entry per cut distance';  % too few depths
    0,            struct('polytope', {struct('Vertices',[0 0])}),  'must have the fields'};       % fields missing
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VSkel_pruneVertexSkeleton(badCases{ith_case,1}, badCases{ith_case,2});
    catch ME
        flag_errored = true;
        assert(contains(ME.message, badCases{ith_case,3}));
    end
    assert(flag_errored);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: A skeleton with nothing in it gives an empty graph
% One depth whose only piece has no vertices: there is no path to list, so
% no node and no edge, and the shape's size is taken as 1 (VertexSkeleton
% W014)
figNum = 20009;
titleString = sprintf('TEST case: A skeleton with nothing in it gives an empty graph');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

clear emptySkeleton
emptySkeleton(1).polytope(1).Vertices = zeros(0,2);
emptySkeleton(1).polytope(1).Faces = zeros(0,2);
emptySkeleton(1).polytope(1).vector_direction_of_unit_cut = zeros(0,2);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(0, emptySkeleton);
assert(isequal(size(nodes),[0 2]));
assert(isequal(size(edges),[0 4]));
assert(isempty(keptEdges) && islogical(keptEdges));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% TEST case: The clearances are the distances to the nearest wall (B034)
figNum = 20010;
titleString = sprintf('TEST case: The clearances are the distances to the nearest wall (B034)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A 4 x 1 rectangle. By hand: its long walls meet at a cut of 0.5, leaving
% the line from (0.5,0.5) to (3.5,0.5), whose ends meet in the middle at a
% cut of 2. Every point of that line is 0.5 from the walls, the middle too.
vertices = [0 0; 4 0; 4 1; 0 1; 0 0];
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(vertices, FigNum=-1);
[nodes, edges, ~, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton);
assert(isequal(size(clearances),[size(edges,1) 2]));
middleNode = find(vecnorm(nodes - [2 0.5],2,2)<1E-10);
assert(isscalar(middleNode));
assert(max(abs(edges(edges(:,2)==middleNode,4) - 2))<1E-10);          % the cut there
assert(max(abs(clearances(edges(:,2)==middleNode,2) - 0.5))<1E-10);   % the clearance there
assert(max(clearances,[],'all')<=0.5+1E-10);

% The corner branches end where the walls first meet: there cut and
% clearance are the same, and at the corners both are 0
cornerEdges = edges(:,3)==0;
assert(max(abs(clearances(cornerEdges,:) - edges(cornerEdges,3:4)),[],'all')<1E-10);

% The 10 x 5 rectangle with a 2 x 3 hole: the walls of the hole count too.
% (5,0.5) is half way between the bottom wall and the hole, though its cut is
% 2; (2,2.5) is 2 from the left wall and from the hole, though its cut is 2.5
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape('ring'), FigNum=-1);
[nodes, edges, ~, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
belowHole = find(vecnorm(nodes - [5 0.5],2,2)<1E-10);
besideHole = find(vecnorm(nodes - [2 2.5],2,2)<1E-10);
assert(max(abs(clearances(edges(:,2)==belowHole,2) - 0.5))<1E-10);
assert(max(abs(clearances(edges(:,2)==besideHole,2) - 2))<1E-10);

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

loops = fcn_VSkel_loadTestShape('ring');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
assert(isequal(size(nodes),[24 2]) && isequal(size(edges),[24 4]) && 12==sum(keptEdges));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

loops = fcn_VSkel_loadTestShape('ring');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
assert(isequal(size(nodes),[24 2]) && isequal(size(edges),[24 4]) && 12==sum(keptEdges));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
loops = fcn_VSkel_loadTestShape('showcase warehouse');
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);

tic;
for ith_test = 1:Niterations
    [nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    [nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;
barLabels = {'Normal mode','Fast mode (FigNum=-1)'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')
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

%% BUG case 90001: the clearances near inward corners (VertexSkeleton B041)
figNum = 90001;
titleString = sprintf('BUG case 90001: the clearances near inward corners (VertexSkeleton B041)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Worked by hand: four square pillars around the point (11,11), whose nearest
% corners are 3 to the side and 3 up or down from it. The walls that grow
% from the pillars meet there at a cut of 3, but the nearest wall is a corner,
% 3*sqrt(2) = 4.24 away. The clearance was given as 3, the smaller of the two
pillar = flipud([6 6; 8 6; 8 8; 6 8; 6 6]); % clockwise: a hole
loops = {[0 0; 22 0; 22 22; 0 22; 0 0]; pillar; pillar + [8 0]; pillar + [0 8]; pillar + [8 8]};
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
[nodes, edges, ~, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
middleNode = find(max(abs(nodes - [11 11]),[],2)<1E-9);
assert(isscalar(middleNode));
flagEndsThere = edges(:,1:2)==middleNode;
edgeCuts = edges(:,3:4);
assert(any(flagEndsThere,'all'));
assert(any(abs(edgeCuts(flagEndsThere) - 3)<1E-9));
assert(max(abs(clearances(flagEndsThere) - 3*sqrt(2)))<1E-9);

% Every end of every path of every test shape, against the distance to the
% nearest of many points placed along the walls. Those points are at most
% pointSpacing apart, so that distance is never too small, and too large by
% at most half of pointSpacing
warningState = warning('off','all'); % shapes that need cleaning up warn; tested elsewhere
shapeNames = cellstr(fcn_VSkel_loadTestShape('list'));
for ith_shape = 1:numel(shapeNames)
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(fcn_VSkel_loadTestShape(shapeNames{ith_shape}), FigNum=-1);
    [nodes, edges, ~, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, FigNum=-1);
    startCorners = vertcat(vertexSkeleton(1).polytope.Vertices);
    pointSpacing = 0.005*max(max(startCorners,[],1) - min(startCorners,[],1));
    wallPoints = zeros(0,2);
    for ith_piece = 1:numel(vertexSkeleton(1).polytope)
        thisPiece = vertexSkeleton(1).polytope(ith_piece);
        for ith_wall = 1:size(thisPiece.Faces,1)
            wallEnds = thisPiece.Vertices(thisPiece.Faces(ith_wall,:),:);
            Npoints = 2 + ceil(norm(diff(wallEnds))/pointSpacing);
            shares = linspace(0,1,Npoints)';
            wallPoints = [wallPoints; wallEnds(1,:) + shares.*diff(wallEnds)]; %#ok<AGROW>
        end
    end
    measured = zeros(size(nodes,1),1);
    for ith_node = 1:size(nodes,1)
        measured(ith_node) = min(sum((wallPoints - nodes(ith_node,:)).^2,2))^0.5;
    end
    differences = reshape(measured(edges(:,1:2)),[],2) - clearances;
    assert(all(differences(:) >= -1E-9*pointSpacing));
    assert(all(differences(:) <= 0.5*pointSpacing*(1+1E-9)));
end
warning(warningState);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% Fails because Levels is negative
    [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton([0 0; 10 0; 10 5; 0 5; 0 0], FigNum=-1);
    fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=-1);

    %% Fails because Levels is not a whole number
    fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1.5);

    %% Fails because the skeleton is in the old form (a lower-case vertices field, closed loops)
    oldSkeleton(1).polytope(1).vertices = [0 0; 1 0; 1 1; 0 0];
    oldSkeleton(1).polytope(1).vector_direction_of_unit_cut = [1 2.4; -2.4 -1; 1 -1; 1 2.4];
    fcn_VSkel_pruneVertexSkeleton(0, oldSkeleton);

    %% Fails because the option name is misspelled
    fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Level=1);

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

%% fcn_INTERNAL_keptDegrees
function keptDegrees = fcn_INTERNAL_keptDegrees(nodes, edges, keptEdges)
% How many kept edges each node has, for the nodes that have at least one
keptEnds = [edges(keptEdges,1); edges(keptEdges,2)];
allDegrees = accumarray(keptEnds, 1, [size(nodes,1) 1]);
keptDegrees = allDegrees(allDegrees>0);
end % Ends fcn_INTERNAL_keptDegrees

%% fcn_INTERNAL_countLoops
function Nloops = fcn_INTERNAL_countLoops(nodes, edges, keptEdges)
% The number of independent loops of the kept graph: edges - nodes +
% connected pieces (Euler's formula for graphs)
keptGraph = graph(edges(keptEdges,1), edges(keptEdges,2), ones(sum(keptEdges),1), size(nodes,1));
pieceOfNode = conncomp(keptGraph);
usedNodes = unique(edges(keptEdges,1:2));
Nloops = sum(keptEdges) - length(usedNodes) + length(unique(pieceOfNode(usedNodes)));
end % Ends fcn_INTERNAL_countLoops

%% fcn_INTERNAL_orderLoop
function loopOrder = fcn_INTERNAL_orderLoop(loopEdges)
% Puts the nodes of one plain loop (every node with exactly two edges) in
% order around the loop, for inpolygon
Nedges = size(loopEdges,1);
loopOrder = zeros(Nedges,1);
loopOrder(1) = loopEdges(1,1);
usedEdge = false(Nedges,1);
for ith_step = 2:Nedges
    thisNode = loopOrder(ith_step-1);
    nextEdge = find(~usedEdge & any(loopEdges==thisNode,2), 1);
    usedEdge(nextEdge) = true;
    loopOrder(ith_step) = loopEdges(nextEdge, loopEdges(nextEdge,:)~=thisNode);
end
end % Ends fcn_INTERNAL_orderLoop
