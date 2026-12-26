% script_test_fcn_VSkel_findCornerWallHits.m
% tests fcn_VSkel_findCornerWallHits.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write (VertexSkeleton W054, Q206 B)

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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Which wall does each corner of an L hit first?
figNum = 10001;
titleString = sprintf('DEMO case: Which wall does each corner of an L hit first?');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The corners of an L, counter-clockwise, the first repeated at the end
vertices = [0 0; 4 0; 4 2; 2 2; 2 5; 0 5; 0 0];

% How the walls and corners move, and when each wall is gone
[normals, projections, cutVectors] = fcn_VSkel_polytopeFindUnitDirectionVectors(vertices, FigNum=-1);
maxCuts = fcn_VSkel_polytopeFindMaxEdgeCut(vertices, normals, projections, FigNum=-1);

% One row per corner, and one row per wall (wall k starts at corner k)
corners.points           = vertices(1:end-1,:);
corners.cutVectors       = cutVectors(1:end-1,:);
walls.startPoints        = vertices(1:end-1,:);
walls.endPoints          = vertices(2:end,:);
walls.normals            = normals(1:end-1,:);
walls.cutDirectionsStart = cutVectors(1:end-1,:);
walls.cutDirectionsEnd   = cutVectors(2:end,:);
walls.maxCuts            = maxCuts(1:end-1,:);
shapeSize = 5; % the largest extent of the L

% The call, exactly as you would type it:
%   corners   - where the corners start and how they move
%   walls     - where the walls start, how they move, and when they are gone
%   shapeSize - the size of the whole shape, for the tolerances
%   FigNum    - the figure to plot each corner's path to its first hit in
hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize, FigNum=figNum);

% For automatic testing only: check the results
% Check variable types and sizes
assert(isnumeric(hitCuts));
assert(isequal(size(hitCuts), [6 6]));

% Check variable values: corner 2, at (4,0), moves along (-1,1) and lands
% on wall 3 (the top of the arm, y = 2, moving down) at a cut of 1
assert(abs(hitCuts(2,3) - 1) < 1E-12);

% Make sure plot opened up: find this case's figure by its number (never
% gcf: in hidden runs MATLAB can make an earlier figure current)
figHandle = findall(groot,'Type','figure','Number',figNum);
assert(~isempty(figHandle));
assert(~isempty(findobj(figHandle,'Type','axes')));
assert(~isempty(findobj(figHandle,'Type','line')));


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

%% TEST case: One corner and four walls, worked by hand
figNum = 20001;
titleString = sprintf('TEST case: One corner and four walls, worked by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A corner at the origin moving along (0,1), and walls that move down (their
% normal is (0,-1)) from above it
clear corners walls
corners.points     = [0 0];
corners.cutVectors = [0 1];
walls.startPoints = [ 1 4;  5 4; 1 4; 1 4];
walls.endPoints   = [-1 4;  3 4;-1 4;-1 4];
walls.normals     = [ 0 -1; 0 -1; 0 1; 0 -1];
walls.cutDirectionsStart = [0 -1; 0 -1; 0 1; 0 -1];
walls.cutDirectionsEnd   = [0 -1; 0 -1; 0 1; 0 -1];
walls.maxCuts     = [inf; inf; inf; 1.5];
hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, 10);

% Wall 1: 4 apart, closing at 2 for a cut of 1, so they meet at a cut of 2
assert(abs(hitCuts(1) - 2) < 1E-12);
% Wall 2: to one side of the corner's path. Wall 3: moves as the corner
% does. Wall 4: gone at a cut of 1.5, before the corner gets there
assert(all(isnan(hitCuts(2:4))));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The same as one pair at a time, on many shapes
figNum = 20002;
titleString = sprintf('TEST case: The same as one pair at a time, on many shapes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% fcn_INTERNAL_oneHit solves for one corner and one wall by itself: the cut
% from two equations in two unknowns, then where the corner is along the wall
shapeNames = {'two rooms', 'L, unequal widths', 'single bush', 'ring', 'showcase warehouse'};
Npairs = 0;
for ith_shape = 1:numel(shapeNames)
    loops = fcn_VSkel_loadTestShape(shapeNames{ith_shape});
    if ~iscell(loops)
        loops = {loops};
    end
    [corners, walls, shapeSize, ownWalls] = fcn_INTERNAL_cornersAndWalls(loops);
    hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize);
    for ith_corner = 1:size(hitCuts,1)
        for ith_wall = 1:size(hitCuts,2)
            if any(ith_wall==ownWalls(ith_corner,:))
                continue % a corner's own walls: the caller ignores them
            end
            expectedCut = fcn_INTERNAL_oneHit(corners, walls, ith_corner, ith_wall, shapeSize);
            assert(isnan(expectedCut)==isnan(hitCuts(ith_corner,ith_wall)));
            assert(isnan(expectedCut) || abs(expectedCut - hitCuts(ith_corner,ith_wall)) < 1E-9*shapeSize);
            Npairs = Npairs + 1;
        end
    end
    assert(any(~isnan(hitCuts(:))));
end
fprintf(1,'   %.0f pairs checked\n',Npairs);
assert(Npairs>1000);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Any part of the corners and walls gives that part of the answer
figNum = 20003;
titleString = sprintf('TEST case: Any part of the corners and walls gives that part of the answer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[corners, walls, shapeSize] = fcn_INTERNAL_cornersAndWalls({fcn_VSkel_loadTestShape('single bush')});
hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize);
someCorners = [3; 1; 7];
someWalls = [10; 2; 5; 20];
hitCutsOfSome = fcn_VSkel_findCornerWallHits(structfun(@(x) x(someCorners,:), corners, 'UniformOutput', false), ...
    structfun(@(x) x(someWalls,:), walls, 'UniformOutput', false), shapeSize);
assert(isequaln(hitCutsOfSome, hitCuts(someCorners, someWalls)));

% One corner, one wall, and no corners at all
oneHit = fcn_VSkel_findCornerWallHits(structfun(@(x) x(3,:), corners, 'UniformOutput', false), ...
    structfun(@(x) x(10,:), walls, 'UniformOutput', false), shapeSize);
assert(isequaln(oneHit, hitCuts(3,10)));
noHits = fcn_VSkel_findCornerWallHits(structfun(@(x) x([],:), corners, 'UniformOutput', false), walls, shapeSize);
assert(isequal(size(noHits), [0 size(walls.normals,1)]));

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

[corners, walls, shapeSize] = fcn_INTERNAL_cornersAndWalls({fcn_VSkel_loadTestShape('two rooms')});
hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize, FigNum=[]);
assert(size(hitCuts,1)==size(corners.points,1));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Fast mode gives the same result as normal mode
[corners, walls, shapeSize] = fcn_INTERNAL_cornersAndWalls({fcn_VSkel_loadTestShape('two rooms')});
hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize);
assert(isequaln(hitCuts, fcn_VSkel_findCornerWallHits(corners, walls, shapeSize, FigNum=-1)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 100;
[corners, walls, shapeSize] = fcn_INTERNAL_cornersAndWalls({fcn_VSkel_loadTestShape('two rooms')});

tic;
for ith_test = 1:Niterations
    hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize, FigNum=[]);
end
slow_method = toc;

tic;
for ith_test = 1:Niterations
    hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, shapeSize, FigNum=-1);
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figHandle = figure(373737);
clf(figHandle);
axesHandle = axes(figHandle);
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

%% BUG case: a corner far away from a wall that has shrunk to nothing (B040)
figNum = 90001;
titleString = sprintf('BUG case: a corner far away from a wall that has shrunk to nothing (B040)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The wall from (-1,2) to (1,2) moves down while its ends close in: at a cut
% of 1 it is the point (0,1). Both corners move up and are at y = 1 then:
% the first at that point, the second 7 to the right of it
clear corners walls
corners.points     = [0 0; 7 0];
corners.cutVectors = [0 1; 0 1];
walls.startPoints = [1 2];
walls.endPoints   = [-1 2];
walls.normals     = [0 -1];
walls.cutDirectionsStart = [-1 -1];
walls.cutDirectionsEnd   = [1 -1];
walls.maxCuts     = 1;
hitCuts = fcn_VSkel_findCornerWallHits(corners, walls, 10);
assert(abs(hitCuts(1) - 1) < 1E-12);
assert(isnan(hitCuts(2))); % it was 1

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Fail conditions
if 1==0

    %% Fails because the walls have no maxCuts field
    [corners, walls, shapeSize] = fcn_INTERNAL_cornersAndWalls({fcn_VSkel_loadTestShape('two rooms')});
    fcn_VSkel_findCornerWallHits(corners, rmfield(walls,'maxCuts'), shapeSize);

    %% Fails because shapeSize is not above 0
    fcn_VSkel_findCornerWallHits(corners, walls, 0);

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

%% fcn_INTERNAL_cornersAndWalls
function [corners, walls, shapeSize, ownWalls] = fcn_INTERNAL_cornersAndWalls(loops)
% The two input structures for a shape given as a cell array of closed
% loops, its size, and the two walls that meet at each corner (ownWalls)
while iscell(loops{1})
    loops = loops{1};
end
loops = fcn_VSkel_polytopeCleanLoops(loops, FigNum=-1);
[normals, projections, cutVectors] = fcn_VSkel_polytopeFindUnitDirectionVectors(loops, FigNum=-1);
maxCuts = fcn_VSkel_polytopeFindMaxEdgeCut(loops, normals, projections, FigNum=-1);
first = @(oneCell) cellfun(@(x) x(1:end-1,:), oneCell(:), 'UniformOutput', false); % without the repeated last row
last  = @(oneCell) cellfun(@(x) x(2:end,:), oneCell(:), 'UniformOutput', false);
corners.points           = cell2mat(first(loops));
corners.cutVectors       = cell2mat(first(cutVectors));
walls.startPoints        = corners.points;
walls.endPoints          = cell2mat(last(loops));
walls.normals            = cell2mat(first(normals));
walls.cutDirectionsStart = corners.cutVectors;
walls.cutDirectionsEnd   = cell2mat(last(cutVectors));
walls.maxCuts            = cell2mat(first(maxCuts));
shapeSize = max(max(corners.points,[],1) - min(corners.points,[],1));
ownWalls = zeros(0,2);
for ith_loop = 1:numel(loops)
    Ncorners = size(loops{ith_loop},1) - 1;
    ownWalls = [ownWalls; size(ownWalls,1) + [[Ncorners 1:Ncorners-1]' (1:Ncorners)']]; %#ok<AGROW>
end
end % Ends fcn_INTERNAL_cornersAndWalls

%% fcn_INTERNAL_oneHit
function hitCut = fcn_INTERNAL_oneHit(corners, walls, ith_corner, ith_wall, shapeSize)
% One corner and one wall, solved another way: the corner is on the wall's
% moving line when p + r*v = a + r*s + u*t, for the wall's start a moving
% along s and its (fixed) direction t; solve for the cut r and the distance u
wallStart = walls.startPoints(ith_wall,:);
wallDirection = walls.endPoints(ith_wall,:) - wallStart;
wallDirection = wallDirection/norm(wallDirection);
equations = [corners.cutVectors(ith_corner,:) - walls.cutDirectionsStart(ith_wall,:); -wallDirection]';
hitCut = nan;
if abs(det(equations)) < 1E-12
    return % they move alike
end
solution = equations\(wallStart - corners.points(ith_corner,:))';
wallEndThen = walls.endPoints(ith_wall,:) + solution(1)*walls.cutDirectionsEnd(ith_wall,:);
wallStartThen = wallStart + solution(1)*walls.cutDirectionsStart(ith_wall,:);
lengthThen = (wallEndThen - wallStartThen)*wallDirection';
tolerance = 1E-10*shapeSize;
if solution(1)>1E-12*shapeSize && solution(1)<=walls.maxCuts(ith_wall)+1E-12*shapeSize && ...
        solution(2)>=-tolerance && solution(2)<=lengthThen+tolerance
    hitCut = solution(1);
end
end % Ends fcn_INTERNAL_oneHit
