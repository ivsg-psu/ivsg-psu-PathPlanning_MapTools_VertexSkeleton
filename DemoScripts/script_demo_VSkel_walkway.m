%% script_demo_VSkel_walkway
% Demo: finding the walkway (or hallway) through a building from its
% vertex skeleton. The skeleton is turned into a graph, and its dead-end
% branches (the paths that run into corners) are pruned away with
% fcn_VSkel_pruneVertexSkeleton. Levels=1 removes the branches that are
% dead ends in the full skeleton; Levels=Inf keeps pruning until only
% loops are left: in a warehouse with pillars, the walkway around the
% pillars, as far from the walls and pillars as it can be. Each point of
% the skeleton is as far from the nearest wall as its cut, so the walkway
% also says how wide a robot can be and still fit. A floor plan without
% holes shows why Levels=Inf is not for every shape.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_walkway
%
% It shows its work in one figure, whose title narrates each step; it
% prints nothing to the Command Window. The last step waits for a key
% press or click in the figure, or for the figure to be closed.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_walkway.md
%
% This script was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the demo (VertexSkeleton W019, item 5 of Sean's list); the
%   % pillars are filled blue, far from the orange walkway (Sean's review
%   % of the first picture)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerStep = 3.5; % at least 2 s per step, so each step can be read

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_pruneVertexSkeleton','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, in the figure's title
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: finding the walkway through a building by pruning its skeleton', demoLabel);

demoFigure = fcn_INTERNAL_openDemoFigure('script_demo_VSkel_walkway', goalText);
demoAxes = axes(demoFigure);
hold(demoAxes,'on');
axis(demoAxes,'equal');
grid(demoAxes,'on');
xlabel(demoAxes,'x (m)');
ylabel(demoAxes,'y (m)');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Goal: find the centermost path through a building, as far from the walls as it can be: the walkway'}, secondsPerStep);

%% Setup: a warehouse with pillars
% A 20 x 10 warehouse with a loading-dock notch in its top wall and two
% pillars (holes) near its bottom wall
warehouseLoops = fcn_VSkel_loadTestShape('showcase warehouse');
fcn_INTERNAL_drawLoops(demoAxes, warehouseLoops);
axis(demoAxes, [-1 21 -1 11]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Setup: a 20 x 10 m warehouse with a loading dock cut into its top wall, and two pillars (blue) near the bottom wall'}, ...
	secondsPerStep);

%% Step 1: the full skeleton, as a graph
% Levels=0 prunes nothing: it gives the whole skeleton as a graph of
% points (nodes) joined by straight paths (edges)
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(warehouseLoops);
[nodes, edges, keptEdges] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=0);
fullHandle = fcn_INTERNAL_drawEdges(demoAxes, nodes, edges(keptEdges,:), [0.6 0.6 0.6], 1);
set(fullHandle, 'HandleVisibility', 'on', 'DisplayName', 'Full skeleton');
Nedges = size(edges,1);
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 1: the full skeleton, as a graph: %.0f straight paths between %.0f points', Nedges, size(nodes,1));
	'Many paths are dead-end branches: they start at a corner of a wall or a pillar, where only one path ends'}, ...
	secondsPerStep);

%% Step 2: prune once (Levels=1)
% Every branch with a dead end at that moment is removed, all at once
[~, ~, keptLevel1] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1);
level1Handle = fcn_INTERNAL_drawEdges(demoAxes, nodes, edges(keptLevel1,:), [0.95 0.65 0.3], 3);
set(level1Handle, 'HandleVisibility', 'on', 'DisplayName', 'Kept, Levels=1');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 2: Levels=1 removes every branch that is a dead end in the full skeleton: %.0f of %.0f paths kept', sum(keptLevel1), Nedges);
	'Pruning cuts a branch back from its dead end to the first point where three or more paths meet'}, ...
	secondsPerStep);

%% Step 3: prune until no dead end is left (Levels=Inf, the default)
[~, ~, keptAll] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=Inf);
walkwayHandle = fcn_INTERNAL_drawEdges(demoAxes, nodes, edges(keptAll,:), [0.8 0.3 0], 4);
set(walkwayHandle, 'HandleVisibility', 'on', 'DisplayName', 'The walkway, Levels=Inf');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 3: Levels=Inf prunes again and again until no dead end is left: %.0f paths kept, all in loops', sum(keptAll));
	'Only loops remain: the walkway around the pillars, half way between the pillars and the walls around them'}, ...
	secondsPerStep+1);

%% Step 4: how wide a robot can follow the walkway
% The cut at each point of the skeleton is its distance to the nearest
% wall (its clearance). Along a path the clearance changes linearly, so
% the narrowest place on the walkway is at one of its points.
walkwayEdges = edges(keptAll,:);
[smallestClearance, whichEnd] = min([walkwayEdges(:,3); walkwayEdges(:,4)]);
walkwayEnds = [walkwayEdges(:,1); walkwayEdges(:,2)];
narrowestPoint = nodes(walkwayEnds(whichEnd),:);
circleAngles = linspace(0, 2*pi, 120)';
plot(demoAxes, narrowestPoint(1) + smallestClearance*cos(circleAngles), narrowestPoint(2) + smallestClearance*sin(circleAngles), ...
	'-', 'Color', [0.1 0.6 0.3], 'LineWidth', 2, 'DisplayName', 'Narrowest place');
plot(demoAxes, narrowestPoint(1), narrowestPoint(2), '.', 'Color', [0.1 0.6 0.3], 'MarkerSize', 20, 'HandleVisibility', 'off');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Step 4: each point of the skeleton is as far from the nearest wall as the cut at which a corner passed it';
	sprintf('The walkway''s narrowest place (green) is %.2f m from the walls: a round robot of radius under %.2f m fits all the way', ...
	smallestClearance, smallestClearance)}, ...
	secondsPerStep+1);

%% Step 5: a building without holes
% The showcase floor plan (rooms, a corridor and a wing) has no holes, so
% its skeleton has no loops: it is a tree, and Levels=Inf prunes it away
% completely. A small Levels keeps its main corridors instead.
floorLoops = fcn_VSkel_loadTestShape('showcase floor plan');
[floorCuts, floorSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(floorLoops);
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_drawLoops(demoAxes, floorLoops);
axis(demoAxes, [-1 21 -1 15]);
[floorNodes, floorEdges, floorLevel1] = fcn_VSkel_pruneVertexSkeleton(floorCuts, floorSkeleton, Levels=1);
[~, ~, floorLevel2] = fcn_VSkel_pruneVertexSkeleton(floorCuts, floorSkeleton, Levels=2);
[~, ~, floorLevelInf] = fcn_VSkel_pruneVertexSkeleton(floorCuts, floorSkeleton, Levels=Inf);
floorFull = fcn_INTERNAL_drawEdges(demoAxes, floorNodes, floorEdges, [0.6 0.6 0.6], 1);
set(floorFull, 'HandleVisibility', 'on', 'DisplayName', 'Full skeleton');
floorKept1 = fcn_INTERNAL_drawEdges(demoAxes, floorNodes, floorEdges(floorLevel1,:), [0.95 0.65 0.3], 3);
set(floorKept1, 'HandleVisibility', 'on', 'DisplayName', 'Kept, Levels=1');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 5: a floor plan with no holes. Levels=1 keeps %.0f of %.0f paths: the hallways through the rooms', sum(floorLevel1), size(floorEdges,1));
	'Each kept path runs down the middle of a room, the corridor or the wing, where the walls on both sides are equally far'}, ...
	secondsPerStep+1);
floorKept2 = fcn_INTERNAL_drawEdges(demoAxes, floorNodes, floorEdges(floorLevel2,:), [0.8 0.3 0], 4);
set(floorKept2, 'HandleVisibility', 'on', 'DisplayName', 'Kept, Levels=2');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{sprintf('Step 5: Levels=2 keeps %.0f paths; Levels=Inf keeps %.0f: with no hole there is no loop (the skeleton is a tree),', sum(floorLevel2), sum(floorLevelInf));
	'so pruning until no dead end is left removes everything. For a shape without holes, choose a small Levels'}, ...
	secondsPerStep+1);

%% Summary, then wait for the user
% The warehouse's walkway and the floor plan's hallways side by side
fcn_INTERNAL_clearAxes(demoAxes);
fcn_INTERNAL_drawLoops(demoAxes, warehouseLoops);
fcn_INTERNAL_drawEdges(demoAxes, nodes, edges, [0.75 0.75 0.75], 1);
summaryWalkway = fcn_INTERNAL_drawEdges(demoAxes, nodes, edges(keptAll,:), [0.8 0.3 0], 3);
set(summaryWalkway, 'HandleVisibility', 'on', 'DisplayName', 'Walkway (Levels=Inf) and hallways (Levels=1)');
plot(demoAxes, narrowestPoint(1) + smallestClearance*cos(circleAngles), narrowestPoint(2) + smallestClearance*sin(circleAngles), ...
	'-', 'Color', [0.1 0.6 0.3], 'LineWidth', 2, 'DisplayName', 'Narrowest place');
floorOffset = [23 0];
fcn_INTERNAL_drawLoops(demoAxes, cellfun(@(oneLoop) oneLoop + floorOffset, floorLoops, 'UniformOutput', false), false);
fcn_INTERNAL_drawEdges(demoAxes, floorNodes + floorOffset, floorEdges, [0.75 0.75 0.75], 1);
fcn_INTERNAL_drawEdges(demoAxes, floorNodes + floorOffset, floorEdges(floorLevel1,:), [0.8 0.3 0], 3);
axis(demoAxes, [-1 44 -1 15]);
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
fcn_INTERNAL_narrate(demoAxes, goalText, ...
	{'Summary: pruning the skeleton''s dead ends leaves the centermost paths: loops around pillars (Levels=Inf),';
	'or hallways in a building without holes (small Levels); the cut along them is the clearance. Next: weighted walls.';
	'Press any key or click in this figure to end the demo and close the figure.'}, 0);
fcn_INTERNAL_waitForUser(demoFigure);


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

%% fcn_INTERNAL_drawEdges
function edgeHandle = fcn_INTERNAL_drawEdges(demoAxes, nodes, edges, lineColor, lineWidth)
% Draws the graph's edges (rows [startNode endNode startCut endCut]) as
% one line with NaN gaps, kept out of the legend until the caller names it
xValues = [nodes(edges(:,1),1) nodes(edges(:,2),1) nan(size(edges,1),1)]';
yValues = [nodes(edges(:,1),2) nodes(edges(:,2),2) nan(size(edges,1),1)]';
edgeHandle = plot(demoAxes, xValues(:), yValues(:), '-', 'Color', lineColor, 'LineWidth', lineWidth, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawEdges

%% fcn_INTERNAL_drawLoops
function fcn_INTERNAL_drawLoops(demoAxes, shapeLoops, flagInLegend)
% Draws the outline in black and the holes (clockwise loops after the
% first) filled blue, with one legend entry for each unless flagInLegend is
% false
if nargin < 3
	flagInLegend = true;
end
flagHoleShown = ~flagInLegend;
for ith_loop = 1:numel(shapeLoops)
	thisLoop = shapeLoops{ith_loop};
	signedArea = 0.5*sum(thisLoop(1:end-1,1).*thisLoop(2:end,2) - thisLoop(2:end,1).*thisLoop(1:end-1,2));
	if ith_loop > 1 && signedArea < 0
		% Pillars are filled blue, a colour far from the orange walkway, so
		% they are not mistaken for paths (Sean, 2026-12-14)
		loopHandle = fill(demoAxes, thisLoop(:,1), thisLoop(:,2), [0 0.45 0.74], 'FaceAlpha', 0.35, ...
			'EdgeColor', [0 0.45 0.74], 'LineWidth', 2, 'DisplayName', 'Pillars (holes)');
		if flagHoleShown
			set(loopHandle, 'HandleVisibility', 'off');
		end
		flagHoleShown = true;
	else
		loopHandle = plot(demoAxes, thisLoop(:,1), thisLoop(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, 'DisplayName', 'Walls');
		if ith_loop > 1 || ~flagInLegend
			set(loopHandle, 'HandleVisibility', 'off');
		end
	end
end
end % Ends fcn_INTERNAL_drawLoops

%% fcn_INTERNAL_clearAxes
function fcn_INTERNAL_clearAxes(demoAxes)
% Clears the axes, including lines whose handles are hidden (cla alone
% would leave them) and the legend
delete(allchild(demoAxes));
legend(demoAxes, 'off');
end % Ends fcn_INTERNAL_clearAxes

%% fcn_INTERNAL_openDemoFigure
function demoFigure = fcn_INTERNAL_openDemoFigure(figureTag, figureName)
% One figure per demo: reuse this demo's figure if it is still open
demoFigure = findobj(groot, 'Type', 'figure', 'Tag', figureTag);
if isempty(demoFigure)
	demoFigure = figure('Tag', figureTag);
else
	demoFigure = demoFigure(1);
	clf(demoFigure);
	if strcmp(demoFigure.Visible, 'on')
		figure(demoFigure); % bring it to the front
	end
end
set(demoFigure, 'Name', figureName, 'NumberTitle', 'off');
end % Ends fcn_INTERNAL_openDemoFigure

%% fcn_INTERNAL_narrate
function fcn_INTERNAL_narrate(demoAxes, goalText, stepLines, secondsToShow)
% The title narrates: the goal on top, then this step's lines. Then a
% pause, so the step can be read before the next one changes the figure.
title(demoAxes, [{goalText}; stepLines(:)], 'Interpreter', 'none');
drawnow;
pause(secondsToShow);
end % Ends fcn_INTERNAL_narrate

%% fcn_INTERNAL_waitForUser
function fcn_INTERNAL_waitForUser(demoFigure)
% Keeps the result on screen until a key press in the figure, a click, or
% the figure is closed; a key press or click then closes the figure, so
% the demo ends cleanly. With no one to press a key (matlab -batch, or a
% hidden figure), waits 5 s instead and leaves the figure open, so a test
% can check it.
if batchStartupOptionUsed || strcmp(demoFigure.Visible, 'off')
	pause(5);
	return
end
set(groot, 'CurrentFigure', demoFigure); % waitforbuttonpress watches this figure
try
	waitforbuttonpress;
catch
	% The figure was closed: that also ends the demo
end
if ishghandle(demoFigure)
	close(demoFigure); % a key press or click ends the demo and closes its figure
end
end % Ends fcn_INTERNAL_waitForUser
