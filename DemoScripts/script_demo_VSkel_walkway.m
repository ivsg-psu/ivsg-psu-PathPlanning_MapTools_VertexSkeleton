%% script_demo_VSkel_walkway
% Demo: finding the walkway (or hallway) through a building from its
% vertex skeleton. The skeleton is turned into a graph, and its dead-end
% branches (the paths that run into corners) are pruned away with
% fcn_VSkel_pruneVertexSkeleton. Levels=1 removes the branches that are
% dead ends in the full skeleton; Levels=Inf keeps pruning until only
% loops are left. Three buildings show the three outcomes: case A, a
% warehouse with pillars near its walls (Levels=Inf leaves loops only, one
% round each pillar, joined);
% case B, a floor plan with no loop (only branches: Levels=Inf leaves
% nothing, a small Levels keeps the hallways); case C, the same floor plan
% with a corridor that closes a loop (loop and branches). Each point of
% the skeleton is as far from the nearest wall as its cut, so the walkway
% also says how wide a robot can be and still fit.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_walkway
% To open it at a given panel (an explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 10; script_demo_VSkel_walkway
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels); the text at the top narrates each panel and gives
% "Panel 3 of 13, step 1 of 1". It prints nothing to the Command Window.
% It plays by itself, then waits until the figure is closed. Colours: the
% building's floor is light gray, walls black, pillars and the outside
% white; the full skeleton thin gray, the paths kept by Levels=1 light
% orange, the walkway (Levels=Inf) thick dark orange.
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
% - rebuilt on fcn_VSkel_demoPanels in the style of the demo 3 pilot
%   % (W021, W024, D026, D027), with Sean's three labelled cases (W022):
%   % loop only, branch only, loop and branch; the floor light gray, the
%   % pillars white with black walls; shorter pauses
% - panel 9 (case B, no holes) draws the full skeleton only, with a large
%   % red message that there is no Levels=Inf walkway, instead of the
%   % Levels=2 paths, whose colour read as a walkway (Sean, D028)
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - a comment corrected: where the narrowest place is (VertexSkeleton B041)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
% The reader can pause, step back or slow down at any time, so the pauses
% are short (Sean, D027)
secondsPerPanel = 3;          % how long a panel shows while playing (these panels have more to read)
originalGray = 0.93*[1 1 1];  % the building's floor (Q042 A)

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VSkel_demoPanels','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and where to start
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader may set demoStartPanel to
% open at a given panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', demoMenuChoice);
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end
goalText = sprintf('%s: finding the walkway through a building by pruning its skeleton', demoLabel);

%% The three buildings, and their skeletons as graphs
% Levels=0 prunes nothing: it gives the whole skeleton as a graph of
% points (nodes) joined by straight paths (edges, rows [startNode endNode
% startCut endCut]). Levels=1 and Levels=Inf say which edges each keeps.
caseShapes = {'warehouse with perimeter pillars', 'showcase floor plan', 'showcase floor plan with loop'};
caseLabels = {'Case A: loops only', 'Case B: branches only', 'Case C: loop and branches'};
caseData = struct('Loops', {}, 'Label', {}, 'Nodes', {}, 'Edges', {}, 'Clearances', {}, 'KeptLevel1', {}, 'KeptLevel2', {}, 'KeptAll', {});
for ith_case = 1:numel(caseShapes)
	shapeLoops = fcn_VSkel_loadTestShape(caseShapes{ith_case});
	[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(shapeLoops, FigNum=-1);
	[nodes, edges, ~, clearances] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=0);
	[~, ~, keptLevel1] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=1);
	[~, ~, keptLevel2] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=2);
	[~, ~, keptAll] = fcn_VSkel_pruneVertexSkeleton(cut_distance, vertexSkeleton, Levels=Inf);
	caseData(ith_case).Loops = shapeLoops;
	caseData(ith_case).Label = caseLabels{ith_case};
	caseData(ith_case).Nodes = nodes;
	caseData(ith_case).Edges = edges;
	caseData(ith_case).Clearances = clearances;
	caseData(ith_case).KeptLevel1 = keptLevel1;
	caseData(ith_case).KeptLevel2 = keptLevel2;
	caseData(ith_case).KeptAll = keptAll;
end
caseA = caseData(1);
caseB = caseData(2);
caseC = caseData(3);

% Case A: how wide a robot can follow the walkway. The clearance of a point
% is its distance to the nearest wall (the fourth output of the pruning; not
% the cut, which keeps growing along the line two parallel walls leave,
% B034). A path that passes a corner can be a little closer to it between
% its ends; on this building's walkway that never happens (checked along
% every path, B041), so its narrowest place is at one of its points.
walkwayEdges = caseA.Edges(caseA.KeptAll,:);
walkwayClearances = caseA.Clearances(caseA.KeptAll,:);
[smallestClearance, whichEnd] = min(walkwayClearances(:));
walkwayEnds = [walkwayEdges(:,1); walkwayEdges(:,2)];
narrowestPlace = {caseA.Nodes(walkwayEnds(whichEnd),:), smallestClearance};

%% The panels
% Each panel: its narration (Lines), its number of steps, how long each
% step shows while playing, and the function that draws it from scratch.
% What each panel draws is named by a list of layers: 'full' (the full
% skeleton), 'level1', 'all' (the walkway, Levels=Inf), 'narrowest' (the
% narrowest place's circle), 'noWalkway' (a red message that there is no
% Levels=Inf walkway).
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Goal: find the centermost path through a building, as far from the walls as it can be: the walkway';
	'Three buildings show the three things pruning can leave: loops only (A), branches only (B), a loop and branches (C)'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseA, {}, originalGray, {}));
% Case A: loops only
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Case A, setup: a 24 x 14 m warehouse with seven 1 x 1 m pillars (white: holes in the floor) near its walls'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseA, {}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case A, step 1: the full skeleton, as a graph: %.0f straight paths between %.0f points', size(caseA.Edges,1), size(caseA.Nodes,1));
	'Many paths are dead-end branches: they start at a corner of a wall or a pillar, where only one path ends'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseA, {'full'}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case A, step 2: Levels=1 removes every branch that is a dead end in the full skeleton: %.0f of %.0f paths kept', sum(caseA.KeptLevel1), size(caseA.Edges,1));
	'Pruning cuts a branch back from its dead end to the first point where three or more paths meet'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseA, {'full','level1'}, originalGray, {}));
if sum(caseA.KeptAll)==sum(caseA.KeptLevel1)
	moreLine = 'here Levels=1 had already left no dead end, so it removes nothing more';
else
	moreLine = sprintf('%.0f more paths removed after Levels=1', sum(caseA.KeptLevel1) - sum(caseA.KeptAll));
end
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case A, step 3: Levels=Inf prunes again and again until no dead end is left: %.0f paths kept (%s)', sum(caseA.KeptAll), moreLine);
	'LOOPS ONLY: a loop round each pillar, all joined into one network, half way between each pillar and the walls round it'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseA, {'full','level1','all'}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Case A, step 4: the pruning also gives each path''s clearance, its distance to the nearest wall';
	sprintf('The walkway''s narrowest place (green) is %.2f m from the walls and pillars: a round robot of radius under %.2f m fits all the way', ...
	smallestClearance, smallestClearance)}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseA, {'full','all','narrowest'}, originalGray, narrowestPlace));
% Case B: branches only
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case B: a floor plan with no holes (rooms, a corridor, a hall, a wing). Its full skeleton: %.0f paths', size(caseB.Edges,1));
	'With no hole there is no loop: the skeleton is a tree, all branches'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseB, {'full'}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case B: Levels=1 keeps %.0f of %.0f paths: the hallways through the rooms, the corridor and the wing', sum(caseB.KeptLevel1), size(caseB.Edges,1));
	'Each kept path runs down the middle of a room or corridor, where the walls on both sides are equally far'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseB, {'full','level1'}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case B: Levels=Inf keeps %.0f paths: with BRANCHES ONLY, pruning until no dead end is left removes everything', sum(caseB.KeptAll));
	sprintf('For a building without holes, choose a small Levels: Levels=1 keeps %.0f paths (panel 8), Levels=2 keeps %.0f', sum(caseB.KeptLevel1), sum(caseB.KeptLevel2))}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseB, {'full','noWalkway'}, originalGray, {}));
% Case C: loop and branches
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Case C: the same floor plan with a corridor through its unused top-left space, from the left room to the wing';
	sprintf('The corridors now close a loop round the space they enclose (white: a hole in the floor). Full skeleton: %.0f paths', size(caseC.Edges,1))}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseC, {'full'}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case C: Levels=1 keeps %.0f of %.0f paths: the LOOP through the corridors, and the BRANCHES into the rooms and the wing', sum(caseC.KeptLevel1), size(caseC.Edges,1))}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseC, {'full','level1'}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Case C: Levels=Inf keeps %.0f paths: only the loop is left, the way round the building without a dead end', sum(caseC.KeptAll));
	'Choose Levels by the question: a small Levels keeps the hallways into each room, Levels=Inf keeps only the ways round'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawCase(demoAxes, caseC, {'full','level1','all'}, originalGray, {}));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: pruning the skeleton''s dead ends leaves the centermost paths: loops only (A), branches only (B, Levels=1),';
	'or a loop and branches (C), and gives their clearance, the distance to the nearest wall. Next: weighted walls.'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, caseData, originalGray));

%% Show the panels
% Plays them in order; the buttons along the bottom go back and forward
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_walkway', StartPanel=startPanel);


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

%% fcn_INTERNAL_panel
function onePanel = fcn_INTERNAL_panel(lines, Nsteps, seconds, drawFcn)
% One panel, in the form fcn_VSkel_demoPanels takes
onePanel.Lines = lines;
onePanel.Nsteps = Nsteps;
onePanel.Seconds = seconds;
onePanel.DrawFcn = drawFcn;
end % Ends fcn_INTERNAL_panel

%% fcn_INTERNAL_drawCase
function stepLines = fcn_INTERNAL_drawCase(demoAxes, thisCase, layers, originalGray, narrowestPlace)
% One building with the named layers of its skeleton on top, and the
% case's label in its top-left corner
fcn_INTERNAL_drawLayers(demoAxes, thisCase, [0 0], layers, originalGray, true);
if any(strcmp(layers, 'narrowest'))
	[narrowestPoint, smallestClearance] = narrowestPlace{:};
	circleAngles = linspace(0, 2*pi, 120)';
	plot(demoAxes, narrowestPoint(1) + smallestClearance*cos(circleAngles), narrowestPoint(2) + smallestClearance*sin(circleAngles), ...
		'-', 'Color', [0.1 0.6 0.3], 'LineWidth', 2.5, 'DisplayName', 'Narrowest place');
	plot(demoAxes, narrowestPoint(1), narrowestPoint(2), '.', 'Color', [0.1 0.6 0.3], 'MarkerSize', 22, 'HandleVisibility', 'off');
end
allPoints = vertcat(thisCase.Loops{:});
axis(demoAxes, 'equal');
axis(demoAxes, [min(allPoints(:,1))-1 max(allPoints(:,1))+1 min(allPoints(:,2))-1 max(allPoints(:,2))+2]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
if any(strcmp(layers, 'noWalkway'))
	% No walkway at all: say so in words, large and red, across the
	% middle of the plot, rather than draw a near-answer in a colour close
	% to the walkway's (Sean, D028)
	text(demoAxes, 0.5, 0.5, {'No Levels=Inf walkway:'; 'no loop, so pruning'; 'removes every path'}, 'Units', 'normalized', ...
		'Color', [0.85 0 0], 'FontSize', 20, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
		'BackgroundColor', [1 1 1], 'EdgeColor', [0.85 0 0], 'LineWidth', 2, 'Margin', 8);
end
stepLines = {};
end % Ends fcn_INTERNAL_drawCase

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, caseData, originalGray)
% The three buildings side by side, each with its kept paths: Levels=1
% (light orange) and Levels=Inf (dark orange, thick)
caseOffsets = [0 0; 27 0; 50 0];
for ith_case = 1:numel(caseData)
	fcn_INTERNAL_drawLayers(demoAxes, caseData(ith_case), caseOffsets(ith_case,:), {'full','level1','all'}, originalGray, 1==ith_case);
end
axis(demoAxes, 'equal');
axis(demoAxes, [-1 71 -1 16]);
grid(demoAxes, 'on');
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
legend(demoAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawLayers
function fcn_INTERNAL_drawLayers(demoAxes, thisCase, offset, layers, originalGray, flagInLegend)
% The building (floor light gray, pillars and outside white, every wall
% black), shifted by offset, then the named skeleton layers, then the
% case's label above its top-left corner. With flagInLegend false,
% nothing is added to the legend.
shiftedLoops = cellfun(@(oneLoop) oneLoop + offset, thisCase.Loops, 'UniformOutput', false);
shiftedNodes = thisCase.Nodes + offset;
legendHandles = gobjects(1,0);
legendHandles(end+1) = fcn_INTERNAL_fillLoops(demoAxes, shiftedLoops, originalGray, 'Floor');
for ith_loop = 1:numel(shiftedLoops)
	wallHandle = plot(demoAxes, shiftedLoops{ith_loop}(:,1), shiftedLoops{ith_loop}(:,2), '-', 'Color', [0 0 0], 'LineWidth', 2, ...
		'DisplayName', 'Walls (and pillars)', 'HandleVisibility', 'off');
	if 1==ith_loop
		legendHandles(end+1) = wallHandle; %#ok<AGROW>
	end
end
if any(strcmp(layers, 'full'))
	legendHandles(end+1) = fcn_INTERNAL_drawEdges(demoAxes, shiftedNodes, thisCase.Edges, [0.6 0.6 0.6], 1, 'Full skeleton');
end
if any(strcmp(layers, 'level1'))
	legendHandles(end+1) = fcn_INTERNAL_drawEdges(demoAxes, shiftedNodes, thisCase.Edges(thisCase.KeptLevel1,:), [0.95 0.65 0.3], 3, 'Kept, Levels=1');
end
if any(strcmp(layers, 'all'))
	legendHandles(end+1) = fcn_INTERNAL_drawEdges(demoAxes, shiftedNodes, thisCase.Edges(thisCase.KeptAll,:), [0.75 0.25 0], 4.5, 'The walkway, Levels=Inf');
end
legendHandles = legendHandles(isgraphics(legendHandles));
if flagInLegend
	set(legendHandles, 'HandleVisibility', 'on');
else
	set(legendHandles, 'HandleVisibility', 'off');
end
% The case's label, above the building's top-left corner
allPoints = vertcat(shiftedLoops{:});
text(demoAxes, min(allPoints(:,1)), max(allPoints(:,2)) + 0.9, thisCase.Label, 'FontWeight', 'bold', 'FontSize', 11, ...
	'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
end % Ends fcn_INTERNAL_drawLayers

%% fcn_INTERNAL_drawEdges
function edgeHandle = fcn_INTERNAL_drawEdges(demoAxes, nodes, edges, lineColor, lineWidth, legendText)
% Draws the graph's edges (rows [startNode endNode startCut endCut]) as
% one line with NaN gaps (a NaN first, so that a line is made even when
% no edge is kept), named legendText for the legend
xValues = [nodes(edges(:,1),1) nodes(edges(:,2),1) nan(size(edges,1),1)]';
yValues = [nodes(edges(:,1),2) nodes(edges(:,2),2) nan(size(edges,1),1)]';
edgeHandle = plot(demoAxes, [NaN; xValues(:)], [NaN; yValues(:)], '-', 'Color', lineColor, 'LineWidth', lineWidth, ...
	'DisplayName', legendText, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawEdges

%% fcn_INTERNAL_fillLoops
function fillHandle = fcn_INTERNAL_fillLoops(demoAxes, shapeLoops, faceColor, legendText)
% Fills a shape: its counter-clockwise loops (outer) minus its clockwise
% loops (holes, left white), using polyshape, with no edge lines; named
% legendText for the legend, and kept out of it until the caller says.
% polyshape warns when it tidies a loop; that is expected here, so the
% warning is off while it works.
warningState = warning('off', 'MATLAB:polyshape:repairedBySimplify');
outerShape = polyshape();
holeShape = polyshape();
for ith_loop = 1:numel(shapeLoops)
	openLoop = shapeLoops{ith_loop}(1:end-1,:);
	signedArea = 0.5*sum(openLoop(:,1).*openLoop([2:end 1],2) - openLoop([2:end 1],1).*openLoop(:,2));
	if signedArea > 0
		outerShape = union(outerShape, polyshape(openLoop));
	else
		holeShape = union(holeShape, polyshape(openLoop));
	end
end
warning(warningState);
fillHandle = plot(demoAxes, subtract(outerShape, holeShape), 'FaceColor', faceColor, 'FaceAlpha', 1, 'EdgeColor', 'none', ...
	'DisplayName', legendText, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_fillLoops
