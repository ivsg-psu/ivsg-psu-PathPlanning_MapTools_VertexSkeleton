% script_demo_VSkel_potentialFields.m
% Demo: a robot finds its way with a potential field, gets stuck, and the
% hallways of the vertex skeleton get it out; then the better way, the
% route along the hallways from the start (fcn_VSkel_findHallwayRoute).
% It shows the main results of the potential-field study of 2026-12-26:
% 800 random starts and goals on four maps.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_potentialFields
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 5; script_demo_VSkel_potentialFields
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). It plays by itself, then waits until the figure is
% closed; then it prints the calls behind it, to copy, in the Command
% Window. The route along the hallways is found here, as the demo runs. The
% runs of the potential field, and every count, are the study's own, read
% from Data/demoData_VSkel_potentialFields.mat, which the study writes
% (Studies/script_study_VSkel_potentialFieldsW057.m).
% Colours: the floor light gray, walls black, racks and pillars white; the
% potential field's path and its stalls orange, the random walk violet, the
% hallway escape blue, the route along the hallways green; hallways gray.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_potentialFields.md
%
% This script was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: menu demo 11, the main results of the potential-field
%   % study (VertexSkeleton card #5, W057)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 4;          % how long a still panel shows while playing
secondsPerStep = 0.3;         % how long each step of a moving panel shows
Nsteps = 16;                  % steps of each moving panel

%% Check that this repo is set up
if ~exist('fcn_VSkel_demoPanels','file')
	error('Run script_demo_VSkel first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and where to start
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
goalText = sprintf('%s: potential fields get stuck; the skeleton''s hallways do not', demoLabel);

%% The study's results, and one start and goal on the map with a U-shaped rack
loadedData = load('demoData_VSkel_potentialFields.mat', 'demoData');
study = loadedData.demoData;
for ith_map = 1:numel(study.Maps)
	study.Maps(ith_map).Floor = fcn_INTERNAL_floorShape(study.Maps(ith_map).Loops);
end
rackMap = study.Maps(end);
example = study.Example;

%% The route along the hallways, found here
% The skeleton once, then a route for a robot of the study's size
[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(rackMap.Loops, FigNum=-1);
example.Route = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, example.Start, example.Goal, RobotRadius=study.RobotRadius, FigNum=-1);

%% The numbers the panels quote
methodRow = @(name) find(strcmp(study.MethodNames, name));
fieldRow  = methodRow('Field');
randomRow = methodRow('Random escape');
escapeRow = methodRow('Hallway escape');
routeRow  = methodRow('Hallway only');
voronoiRow = methodRow('Hallway only, Voronoi');
percentShorter = 100*(1 - study.LengthAgainstEscape(routeRow));

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 1: a round robot (radius %.1f m) must go from the start to the goal, round a U-shaped rack', study.RobotRadius);
	'It knows the whole map. How should it choose its way?'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawPaths(demoAxes, rackMap, example, study.RobotRadius, {}, 1, false));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: a potential field. The goal pulls, the walls push, and the robot always steps downhill';
	'It heads straight for the goal, into the rack, and stalls: every step away from there is uphill'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawPaths(demoAxes, rackMap, example, study.RobotRadius, {'Field'}, stepIndex/Nsteps, false));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: a known way out: walk at random for 6 m, then follow the field again, and repeat';
	'Here it never gets out of the rack'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawPaths(demoAxes, rackMap, example, study.RobotRadius, {'RandomEscape'}, stepIndex/Nsteps, false));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: the hallways: the vertex skeleton of the floor, without its branches into corners';
	'Each hallway runs half way between walls. Even the dead end inside the rack is joined to all the others'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawPaths(demoAxes, rackMap, example, study.RobotRadius, {'Stall'}, 1, true));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 5: the hallway escape: from the stall, straight to the nearest hallway, and along it toward the goal';
	'It works, but the robot pays for the trap: all the way in, and all the way out again'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawPaths(demoAxes, rackMap, example, study.RobotRadius, {'HallwayEscape'}, stepIndex/Nsteps, true));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 6: better: follow the hallways from the start, and leave them when the goal is in sight';
	'fcn_VSkel_findHallwayRoute finds this route: never into the rack, and no potential field at all'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawPaths(demoAxes, rackMap, example, study.RobotRadius, {'Route'}, stepIndex/Nsteps, true));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 7: the study: four maps, %d random starts and goals. The field stalls on %d of them (orange)', study.Npairs, study.Nstalls);
	'Often in corridors and round the U rack; seldom among separate pillars, which it slides past'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawMaps(demoAxes, study.Maps));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 8: goals reached by each method, with the settings that did best on other starts and goals';
	sprintf('Every method that uses the hallways reached all %d goals', study.Npairs)}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawBars(demoAxes, study));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: when the map is known, the hallways do the work, and the potential field adds nothing to reach or length';
	'Not tested: obstacles that are not on the map, where a field near the robot may still be needed'}, ...
	1, secondsPerPanel+5, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, study, rackMap, example, ...
	[fieldRow randomRow escapeRow routeRow voronoiRow], percentShorter));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_potentialFields', StartPanel=startPanel);

%% After the demo: the calls behind it, to copy
fcn_INTERNAL_printCalls();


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

%% fcn_INTERNAL_colors
function colors = fcn_INTERNAL_colors()
% The colours every panel uses, in one place
colors.Floor         = 0.93*[1 1 1];
colors.Hallway       = [0.55 0.55 0.55];
colors.Field         = [0.90 0.40 0.05];
colors.RandomEscape  = [0.42 0.30 0.88];
colors.HallwayEscape = [0.10 0.42 0.85];
colors.Route         = [0.00 0.55 0.35];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_drawPaths
function stepLines = fcn_INTERNAL_drawPaths(demoAxes, rackMap, example, robotRadius, pathNames, shareShown, flagHallways)
% The U rack map with the first part (shareShown, 0 to 1) of one path, the
% robot at its end, the start and the goal. 'Stall' as the path's name shows
% only where the field stalled.
demoAxes.Toolbar.Visible = 'on'; % the tiles of panels 7 to 9 turn it off
colors = fcn_INTERNAL_colors();
fcn_INTERNAL_drawMap(demoAxes, rackMap, flagHallways);
robotAt = example.Start;
stepLines = {};
stallPoint = double(example.Field(end,:));
for ith_name = 1:numel(pathNames)
	if strcmp(pathNames{ith_name}, 'Stall')
		fcn_INTERNAL_drawStall(demoAxes, stallPoint);
		robotAt = stallPoint;
		continue
	end
	thisPath = double(example.(pathNames{ith_name}));
	travelled = [0; cumsum(vecnorm(diff(thisPath),2,2))];
	[travelled, firstRows] = unique(travelled);
	thisPath = thisPath(firstRows,:);
	lengthShown = shareShown*travelled(end);
	robotAt = interp1(travelled, thisPath, lengthShown);
	shownPath = [thisPath(travelled < lengthShown,:); robotAt];
	plot(demoAxes, shownPath(:,1), shownPath(:,2), '-', 'Color', colors.(pathNames{ith_name}), 'LineWidth', 2.5, 'HandleVisibility', 'off');
	stepLines = {sprintf('travelled %.1f m', lengthShown)};
	% The stall is marked once the path has come to it (not on the random
	% walk, whose lines would cover the mark)
	if any(strcmp(pathNames{ith_name}, {'Field','HallwayEscape'})) && any(vecnorm(shownPath - stallPoint,2,2) < 1E-3)
		fcn_INTERNAL_drawStall(demoAxes, stallPoint);
	end
	if shareShown >= 1 && strcmp(pathNames{ith_name}, 'Field')
		stepLines = {sprintf('travelled %.1f m, and stuck', lengthShown)};
	elseif shareShown >= 1 && strcmp(pathNames{ith_name}, 'RandomEscape')
		stepLines = {sprintf('travelled %.0f m, and gives up', lengthShown)};
	elseif shareShown >= 1
		stepLines = {sprintf('goal reached after %.1f m', lengthShown)};
	end
end
fcn_INTERNAL_drawEnds(demoAxes, example, 10);
circleAngles = linspace(0, 2*pi, 40);
fill(demoAxes, robotAt(1) + robotRadius*cos(circleAngles), robotAt(2) + robotRadius*sin(circleAngles), [1 0.85 0.2], ...
	'EdgeColor', [0 0 0], 'LineWidth', 1.25, 'HandleVisibility', 'off');
axis(demoAxes, 'equal');
axis(demoAxes, [-0.5 20.5 -0.5 12.5]);
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_drawPaths

%% fcn_INTERNAL_drawMap
function fcn_INTERNAL_drawMap(anyAxes, thisMap, flagHallways)
% The floor light gray, every wall black, racks and pillars white; the
% hallways on top when asked
colors = fcn_INTERNAL_colors();
plot(anyAxes, thisMap.Floor, 'FaceColor', colors.Floor, 'FaceAlpha', 1, 'EdgeColor', [0 0 0], 'LineWidth', 1.5, 'HandleVisibility', 'off');
if flagHallways
	fcn_INTERNAL_drawEdges(anyAxes, thisMap.HallwayNodes, thisMap.HallwayEdges, colors.Hallway, 1.5);
end
end % Ends fcn_INTERNAL_drawMap

%% fcn_INTERNAL_drawEdges
function fcn_INTERNAL_drawEdges(anyAxes, nodes, edges, lineColor, lineWidth)
% The edges of a graph as one line with gaps
gaps = nan(size(edges,1),1);
xValues = [nodes(edges(:,1),1) nodes(edges(:,2),1) gaps]';
yValues = [nodes(edges(:,1),2) nodes(edges(:,2),2) gaps]';
plot(anyAxes, xValues(:), yValues(:), '-', 'Color', lineColor, 'LineWidth', lineWidth, 'HandleVisibility', 'off');
end % Ends fcn_INTERNAL_drawEdges

%% fcn_INTERNAL_drawStall
function fcn_INTERNAL_drawStall(anyAxes, stallPoint)
% Where the field stalls: an orange cross and the word
colors = fcn_INTERNAL_colors();
plot(anyAxes, stallPoint(1), stallPoint(2), 'x', 'Color', colors.Field, 'MarkerSize', 16, 'LineWidth', 3, 'HandleVisibility', 'off');
text(anyAxes, stallPoint(1) - 0.4, stallPoint(2) - 0.45, 'stall', 'Color', colors.Field, 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'FontSize', 11);
end % Ends fcn_INTERNAL_drawStall

%% fcn_INTERNAL_drawEnds
function fcn_INTERNAL_drawEnds(anyAxes, example, fontSize)
% The start (circle) and the goal (star), named
plot(anyAxes, example.Start(1), example.Start(2), 'o', 'Color', [0 0 0], 'MarkerFaceColor', [1 1 1], 'MarkerSize', fontSize-1, 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(anyAxes, example.Goal(1), example.Goal(2), 'pentagram', 'Color', [0 0 0], 'MarkerFaceColor', [1 0.8 0], 'MarkerSize', 1.4*fontSize, 'HandleVisibility', 'off');
text(anyAxes, example.Start(1) + 0.45, example.Start(2) - 0.35, 'start', 'FontSize', fontSize, 'FontWeight', 'bold');
text(anyAxes, example.Goal(1) + 0.45, example.Goal(2) + 0.35, 'goal', 'FontSize', fontSize, 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_drawEnds

%% fcn_INTERNAL_drawMaps
function stepLines = fcn_INTERNAL_drawMaps(demoAxes, maps)
% The four maps with their hallways, and where the field stalls
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 24);
colors = fcn_INTERNAL_colors();
for ith_map = 1:4
	tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(ith_map));
	fcn_INTERNAL_drawMap(tileAxes, maps(ith_map), true);
	stalls = maps(ith_map).Stalls;
	plot(tileAxes, stalls(:,1), stalls(:,2), 'o', 'MarkerSize', 5, 'MarkerFaceColor', colors.Field, 'MarkerEdgeColor', [1 1 1], 'LineWidth', 0.5);
	allPoints = vertcat(maps(ith_map).Loops{:});
	fcn_INTERNAL_tileView(tileAxes, [min(allPoints(:,1))-0.5 max(allPoints(:,1))+0.5 min(allPoints(:,2))-0.5 max(allPoints(:,2))+0.5]);
	fcn_INTERNAL_tileTitle(tileAxes, sprintf('%s: %d of %d stall', maps(ith_map).Name, size(stalls,1), maps(ith_map).Npairs), '');
end
stepLines = {};
end % Ends fcn_INTERNAL_drawMaps

%% fcn_INTERNAL_drawBars
function stepLines = fcn_INTERNAL_drawBars(demoAxes, study)
% One bar per method: the share of goals reached, with its number. The
% bars have axes of their own, so that nothing set here stays behind.
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
colors = fcn_INTERNAL_colors();
barAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+190 areaBox(2)+45 areaBox(3)-270 areaBox(4)-55]);
shown = {'Field','Shaped field','Random escape','Hallway escape','Hallway first','Hallway only'};
barNames = {'Potential field alone','Field shaped by the hallways','Field + random walk','Field + hallway escape','Hallway route, field near it','Hallway route, no field'};
barColors = [colors.Field; colors.Field; colors.RandomEscape; colors.HallwayEscape; colors.HallwayEscape; colors.Route];
for ith_bar = 1:numel(shown)
	thisShare = study.ReachedPercent(strcmp(study.MethodNames, shown{ith_bar}));
	barh(barAxes, ith_bar, thisShare, 0.6, 'FaceColor', barColors(ith_bar,:), 'EdgeColor', 'none');
	text(barAxes, thisShare + 1, ith_bar, sprintf('%.0f%%', thisShare), 'FontSize', 12, 'FontWeight', 'bold');
end
set(barAxes, 'YDir', 'reverse', 'XLim', [0 100], 'YLim', [0.4 numel(shown)+0.6], 'YTick', 1:numel(shown), 'YTickLabel', barNames, ...
	'XTick', 0:20:100, 'FontSize', 11, 'Box', 'off', 'XGrid', 'on', 'TickLength', [0 0], 'Clipping', 'off');
xlabel(barAxes, sprintf('goals reached, %% of %d', study.Npairs));
stepLines = {};
end % Ends fcn_INTERNAL_drawBars

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, study, rackMap, example, rows, percentShorter)
% Four claims, each with its picture and a number that shows it
[fieldRow, randomRow, escapeRow, routeRow, voronoiRow] = deal(rows(1), rows(2), rows(3), rows(4), rows(5));
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);
colors = fcn_INTERNAL_colors();
rackView = [-0.4 20.4 -0.4 12.4];

% 1. A potential field gets stuck
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(1));
fcn_INTERNAL_drawMap(tileAxes, rackMap, false);
plot(tileAxes, rackMap.Stalls(:,1), rackMap.Stalls(:,2), 'o', 'MarkerSize', 5, 'MarkerFaceColor', colors.Field, 'MarkerEdgeColor', [1 1 1], 'LineWidth', 0.5);
fcn_INTERNAL_tileView(tileAxes, rackView);
fcn_INTERNAL_tileTitle(tileAxes, 'A potential field gets stuck', ...
	sprintf('%d of %d pairs stall; none of 12 settings cured it (panels 2, 7)',study.Nstalls - study.StallsFreed(fieldRow), study.Npairs));

% 2. A hallway always got it out
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(2));
fcn_INTERNAL_drawMap(tileAxes, rackMap, true);
fcn_INTERNAL_drawOnePath(tileAxes, example.HallwayEscape, colors.HallwayEscape);
fcn_INTERNAL_drawEnds(tileAxes, example, 8);
fcn_INTERNAL_tileView(tileAxes, rackView);
fcn_INTERNAL_tileTitle(tileAxes, 'A hallway got it out every time', ...
	sprintf('%d of %d stalls freed; random walks freed %d (panels 3, 5)', study.StallsFreed(escapeRow), study.Nstalls, study.StallsFreed(randomRow)));

% 3. Following the hallways from the start is shorter
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(3));
fcn_INTERNAL_drawMap(tileAxes, rackMap, false);
fcn_INTERNAL_drawOnePath(tileAxes, example.HallwayEscape, colors.HallwayEscape);
fcn_INTERNAL_drawOnePath(tileAxes, example.Route, colors.Route);
fcn_INTERNAL_drawEnds(tileAxes, example, 8);
fcn_INTERNAL_tileView(tileAxes, rackView);
fcn_INTERNAL_tileTitle(tileAxes, 'Hallways from the start (green) are better still', ...
	sprintf('all goals; where the field stalls, %.0f%% shorter (panel 6)', percentShorter));

% 4. A Voronoi graph does as well
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(4));
fcn_INTERNAL_drawMap(tileAxes, rackMap, false);
fcn_INTERNAL_drawEdges(tileAxes, double(rackMap.VoronoiNodes), double(rackMap.VoronoiEdges), [0.95 0.65 0.3], 4);
fcn_INTERNAL_drawEdges(tileAxes, rackMap.HallwayNodes, rackMap.HallwayEdges, [0.25 0.25 0.25], 1.25);
fcn_INTERNAL_tileView(tileAxes, rackView);
lengthDifference = 100*abs(study.LengthAgainstEscape(voronoiRow)/study.LengthAgainstEscape(routeRow) - 1);
fcn_INTERNAL_tileTitle(tileAxes, 'Other middle lines do as well', ...
	sprintf('Voronoi graph (orange): also %.0f%% of goals, lengths within %.0f%%', study.ReachedPercent(voronoiRow), max(1,ceil(lengthDifference))));
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawOnePath
function fcn_INTERNAL_drawOnePath(anyAxes, path, pathColor)
% One whole path as a line
path = double(path);
plot(anyAxes, path(:,1), path(:,2), '-', 'Color', pathColor, 'LineWidth', 2.5);
end % Ends fcn_INTERNAL_drawOnePath

%% fcn_INTERNAL_slots
function [demoFigure, slotOf, areaBox] = fcn_INTERNAL_slots(demoAxes, titleRoom)
% Hides the main axes and gives the places of four tiles, two by two, in
% pixels: from under the narration down to the buttons, with titleRoom above
% each for its title. areaBox is the whole area.
set(demoAxes, 'Visible', 'off');
demoAxes.Toolbar.Visible = 'off'; % its button would sit on a tile's title
demoFigure = ancestor(demoAxes, 'figure');
figureBox = getpixelposition(demoFigure);
plotBox = getpixelposition(demoAxes);
areaTop = plotBox(2) + plotBox(4) + 30;
areaBottom = plotBox(2);
buttonStrip = findobj(demoFigure, 'Tag', 'demoPanels_strip');
if ~isempty(buttonStrip)
	stripBox = getpixelposition(buttonStrip(1));
	areaBottom = stripBox(2) + stripBox(4) + 12;
end
sideMargin = 16;
columnGap = 22;
slotWidth = (figureBox(3) - 2*sideMargin - columnGap)/2;
slotHeight = (areaTop - areaBottom)/2 - titleRoom;
slotLeft = sideMargin + [0 1 0 1]*(slotWidth + columnGap);
slotBottom = areaBottom + [1 1 0 0]*(slotHeight + titleRoom);
slotOf = @(k) [slotLeft(k) slotBottom(k) slotWidth slotHeight];
areaBox = [sideMargin areaBottom figureBox(3)-2*sideMargin areaTop-areaBottom];
end % Ends fcn_INTERNAL_slots

%% fcn_INTERNAL_tileAxes
function tileAxes = fcn_INTERNAL_tileAxes(demoFigure, pixelPosition)
% One tile: an axes at pixelPosition (then normalized, so it follows the
% figure), with the Tag the navigator deletes it by
tileAxes = axes(demoFigure, 'Units', 'pixels', 'InnerPosition', pixelPosition, 'Tag', 'demoPanels_tile');
set(tileAxes, 'Units', 'normalized');
tileAxes.Toolbar.Visible = 'off';
hold(tileAxes, 'on');
set(tileAxes, 'XTick', [], 'YTick', [], 'Box', 'on');
end % Ends fcn_INTERNAL_tileAxes

%% fcn_INTERNAL_tileView
function fcn_INTERNAL_tileView(tileAxes, viewLimits)
% Shows viewLimits [xmin xmax ymin ymax] with equal axes, filling the tile:
% the direction with room to spare shows more
tileBox = getpixelposition(tileAxes);
viewWidth = viewLimits(2) - viewLimits(1);
viewHeight = viewLimits(4) - viewLimits(3);
extraWidth = max(0, viewHeight*tileBox(3)/tileBox(4) - viewWidth);
extraHeight = max(0, viewWidth*tileBox(4)/tileBox(3) - viewHeight);
axis(tileAxes, viewLimits + [-extraWidth extraWidth -extraHeight extraHeight]/2);
daspect(tileAxes, [1 1 1]);
set(tileAxes, 'XTick', [], 'YTick', []);
end % Ends fcn_INTERNAL_tileView

%% fcn_INTERNAL_tileTitle
function fcn_INTERNAL_tileTitle(tileAxes, claimText, evidenceText)
% A tile's title lines: the claim (bold), and the number that shows it
[titleHandle, subtitleHandle] = title(tileAxes, claimText, evidenceText, 'Interpreter', 'none');
set(titleHandle, 'FontWeight', 'bold', 'FontSize', 10, 'Visible', 'on');
set(subtitleHandle, 'FontSize', 8, 'Color', [0.2 0.2 0.2], 'Visible', 'on');
end % Ends fcn_INTERNAL_tileTitle

%% fcn_INTERNAL_floorShape
function floorShape = fcn_INTERNAL_floorShape(shapeLoops)
% The floor as a polyshape: the first loop without the others (holes)
floorShape = polyshape(shapeLoops{1}(1:end-1,:));
for ith_loop = 2:numel(shapeLoops)
	floorShape = subtract(floorShape, polyshape(shapeLoops{ith_loop}(1:end-1,:)));
end
end % Ends fcn_INTERNAL_floorShape

%% fcn_INTERNAL_printCalls
function fcn_INTERNAL_printCalls()
% Prints, after the demo, where its commands are and the calls behind it,
% ready to copy
callLines = {
	'The commands of this demo are in the script:';
	['     ' which('script_demo_VSkel_potentialFields')];
	'To open it, type:  edit script_demo_VSkel_potentialFields';
	'';
	'A route along the hallways, in your own map (panel 6):';
	'  Once for a map: its loops (outline, then holes) and its skeleton';
	'     loops = fcn_VSkel_loadTestShape(''showcase warehouse'');';
	'     [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);';
	'  Then for every start and goal';
	'     [route, routeInfo] = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3, FigNum=1);';
	'  Further from the walls: stay on the hallways as long as possible';
	'     route = fcn_VSkel_findHallwayRoute(cut_distance, vertexSkeleton, [2 9], [18 9], RobotRadius=0.3, LeaveWhenGoalSeen=false, FigNum=2);';
	'';
	'The study behind the numbers (about 4 minutes to run again):';
	'     Studies/script_study_VSkel_potentialFieldsW057.m';
	'     Documents/Documentation_VertexSkeleton_research_potentialFields.md'};
fprintf(1, '\n');
fprintf(1, '%s\n', callLines{:});
fprintf(1, '\n');
end % Ends fcn_INTERNAL_printCalls
