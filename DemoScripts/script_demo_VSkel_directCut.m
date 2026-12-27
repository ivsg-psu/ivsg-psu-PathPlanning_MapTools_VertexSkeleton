% script_demo_VSkel_directCut.m
% Demo: the shape at one cut, worked out straight from its walls, without
% its vertex skeleton (fcn_VSkel_shapeAtCutDirect): how it works, that it
% gives the skeleton's own shape, and when it is the faster of the two.
% It shows the main results of the convex-pieces study of 2026-12-26.
%
% How to run: first run script_demo_VSkel from the repo root (it puts
% this repo's folders on the path), then either choose this demo from its
% menu, or type:
%       script_demo_VSkel_directCut
% To open it at a given panel (the explanation file names panels), set
% demoStartPanel first, for example:
%       demoStartPanel = 4; script_demo_VSkel_directCut
%
% It shows its work in one figure of panels, with buttons along the bottom
% to go back and forward, and to play slower or faster
% (fcn_VSkel_demoPanels). It plays by itself, then waits until the figure is
% closed; then it prints the calls behind it, to copy, in the Command
% Window. Every shape, difference and time is worked out as the demo runs.
% Colours: the starting shape light gray with a dark outline; each wall's
% strip in a colour of its own; the shape at the cut blue; the paths of the
% inward corners orange; what a wrong rule leaves red; the skeleton's answer
% black.
% Explanation: Documents/Documentation_VSkel_DemoExplanation_directCut.md
%
% This script was written on 2026_12_26 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v1.0 (2026-12-06)

% REVISION HISTORY:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write: the shape at one cut without a skeleton
%   % (VertexSkeleton W060, from the study W055)
% - now menu demo 14, after the demo of convex pieces, whose idea it uses;
%   % says that panel 3 shows a wrong way on purpose (D085)

% TO-DO:
%
% 2026_12_26 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Settings for this demo
secondsPerPanel = 5;          % how long a still panel shows while playing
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
goalText = sprintf('%s: the shape at one cut, straight from its walls, with no skeleton', demoLabel);

%% The shapes
% The floor plan of the other demos, an L and a T made for this demo, and the
% drawn horse. InwardCorners has one row per inward corner of the L and the T:
% the corner's number, how it moves for a cut of 1, and the cut at which its
% path stops (inf: later than this demo goes)
floorPlan = fcn_VSkel_loadTestShape('showcase floor plan');
horse     = fcn_VSkel_loadTestShape('drawn horse');
ell.Corners = [0 0; 6 0; 6 2.5; 3 2.5; 3 6; 0 6];
ell.InwardCorners = [4 -1 -1 inf];
tee.Corners = [2 0; 4 0; 4 3; 6 3; 6 5.5; 0 5.5; 0 3; 2 3];
tee.InwardCorners = [3 -1 1 1; 8 1 1 1];

%% The skeleton's answer, to compare with, and the times of both ways
[planCuts, planSkeleton, planFlatCut] = fcn_VSkel_polytopeFindVertexSkeleton(floorPlan, FigNum=-1);
planCut = 0.4*planFlatCut;
planOutline = fcn_VSkel_shapeAtCutDirect(floorPlan, planCut, FigNum=-1);
comparison = fcn_INTERNAL_compare(horse);

%% The panels
panels = struct('Lines', {}, 'Nsteps', {}, 'Seconds', {}, 'DrawFcn', {});
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 1: which floor is at least %.2f m from every wall (blue)? Only this one distance (cut) is asked for', planCut);
	'The skeleton answers it for every cut. The last demo''s idea, inward corners and their paths, answers one cut'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawOutline(demoAxes, floorPlan, planOutline));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 2: each wall sweeps a strip as it moves in. The shape at the cut (blue) is what no strip has reached';
	'At an outward corner a strip ends square to its wall. At the inward corner, two strips share the orange path: demo 13''s cut'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawStrips(demoAxes, ell, stepIndex/Nsteps, false));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 3: a WRONG way, to show why the path matters: strips that end square there too miss the red corner piece';
	'The blue shape would come out too large by that piece. The library uses the path, as in panel 2'}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawStrips(demoAxes, ell, 1, true));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 4: with more inward corners, a path ends where another corner''s path got there first, or at a wall';
	'From there on, the strip''s end runs square to its wall. With this rule the method works on any shape, simple or not'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawStrips(demoAxes, tee, 1.15*stepIndex/Nsteps, false));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 5: the same rule on a drawn horse with %d walls: fcn_VSkel_shapeAtCutDirect, at %d cuts in turn', comparison.Nwalls, Nsteps);
	'Each picture is worked out by itself, from the starting walls. Nothing is kept from the cut before'}, ...
	Nsteps, secondsPerStep, @(demoAxes, stepIndex) fcn_INTERNAL_drawHorse(demoAxes, horse, comparison.FlatCut*0.95*stepIndex/Nsteps));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Panel 6: is it right? The direct shape (wide, light blue) with the skeleton''s own (thin, black) at three cuts';
	sprintf('The largest difference in area is %.1g of the horse''s area: rounding, no more', max(comparison.AreaDifference))}, ...
	1, secondsPerPanel, @(demoAxes, stepIndex) fcn_INTERNAL_drawComparison(demoAxes, horse, comparison));
panels(end+1) = fcn_INTERNAL_panel( ...
	{sprintf('Panel 7: which is faster? Timed now, on this computer: up to %d cuts of the horse, the direct way', comparison.NcutsBreakEven);
	'For more cuts, find the skeleton once and store it: each further cut then costs almost nothing'}, ...
	1, secondsPerPanel+1, @(demoAxes, stepIndex) fcn_INTERNAL_drawTimes(demoAxes, comparison));
panels(end+1) = fcn_INTERNAL_panel( ...
	{'Summary: for a cut or a few, go straight from the walls; for many cuts, use the skeleton';
	'Not for walls with different weights, and not for growing outward'}, ...
	1, secondsPerPanel+5, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, ell, tee, horse, comparison));

%% Show the panels
fcn_VSkel_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VSkel_directCut', StartPanel=startPanel);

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
colors.Floor    = 0.93*[1 1 1];
colors.Outline  = 0.25*[1 1 1];
colors.Shape    = [0.10 0.42 0.85];
colors.Wide     = [0.55 0.75 1.00];
colors.Path     = [0.90 0.40 0.05];
colors.Missed   = [0.85 0.10 0.15];
colors.Skeleton = [0.00 0.00 0.00];
colors.Strips   = [0.55 0.80 0.60; 0.80 0.70 0.95; 0.95 0.80 0.50; 0.60 0.80 0.95; 0.95 0.70 0.70; 0.75 0.85 0.45; 0.70 0.90 0.85; 0.90 0.75 0.85];
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_compare
function comparison = fcn_INTERNAL_compare(loops)
% The direct way and the stored skeleton on one shape: the outlines and areas
% at three cuts, and the time of each way (the median of five runs)
[cut_distance, vertexSkeleton, flatCut] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);
comparison.FlatCut = flatCut;
comparison.Nwalls = size(vertexSkeleton(1).polytope(1).Vertices,1);
comparison.Cuts = flatCut*[0.15 0.4 0.7];
startArea = fcn_INTERNAL_area(fcn_VSkel_shapeAtCut(storedSkeleton, 0));
for ith_cut = 1:numel(comparison.Cuts)
	comparison.Direct{ith_cut} = fcn_VSkel_shapeAtCutDirect(loops, comparison.Cuts(ith_cut), FigNum=-1);
	comparison.FromSkeleton{ith_cut} = fcn_VSkel_shapeAtCut(storedSkeleton, comparison.Cuts(ith_cut));
	comparison.AreaDifference(ith_cut) = abs(fcn_INTERNAL_area(comparison.Direct{ith_cut}) - fcn_INTERNAL_area(comparison.FromSkeleton{ith_cut}))/startArea;
end
seconds = zeros(5,3);
for ith_run = 1:5
	startTime = tic;
	fcn_VSkel_shapeAtCutDirect(loops, 0.4*flatCut, FigNum=-1);
	seconds(ith_run,1) = toc(startTime);
	startTime = tic;
	[cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);
	storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);
	seconds(ith_run,2) = toc(startTime);
	startTime = tic;
	fcn_VSkel_shapeAtCut(storedSkeleton, 0.4*flatCut);
	seconds(ith_run,3) = toc(startTime);
end
seconds = median(seconds,1);
comparison.SecondsDirect = seconds(1);
comparison.SecondsSkeleton = seconds(2);
comparison.SecondsPerCut = seconds(3);
comparison.NcutsBreakEven = max(1, floor(seconds(2)/max(seconds(1) - seconds(3), eps)));
end % Ends fcn_INTERNAL_compare

%% fcn_INTERNAL_area
function totalArea = fcn_INTERNAL_area(outlinePoints)
% The area of closed loops with a NaN row after each: holes, which run
% clockwise, count as negative
xValues = outlinePoints(:,1);
yValues = outlinePoints(:,2);
totalArea = 0.5*sum(xValues(1:end-1).*yValues(2:end) - xValues(2:end).*yValues(1:end-1), 'omitnan');
end % Ends fcn_INTERNAL_area

%% fcn_INTERNAL_drawStart
function fcn_INTERNAL_drawStart(anyAxes, loops)
% The starting shape: light gray, holes white, every wall dark
colors = fcn_INTERNAL_colors();
if ~iscell(loops)
	loops = {loops};
end
for ith_loop = 1:numel(loops)
	fillColor = colors.Floor;
	if fcn_INTERNAL_area(loops{ith_loop}) < 0
		fillColor = [1 1 1];
	end
	fill(anyAxes, loops{ith_loop}(:,1), loops{ith_loop}(:,2), fillColor, 'EdgeColor', colors.Outline, 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
end % Ends fcn_INTERNAL_drawStart

%% fcn_INTERNAL_fitView
function fcn_INTERNAL_fitView(demoAxes, loops)
% Equal axes with a little room round the shape
if iscell(loops)
	loops = vertcat(loops{:});
end
margin = 0.05*max(max(loops) - min(loops));
axis(demoAxes, 'equal');
axis(demoAxes, [min(loops(:,1))-margin max(loops(:,1))+margin min(loops(:,2))-margin max(loops(:,2))+margin]);
xlabel(demoAxes, 'x (m)');
ylabel(demoAxes, 'y (m)');
end % Ends fcn_INTERNAL_fitView

%% fcn_INTERNAL_drawOutline
function stepLines = fcn_INTERNAL_drawOutline(demoAxes, loops, outlinePoints)
% The starting shape with the shape at one cut on top
colors = fcn_INTERNAL_colors();
demoAxes.Toolbar.Visible = 'on'; % the tiles of the last panels turn it off
fcn_INTERNAL_drawStart(demoAxes, loops);
plot(demoAxes, outlinePoints(:,1), outlinePoints(:,2), '-', 'Color', colors.Shape, 'LineWidth', 2.5, 'HandleVisibility', 'off');
fcn_INTERNAL_fitView(demoAxes, loops);
stepLines = {};
end % Ends fcn_INTERNAL_drawOutline

%% fcn_INTERNAL_drawHorse
function stepLines = fcn_INTERNAL_drawHorse(demoAxes, loops, thisCut)
% The shape at this cut, worked out directly
outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, thisCut, FigNum=-1);
if isempty(outlinePoints)
	outlinePoints = [nan nan];
end
fcn_INTERNAL_drawOutline(demoAxes, loops, outlinePoints);
stepLines = {sprintf('cut %.3g', thisCut)};
end % Ends fcn_INTERNAL_drawHorse

%% fcn_INTERNAL_drawStrips
function stepLines = fcn_INTERNAL_drawStrips(demoAxes, shape, thisCut, flagSquareAtInward)
% The strip of every wall up to this cut, in a colour of its own, then the
% paths of the inward corners and the shape that is left. With
% flagSquareAtInward the strips end square everywhere, and what they miss is
% drawn red (the L only: its inward corner has a right angle)
colors = fcn_INTERNAL_colors();
if strcmp(demoAxes.Tag, 'demoPanels_tile')
	pathWidth = 2;
else
	demoAxes.Toolbar.Visible = 'on';
	pathWidth = 3;
end
corners = shape.Corners;
Ncorners = size(corners,1);
closedLoop = corners([1:end 1],:);
fcn_INTERNAL_drawStart(demoAxes, closedLoop);
for ith_wall = 1:Ncorners
	nextCorner = mod(ith_wall, Ncorners) + 1;
	wallStart = corners(ith_wall,:);
	wallEnd   = corners(nextCorner,:);
	direction = (wallEnd - wallStart)/norm(wallEnd - wallStart);
	normal    = [-direction(2) direction(1)]; % the inside is on the left
	startSide = fcn_INTERNAL_stripSide(shape, ith_wall, normal, thisCut, flagSquareAtInward);
	endSide   = fcn_INTERNAL_stripSide(shape, nextCorner, normal, thisCut, flagSquareAtInward);
	strip = [startSide; flipud(endSide)];
	fill(demoAxes, strip(:,1), strip(:,2), colors.Strips(mod(ith_wall-1,size(colors.Strips,1))+1,:), 'FaceAlpha', 0.6, 'EdgeColor', 0.5*[1 1 1], 'LineWidth', 0.5, 'HandleVisibility', 'off');
end
if flagSquareAtInward
	inwardCorner = corners(shape.InwardCorners(1,1),:);
	reached = inwardCorner + thisCut*shape.InwardCorners(1,2:3);
	fill(demoAxes, [inwardCorner(1) reached(1) reached(1) inwardCorner(1)], [inwardCorner(2) inwardCorner(2) reached(2) reached(2)], colors.Missed, 'FaceAlpha', 0.75, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
outlinePoints = fcn_VSkel_shapeAtCutDirect(closedLoop, thisCut, FigNum=-1);
if ~isempty(outlinePoints)
	plot(demoAxes, outlinePoints(:,1), outlinePoints(:,2), '-', 'Color', colors.Shape, 'LineWidth', pathWidth, 'HandleVisibility', 'off');
end
plot(demoAxes, closedLoop(:,1), closedLoop(:,2), '-', 'Color', colors.Outline, 'LineWidth', 1.5, 'HandleVisibility', 'off');
if ~flagSquareAtInward
	for ith_path = 1:size(shape.InwardCorners,1)
		pathStart = corners(shape.InwardCorners(ith_path,1),:);
		pathEnd = pathStart + min(thisCut, shape.InwardCorners(ith_path,4))*shape.InwardCorners(ith_path,2:3);
		plot(demoAxes, [pathStart(1) pathEnd(1)], [pathStart(2) pathEnd(2)], '-', 'Color', colors.Path, 'LineWidth', pathWidth, 'HandleVisibility', 'off');
		plot(demoAxes, pathEnd(1), pathEnd(2), 'o', 'Color', colors.Path, 'MarkerFaceColor', colors.Path, 'MarkerSize', 2*pathWidth, 'HandleVisibility', 'off');
	end
end
if ~strcmp(demoAxes.Tag, 'demoPanels_tile')
	fcn_INTERNAL_fitView(demoAxes, corners);
end
stepLines = {sprintf('cut %.2f m', thisCut)};
end % Ends fcn_INTERNAL_drawStrips

%% fcn_INTERNAL_stripSide
function sidePoints = fcn_INTERNAL_stripSide(shape, cornerNumber, normal, thisCut, flagSquareAtInward)
% One side of a wall's strip, from the wall inward: square to the wall at an
% outward corner; along the corner's path at an inward one, until the path
% stops, and square to the wall after that
corner = shape.Corners(cornerNumber,:);
pathRow = find(shape.InwardCorners(:,1)==cornerNumber);
if isempty(pathRow) || flagSquareAtInward
	sidePoints = [corner; corner + thisCut*normal];
else
	stopCut = min(thisCut, shape.InwardCorners(pathRow,4));
	pathEnd = corner + stopCut*shape.InwardCorners(pathRow,2:3);
	sidePoints = [corner; pathEnd; pathEnd + (thisCut - stopCut)*normal];
end
end % Ends fcn_INTERNAL_stripSide

%% fcn_INTERNAL_drawComparison
function stepLines = fcn_INTERNAL_drawComparison(demoAxes, loops, comparison)
% Both outlines at every cut compared
colors = fcn_INTERNAL_colors();
flagTile = strcmp(demoAxes.Tag, 'demoPanels_tile');
if ~flagTile
	demoAxes.Toolbar.Visible = 'on';
end
fcn_INTERNAL_drawStart(demoAxes, loops);
for ith_cut = 1:numel(comparison.Cuts)
	directHandle = plot(demoAxes, comparison.Direct{ith_cut}(:,1), comparison.Direct{ith_cut}(:,2), '-', 'Color', colors.Wide, 'LineWidth', 5 - 2*flagTile);
	skeletonHandle = plot(demoAxes, comparison.FromSkeleton{ith_cut}(:,1), comparison.FromSkeleton{ith_cut}(:,2), '-', 'Color', colors.Skeleton, 'LineWidth', 1);
end
if ~flagTile
	fcn_INTERNAL_fitView(demoAxes, loops);
	legend(demoAxes, [directHandle skeletonHandle], {'straight from the walls','from the skeleton'}, 'Location', 'northeast');
end
stepLines = {};
end % Ends fcn_INTERNAL_drawComparison

%% fcn_INTERNAL_drawTimes
function stepLines = fcn_INTERNAL_drawTimes(demoAxes, comparison)
% The two ways' time against the number of cuts, in axes of their own
[demoFigure, ~, areaBox] = fcn_INTERNAL_slots(demoAxes, 0);
timeAxes = fcn_INTERNAL_tileAxes(demoFigure, [areaBox(1)+70 areaBox(2)+50 areaBox(3)-110 areaBox(4)-65]);
fcn_INTERNAL_plotTimes(timeAxes, comparison, 12);
stepLines = {};
end % Ends fcn_INTERNAL_drawTimes

%% fcn_INTERNAL_plotTimes
function fcn_INTERNAL_plotTimes(timeAxes, comparison, fontSize)
% Two lines: the direct way costs the same for each cut; the skeleton costs
% most of its time once
colors = fcn_INTERNAL_colors();
NcutsShown = max(6, 2*comparison.NcutsBreakEven);
Ncuts = 1:NcutsShown;
directTimes = 1000*Ncuts*comparison.SecondsDirect;
skeletonTimes = 1000*(comparison.SecondsSkeleton + Ncuts*comparison.SecondsPerCut);
plot(timeAxes, Ncuts, directTimes, '.-', 'Color', colors.Shape, 'LineWidth', 2.5, 'MarkerSize', 16);
plot(timeAxes, Ncuts, skeletonTimes, '.-', 'Color', colors.Skeleton, 'LineWidth', 2.5, 'MarkerSize', 16);
timeLimit = 1.15*max([directTimes skeletonTimes]);
text(timeAxes, NcutsShown, directTimes(end), 'straight from the walls ', 'Color', colors.Shape, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
text(timeAxes, NcutsShown, skeletonTimes(end) - 0.03*timeLimit, 'skeleton once, then reused ', 'Color', colors.Skeleton, 'FontWeight', 'bold', 'FontSize', fontSize, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
set(timeAxes, 'XLim', [0.5 NcutsShown+0.5], 'YLim', [0 timeLimit], 'XTickMode', 'auto', 'YTickMode', 'auto', 'FontSize', fontSize-1, 'Box', 'off', 'YGrid', 'on');
xlabel(timeAxes, 'number of cuts wanted');
ylabel(timeAxes, 'time (ms)');
end % Ends fcn_INTERNAL_plotTimes

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, ell, tee, horse, comparison)
% Four claims, each with its picture and a number that shows it
[demoFigure, slotOf] = fcn_INTERNAL_slots(demoAxes, 40);

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(1));
fcn_INTERNAL_drawStrips(tileAxes, ell, 0.8, false);
fcn_INTERNAL_tileView(tileAxes, [-0.3 6.3 -0.3 6.3]);
fcn_INTERNAL_tileTitle(tileAxes, 'The shape is what no wall has swept', 'each wall sweeps a strip; blue is left (panel 2)');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(2));
fcn_INTERNAL_drawStrips(tileAxes, tee, 1.08, false);
fcn_INTERNAL_tileView(tileAxes, [-0.3 6.3 -0.3 5.8]);
fcn_INTERNAL_tileTitle(tileAxes, 'Inward corners set where strips end', 'a path stops where another got there first (panels 3, 4)');

tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slotOf(3));
fcn_INTERNAL_drawComparison(tileAxes, horse, comparison);
if iscell(horse)
	horse = vertcat(horse{:});
end
margin = 0.05*max(max(horse) - min(horse));
fcn_INTERNAL_tileView(tileAxes, [min(horse(:,1))-margin max(horse(:,1))+margin min(horse(:,2))-margin max(horse(:,2))+margin]);
fcn_INTERNAL_tileTitle(tileAxes, 'It is the skeleton''s own shape', sprintf('area within %.1g of the whole at three cuts (panel 6)', max(comparison.AreaDifference)));

slot = slotOf(4);
tileAxes = fcn_INTERNAL_tileAxes(demoFigure, slot + [45 34 -50 -34]);
fcn_INTERNAL_plotTimes(tileAxes, comparison, 9);
fcn_INTERNAL_tileTitle(tileAxes, sprintf('Faster for up to %d cuts', comparison.NcutsBreakEven), ...
	sprintf('%.1f ms a cut; the skeleton takes %.0f ms once (panel 7)', 1000*comparison.SecondsDirect, 1000*comparison.SecondsSkeleton));
stepLines = {};
end % Ends fcn_INTERNAL_drawSummary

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

%% fcn_INTERNAL_printCalls
function fcn_INTERNAL_printCalls()
% Prints, after the demo, where its commands are and the calls behind it,
% ready to copy
callLines = {
	'The commands of this demo are in the script:';
	['     ' which('script_demo_VSkel_directCut')];
	'To open it, type:  edit script_demo_VSkel_directCut';
	'';
	'The shape at one cut, straight from its walls (panel 1):';
	'     loops = fcn_VSkel_loadTestShape(''showcase floor plan'');';
	'     outlinePoints = fcn_VSkel_shapeAtCutDirect(loops, 0.4, FigNum=1);';
	'';
	'Many cuts of one shape: its skeleton once, then each cut (panel 7):';
	'     [cut_distance, vertexSkeleton] = fcn_VSkel_polytopeFindVertexSkeleton(loops, FigNum=-1);';
	'     storedSkeleton = fcn_VSkel_storeSkeleton(cut_distance, vertexSkeleton);';
	'     outlinePoints = fcn_VSkel_shapeAtCut(storedSkeleton, 0.4);';
	'';
	'The study behind it: Documents/Documentation_VertexSkeleton_research_convexPieces.md, section 6'};
fprintf(1, '\n');
fprintf(1, '%s\n', callLines{:});
fprintf(1, '\n');
end % Ends fcn_INTERNAL_printCalls
